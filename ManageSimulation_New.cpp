/*
 * ManageSimulation_New.cpp
 *
 *  Created on: Aug 04, 2025
 *      Author: GitHub Copilot (Refactored ManageSimulation)
 */

#include "ManageSimulation_New.h"

#include "globals.h"
#include "ibsimu.hpp"
#include "error.hpp"
#include "epot_bicgstabsolver.hpp"
#include "epot_mgsolver.hpp"
#include "geometry.hpp"
#include "epot_efield.hpp"
#include "meshvectorfield.hpp"
#include "meshscalarfield.hpp"
#include "particledatabase.hpp"
#include "funct.h"
#include "THCallback.h"
#include "SurfaceInteractionCallback.h"
#include "CallbackThreading.h"

#include <algorithm>
#include <cmath>
#include <iostream>

using namespace std;

// Selects the upstream volume *outside* the beamlet, which set_forced_potential_volume
// then pins to a fixed potential. The nsimp plasma model adds a uniform positive
// compensating charge rho_h at every vacuum node; inside the beamlet the traced negative
// space charge cancels it, outside it nothing does, so the gap between the z-min plane and
// the PG floats to a few volts (~5 V at r >= 10 mm in Single_beamlet-1). The half-width was
// hardcoded at 10 mm; it is a parameter now so the box can be matched to the aperture
// pitch of a multi-beamlet lattice.
class ForcedPot : public CallbackFunctorB_V {
    public:
        ForcedPot( double zmax, double half_width )
            : _zmax( zmax ), _half_width( half_width ) {}
        ~ForcedPot() {}

        virtual bool operator()( const Vec3D &x ) const {
            if( x[2] >= _zmax )
                return( false );
            // A half-width of zero or less pins the WHOLE upstream slab, not just the
            // volume outside the beamlet. A constant potential has zero gradient, so with
            // bfield suppression also active the drift region becomes force-free and the
            // particles cross it in straight lines - which is what should happen inside a
            // quasi-neutral plasma, where the ions are not yet a beam. The meniscus forms
            // further downstream (z ~ 6 mm in Single_beamlet-1), so it is left untouched
            // as long as _zmax stops at the PG.
            if( _half_width <= 0.0 )
                return( true );
            return( fabs(x[0]) > _half_width || fabs(x[1]) > _half_width );
        }

    private:
        double _zmax;
        double _half_width;
};

ManageSimulation::ManageSimulation(const std::string& scan_name, const std::string& foldername) {
    try {
        initializeComponents(scan_name, foldername);
        initializeIbsimu();

        ibsimu.message(1) << endl << "*** SIMULATION INITIALIZED ***" << endl << endl;

    } catch (const exception& e) {
        throw Error(ERROR_LOCATION, "Simulation initialization failed: " + string(e.what()));
    }
}

ManageSimulation::~ManageSimulation() {
    // Cleanup is handled automatically by unique_ptr destructors
}

void ManageSimulation::initializeComponents(const std::string& scan_name, const std::string& foldername) {
    // Initialize managers in dependency order
    parameters = std::unique_ptr<SimulationParameters>(new SimulationParameters());

    const string input_file = foldername + "/" + scan_name + ".json";
    cout << "INPUT FILENAME: " << input_file << endl;

    // Read parameters from the generated JSON case file before configuring output paths.
    parameters->readParametersFromFile(input_file);
    set_active_particle_family(infer_particle_family(parameters->getMIons()));

    fileManager = std::unique_ptr<FileManager>(new FileManager(
        foldername,
        parameters->getOutputSummaryDirectory(),
        parameters->getOutputPlotsDirectory(),
        parameters->getOutputDataDirectory(),
        parameters->getOutputVTKDirectory()));
    geometryManager = std::unique_ptr<GeometryManager>(new GeometryManager());
    fieldManager = std::unique_ptr<FieldManager>(new FieldManager());
    particleManager = std::unique_ptr<ParticleManager>(new ParticleManager());
    diagnosticsManager = std::unique_ptr<DiagnosticsManager>(new DiagnosticsManager());
    
    // Set file tag after directories are configured.
    fileManager->setFileTag(scan_name);
    const vector<string> removed_legacy_summary_files = fileManager->removeLegacySummaryArtifacts();
    if (!removed_legacy_summary_files.empty()) {
        cout << "Removed " << removed_legacy_summary_files.size()
             << " legacy summary artifact(s) for case " << scan_name << endl;
        if (debug) {
            for (size_t index = 0; index < removed_legacy_summary_files.size(); ++index) {
                cout << "  cleanup: " << removed_legacy_summary_files[index] << endl;
            }
        }
    }
    diagnosticsManager->setDensityProfileFilename(parameters->getStrippingDensityProfile());
    // Needed to tell the primary negative ion apart from everything it produces when the
    // plane diagnostics classify species (identify_particle_species scales by it).
    diagnosticsManager->setIonMassU(parameters->getMIons());
    diagnosticsManager->setVTKFolder(fileManager->getVTKFolder());
}

void ManageSimulation::initializeIbsimu() {
    // Initialize IBSIMU settings
    ibsimu.set_message_threshold(MSG_VERBOSE, 1);

    // Worker threads for trajectory tracking.
    //
    // This used to drop to a single thread whenever stripping or surface collisions were
    // enabled, because the callbacks were not thread-safe: they shared one scratch member
    // for the impacted solid, non-atomic warn-once flags, and unsynchronised logfile
    // writes. That penalty applied to the WHOLE run -- every Poisson solve and all primary
    // tracing -- not just the one pass that generates secondaries, so a Monte Carlo run
    // paid an 8x slowdown on top of the cost of the secondaries themselves.
    //
    // The callbacks are now thread-safe (see CallbackThreading.h), and the library side
    // always was: Scheduler documents that any thread may add problems provided the
    // problem vector is locked, and ParticleDataBasePPImp::add_particle already takes that
    // lock, so secondaries created from a worker thread are still traced in the same pass.
    //
    // An EXPLICIT simulation.threadCount always wins, including under debug. `debug` here
    // is driven by logging verbosity (main.cpp sets it from the console/file log levels and
    // the debug-artifact flag), which is routinely on for production runs -- letting that
    // silently force single-threaded execution is exactly the trap this change exists to
    // remove. Callback logging is mutex-guarded now, so debug output stays readable when
    // threaded; only the interleaving order between threads is no longer deterministic.
    // With no explicit count, debug still defaults to 1 so that ad-hoc debugging runs stay
    // reproducible and their log order is meaningful.
    uint requested = parameters ? parameters->getThreadCount() : 0U;
    uint threads = requested > 0U ? requested : (debug ? 1U : 8U);
    ibsimu.set_thread_count(threads);

    // Distinct per-thread random streams are derived from this. Fixing it here keeps a
    // single-threaded run bit-reproducible; with more than one thread the assignment of
    // particles to streams follows OS scheduling, so runs are statistically equivalent but
    // not bit-identical.
    cbthread::set_base_seed(20240917ULL);

    const char* origin = requested > 0U ? " (simulation.threadCount)"
                                       : (debug ? " (default for debug runs; set simulation.threadCount to override)"
                                                : " (default)");
    ibsimu.message(1) << "Trajectory tracking thread count: " << threads << origin << endl;
    logfile << "IBSimu thread count = " << threads << origin << endl;
}

void ManageSimulation::ResetSimulation() {
    // Release before the geometry and particle database it references.
    surfaceCollisionCallback.reset();
    surfaceEventLedger.clear();
    if (diagnosticsManager) diagnosticsManager->setSurfaceEventLedger(NULL);
    if (geometryManager) geometryManager->resetGeometry();
    if (fieldManager) fieldManager->resetFields();
    if (particleManager) particleManager->resetParticles();
}

void ManageSimulation::create_geometry() {
    geometryManager->createGeometry(*parameters, fileManager->getGeomFile());

    if (parameters->getOutputVTKEnabled() && parameters->getOutputVTKExportGeometry()) {
        const string vtk_base = fileManager->getVTKFolder() + fileManager->getFileTag() + "_geometry";
        export_geometry_to_vtk(vtk_base);
    }
}

void ManageSimulation::create_geometry(double z_start, double z_end, double meshsize_multiplier) {
    geometryManager->createGeometry(*parameters, fileManager->getGeomFile(), 
                                   z_start, z_end, meshsize_multiplier);

    if (parameters->getOutputVTKEnabled() && parameters->getOutputVTKExportGeometry()) {
        const string vtk_base = fileManager->getVTKFolder() + fileManager->getFileTag() + "_geometry";
        export_geometry_to_vtk(vtk_base);
    }
}

void ManageSimulation::add_Bfield() {
    string bfield_folder = FieldManager::getBFieldFolder(*parameters);
    fileManager->setBFieldFolder(bfield_folder);
    if (parameters->getMagneticFieldSourceMode() == "directory" && !bfield_folder.empty()) {
        fileManager->setBFieldFn(bfield_folder + "/");
    } else {
        fileManager->setBFieldFn(bfield_folder);
    }
    
    fieldManager->addMagneticField(*parameters, bfield_folder);
}

void ManageSimulation::define_pdb() {
    particleManager->defineParticleDatabase(*geometryManager->getGeometry(), *parameters);
}

void ManageSimulation::define_pdb(const std::string& emittername, bool backstream) {
    particleManager->defineParticleDatabase(*geometryManager->getGeometry(), *parameters,
                                           emittername, backstream);
}

void ManageSimulation::run_simulation() {
    run_simulation(false);
}

void ManageSimulation::run_simulation(bool pdbincycle) {
    if (debug) logfile << "DEBUG: Building geometrical surfaces... " << flush;

    // Discard any callback left over from a previous run_simulation() call: the JEXT
    // current-matching loop in main() recreates the geometry and the particle database
    // between passes, so a retained callback would hold references to freed objects.
    surfaceCollisionCallback.reset();
    surfaceEventLedger.clear();
    if (diagnosticsManager) diagnosticsManager->setSurfaceEventLedger(NULL);

    Geometry* geometry = geometryManager->getGeometry();
    if (!geometry) {
        throw Error(ERROR_LOCATION, "No geometry available for simulation");
    }
    
    if (true) {
        ibsimu.message(1) << "Initialization: mesh generation..." << endl;
        geometry->build_mesh();
        if (debug) logfile << "MESH... " << flush;
    }
    if (true) {
        ibsimu.message(1) << "Initialization: boundary definition..." << endl;
        geometry->build_surface();
        if (debug) logfile << "SURFACES... " << flush;
    }
    if (debug) logfile << "Done!\n" << flush;

    logfile << "Defining solver, plasma, epot, scharge, scharge_ave... " << flush;
    
    // Select solver based on MGSOLVER parameter (0=BiCGSTAB, 1=MG solver)
    EpotSolver* solver = nullptr;
    uint solver_type = parameters->getMGSolver();
    uint meniscus_type = parameters->getShieldModel();

    EpotBiCGSTABSolver* bicgstab_solver = nullptr;
    EpotMGSolver* mg_solver = nullptr;
    
    const double initial_plasma_max_z = parameters->getInitialPlasmaMaxZ();
    InitialPlasma initp( AXIS_Z, initial_plasma_max_z );
    ForcedPot force( parameters->getForcedPotentialMaxZ(),
                     parameters->getForcedPotentialHalfWidth() );

    if (solver_type == 0) {
        logfile << "Using BiCGSTAB solver... " << flush;
        bicgstab_solver = new EpotBiCGSTABSolver(*geometry);
        bicgstab_solver->set_eps(parameters->getBiCGSTABEps());
        bicgstab_solver->set_imax(parameters->getBiCGSTABMaxIterations());
        bicgstab_solver->set_newton_eps(parameters->getBiCGSTABNewtonEps());
        bicgstab_solver->set_newton_imax(parameters->getBiCGSTABNewtonMaxIterations());
        bicgstab_solver->set_gnewton(parameters->getBiCGSTABGloballyConvergentNewton());
        // if (meniscus_type == 1U) {
        //     ibsimu.message(1) << " Setting initial meniscus shield model in BiCGSTAB solver.\n";
        //     // bicgstab_solver->set_shield_plasma(parameters->getTPositive(), parameters->getUPlasma());
        //     // bicgstab_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        //     bicgstab_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        // } else {
        //     ibsimu.message(1) << " Setting initial nsimp plasma model in BiCGSTAB solver.\n";
        //     bicgstab_solver->set_nsimp_initial_plasma( &initp );
        //     bicgstab_solver->set_forced_potential_volume( 0.0, &force );
        // }
        ibsimu.message(1) << " Setting initial plasma model in BiCGSTAB solver.\n";
        bicgstab_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        // bicgstab_solver->set_forced_potential_volume( 0.0, &force );
        solver = bicgstab_solver;
    } else {
        logfile << "Using MG solver... " << flush;
        mg_solver = new EpotMGSolver(*geometry);
        mg_solver->set_levels(parameters->getMGLevels());
        mg_solver->set_mgeps(parameters->getMGTolerance());
        mg_solver->set_mgcycmax(parameters->getMGMaxCycles());
        mg_solver->set_gamma(parameters->getMGGamma());
        mg_solver->set_npre(parameters->getMGPreSmooth());
        mg_solver->set_npost(parameters->getMGPostSmooth());
        mg_solver->set_w(parameters->getMGCoarseRelaxation());
        mg_solver->set_imax(parameters->getMGCoarseMaxIterations());
        mg_solver->set_local_imax(parameters->getMGLocalPlasmaMaxIterations());
        // if (meniscus_type == 1U) {
        //     ibsimu.message(1) << " Setting initial meniscus shield model in MG solver.\n";
        //     // mg_solver->set_shield_plasma(parameters->getTPositive(), parameters->getUPlasma());
        //     // mg_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        //     mg_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        // } else {
        //     ibsimu.message(1) << " Setting initial nsimp plasma model in MG solver.\n";
        //     mg_solver->set_nsimp_initial_plasma( &initp );
        // }
        ibsimu.message(1) << " Setting initial plasma model in MG solver.\n";
        mg_solver->set_initial_plasma(parameters->getUPlasma(), &initp);
        // mg_solver->set_forced_potential_volume( 0.0, &force );
        solver = mg_solver;
    }

    // Opt-in, off by default. set_forced_potential_volume survives the reset_problem() that
    // set_nsimp_plasma does later, so installing it once here covers every iteration. Both
    // solver types inherit it from EpotSolver, hence the single call on the base pointer.
    if (parameters->getForcedPotentialEnabled()) {
        ibsimu.message(1) << " Forcing upstream volume outside the beamlet to "
                          << parameters->getForcedPotentialVolts() << " V: z < "
                          << parameters->getForcedPotentialMaxZ() << " m and |x| or |y| > "
                          << parameters->getForcedPotentialHalfWidth() << " m.\n";
        solver->set_forced_potential_volume(parameters->getForcedPotentialVolts(), &force);
    }

    if (debug) logfile << "Done!" << endl << flush;

    // solver->set_gnewton( true ); // enabled by default in BiCGSTAB, not present for MG solver
    
    // Create field objects
    EpotField* epot = new EpotField(*geometry);
    MeshScalarField* scharge = new MeshScalarField(*geometry);
    MeshScalarField scharge_ave(*geometry);
    
    if (debug) logfile << "Done!" << endl << flush;
    
    logfile << "Defining Bfield... " << flush;
    // Get magnetic field from field manager
    MeshVectorField* bfield = fieldManager->getMagnetic();
    
    // Create zero magnetic field if none exists
    MeshVectorField* zero_bfield = nullptr;
    if (bfield == nullptr) {
        // Create zero magnetic field using the mesh and fout parameters
        bool fout[3] = {true, true, true};  // Enable all components
        zero_bfield = new MeshVectorField(*geometry, fout);
        bfield = zero_bfield;  // Use zero field for calculations
    }
    logfile << "Done!\n" << flush;
    
    logfile << "Defining Efield... " << flush;
    EpotEfield* efield = new EpotEfield(*epot);
    field_extrpl_e efldextrpl[6] = { FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE,
                                     FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE,
                                     FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE };
    efield->set_extrapolation(efldextrpl);
    logfile << "Done!\n" << flush;

    logfile << "Defining particle database... " << flush;
    ParticleDataBase3D* pdb = particleManager->getParticles();
    logfile << "Done!\n" << flush;

    // Magnetic field suppression (if available)
    double usup = 10.0; 
    // Note: NPlasmaBfieldSuppression may need to be instantiated if header is found    
    NPlasmaBfieldSuppression psup( *epot, usup );
    pdb->set_bfield_suppression( &psup );
    
    ibsimu.message(1) << "*** SIMULATION READY ***" << endl;

    // IBSimu accumulates J/v into rhosum once per add_rectangular_beam_* call, so an
    // N-beamlet lattice reports N times the plasma charge density. Every beamlet is
    // extracted from the same plasma and set_nsimp_plasma takes a single scalar density, so
    // what the meniscus model needs is the per-aperture value. 1 for a single-beamlet case,
    // which therefore keeps exactly the rho_h it had before multi-beamlet extraction.
    const double beamlet_count = static_cast<double>(parameters->getBeamletCount());

    double rho_h = pdb->get_rhosum() / beamlet_count; // moved outside the main loop
    double rho_tot = rho_h;
    cout << " RHO_H = " << rho_h << "\n";
    if (beamlet_count > 1.0) {
        ibsimu.message(1) << "Multi-beamlet extraction: plasma reference density divided by "
                          << parameters->getBeamletCount() << " beamlets" << endl;
    }

    uint n_iterations = parameters->getIterations();
    
    // Run main simulation loop
    for (uint i = 0; i < n_iterations; ++i) {
        ibsimu.message(1) << "Start iteration # " << i+1 << "/" << n_iterations << "... ";
        logfile << " Start iteration # " << i+1 << "/" << n_iterations << "...\n" << flush;
        
        if (pdbincycle) {
            // Recreate particle database if needed
            particleManager->defineParticleDatabase(*geometry, *parameters);
            pdb = particleManager->getParticles();

            // The suppression functor lives on the database, and this is a brand-new one:
            // the copy configured before the loop was deleted by setParticles(). Without
            // re-attaching it here, every database that is actually traced runs with a NULL
            // functor, so the magnetic field is applied at full strength inside the plasma
            // where it must be switched off. Not even iteration 1 escaped it, because the
            // database it traces is created at the top of this loop.
            pdb->set_bfield_suppression( &psup );
        }

        // Iteration at which the nonlinear plasma model replaces the crude initial-plasma
        // starting model. Historically the second one (i == 1), which leaves the FIRST trace
        // running in a pure vacuum field: nothing limits the emitted current, so it
        // overshoots the perveance limit badly (-293 mA at the extraction grid against -180
        // converged on Multi_beamlet-2) and that overshoot is what the first nonlinear solve
        // then has to digest. Installing it at i == 0 makes the very first trace
        // perveance-limited instead. rho_h is computed before the loop, so nothing it needs
        // is missing that early. Default keeps the historical iteration.
        const uint plasma_model_iteration =
            parameters->getPlasmaModelFromFirstIteration() ? 0U : 1U;

        if (i == plasma_model_iteration) {
            // Set up plasma conditions for positive ions
            if (meniscus_type == 1U) {
                ibsimu.message(1) << " Setting meniscus shield model in solver.\n";
                solver->set_shield_plasma(parameters->getTPositive(), parameters->getUPlasma());
            } else {
                ibsimu.message(1) << " Setting nsimp plasma model in solver.\n";
                std::vector<double> Ei, rhoi;
                Ei.push_back( parameters->getTPositive() ); // Temperature of positive ions
                double Rf = 0.5;
                rhoi.push_back( (1-Rf)*rho_h );
                double rhop = rho_tot - rho_h*Rf;
                solver->set_nsimp_plasma(rhop, parameters->getUPlasma(), rhoi, Ei);

                std::cout << " rhop = " << rhop << "\n";
                std::cout << " rhoi = ";
                for (size_t idx = 0; idx < rhoi.size(); ++idx) {
                    std::cout << rhoi[idx] << " ";
                }
                std::cout << "\n";
                std::cout << " Uplasma = " << parameters->getUPlasma() << "\n";
                std::cout << " Ei = ";
                for (size_t idx = 0; idx < Ei.size(); ++idx) {
                    std::cout << Ei[idx] << "\n ";
                }
            }
            // std::cout << "\nPress ENTER to continue...";
            // std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            // std::cout << " rhoi " << rhoi << " \n";
            // int xxx;
            // std::cin >> xxx;
        }

        // Poisson tolerance schedule.
        //
        // The outer loop is a Picard iteration: solve for the current space charge, retrace,
        // deposit a new charge density, relax, repeat. Every intermediate potential is
        // therefore thrown away, so solving it to the authored tolerance is wasted work --
        // only the trailing iterations, which set the fixed point the diagnostics and the
        // field exports are taken from, have to be tight.
        //
        // Measured on Multi_beamlet-2 (94 M dof, nsimp plasma): the first iteration is
        // linear and costs 160 BiCGSTAB iterations, while every nonlinear iteration after it
        // runs the Newton loop to its cap and costs ~2200. The cap is reached every time --
        // the solver prints "Maximum number of Newton-Raphson iterations" on each -- so the
        // full price is paid for a solve that never reaches newtonEps anyway. Loosening the
        // Newton tolerance early lets it converge in a few steps instead.
        //
        // Three invariants keep this from changing any answer:
        //   - disabled by default, so an untouched case runs exactly as before;
        //   - the last getSolverScheduleTightenLastIterations() iterations always restore
        //     the authored tolerances, and that count is clamped to at least one;
        //   - the early tolerances are clamped so they can only ever be looser than the
        //     authored ones, never tighter.
        //
        // set_eps/set_newton_eps are not on the EpotSolver base class, so this dispatches on
        // the concrete solver. Only BiCGSTAB has a Newton tolerance; the multigrid solver's
        // nearest equivalent is its cycle tolerance.
        if (parameters->getSolverScheduleEnabled()) {
            const uint tighten_last = parameters->getSolverScheduleTightenLastIterations();
            const bool tight = (i + tighten_last >= n_iterations);

            if (solver_type == 0 && bicgstab_solver != nullptr) {
                const double eps = tight ? parameters->getBiCGSTABEps()
                                         : parameters->getSolverScheduleEarlyEps();
                const double newton_eps =
                    tight ? parameters->getBiCGSTABNewtonEps()
                          : parameters->getSolverScheduleEarlyNewtonEps();
                bicgstab_solver->set_eps(eps);
                bicgstab_solver->set_newton_eps(newton_eps);
                ibsimu.message(1) << "Iteration " << i+1 << "/" << n_iterations
                                  << ": solver tolerance " << (tight ? "tight" : "loose")
                                  << " (eps = " << eps << ", newtonEps = " << newton_eps
                                  << ")" << endl;
                logfile << " Tolerance schedule: iteration " << i+1 << " "
                        << (tight ? "tight" : "loose") << ", eps = " << eps
                        << ", newtonEps = " << newton_eps << "\n" << flush;
            } else if (solver_type == 1 && mg_solver != nullptr) {
                // Only mgeps, the multigrid CYCLE tolerance that createSolver sets from
                // run.solver.multigrid.mgTolerance. Deliberately NOT set_eps(): on this
                // solver that is the coarsest-level SOR tolerance, a different quantity with
                // a 1e-10 default that the run setup never touches. Driving it from the
                // BiCGSTAB residual tolerance, as an earlier version of this block did,
                // loosened the coarse solve by six orders of magnitude -- and did so on the
                // "tight" iterations that are supposed to restore authored accuracy.
                const double mgeps = tight ? parameters->getMGTolerance()
                                           : parameters->getSolverScheduleEarlyMGTolerance();
                mg_solver->set_mgeps(mgeps);
                ibsimu.message(1) << "Iteration " << i+1 << "/" << n_iterations
                                  << ": solver tolerance " << (tight ? "tight" : "loose")
                                  << " (mgTolerance = " << mgeps << ")" << endl;
                logfile << " Tolerance schedule: iteration " << i+1 << " "
                        << (tight ? "tight" : "loose") << ", mgTolerance = " << mgeps
                        << "\n" << flush;
            }
        }

        ibsimu.message(1) << "Iteration " << i+1 << "/" << n_iterations << ": solving Poisson..." << endl;
        solver->solve(*epot, scharge_ave);
        efield->recalculate();

        if (parameters->getOutputVTKEnabled() && parameters->getOutputVTKExportSimulationState()) {
            const std::string& vtk_folder = fileManager->getVTKFolder();
            std::string iter_tag = fileManager->getFileTag() + "_it" + std::to_string(i+1);

            // Save epot and scharge_ave as VTK
            geometryManager->exportPotentialToVTK(*epot, vtk_folder + iter_tag);
            geometryManager->exportSpacechargeToVTK(scharge_ave, vtk_folder + iter_tag);
        }

        if (i > 0) {
            cout << " Reset trajectories...\n";
            pdb->reset_trajectories();
            cout << " Done!\n";
        }
        
        bool debugprint = false;
        if (debug && i == n_iterations-1) {
            debugprint = true;
        }	
        pdb->set_relativistic(true);
        // pdb->set_accuracy(1e-9, 1e-9);
        pdb->set_max_steps(10000);
        
        const vector<double> periodicity = parameters->getPeriodicityBounds();
        vector<double> periodicity_empty; // no periodicity considered for stripping callbacks
        
        // Initialize stripping callbacks if stripping is enabled
        THCallback_strip* thcstr = nullptr;
        THCallback_secondaries* thcsec = nullptr;

        if (parameters->getIncludeStripping() > 0) {
            const std::vector<SimulationParameters::CrossSectionProcessDefinition>& cross_section_processes =
                parameters->getCrossSectionProcesses();
            // Create stripping callback objects if not already created
            if (thcstr == nullptr) {
                // Plain local, not static. The callback constructors take double& so they
                // need an lvalue, which is why this was static; but a static initialises
                // once per process, so a second run_simulation() pass (the JEXT
                // current-matching loop makes up to five) would keep the first value.
                double mass = parameters->getMIons();
                string density_profile = parameters->getStrippingDensityProfile();
                // Same threshold as the secondaries callback below: iterations 1..N-1 and
                // iteration N must gate stripping identically.
                thcstr = new THCallback_strip(debugprint, pdb, mass, periodicity_empty,
                                             cross_section_processes, density_profile,
                                             parameters->getStrippingMinimumZ());
            }
            if (thcsec == nullptr) {
                // Plain local, not static. The callback constructors take double& so they
                // need an lvalue, which is why this was static; but a static initialises
                // once per process, so a second run_simulation() pass (the JEXT
                // current-matching loop makes up to five) would keep the first value.
                double mass = parameters->getMIons();
                string density_profile = parameters->getStrippingDensityProfile();
                double secondary_z_min = parameters->getStrippingMinimumZ();
                thcsec = new THCallback_secondaries(pdb, mass, periodicity, cross_section_processes,
                                                    density_profile,
                                                    secondary_z_min,
                                                    parameters->getStrippingSkipSlowNeutrals());
            }
            
            // Set appropriate callback based on iteration and stripping mode
            if (i < n_iterations - 1) {
                pdb->set_trajectory_handler_callback(thcstr);
                if (debug) logfile << "DEBUG: Using stripping callback (iteration " << i+1 << ")" << endl;
            } else if (parameters->getIncludeStripping() > 1) {
                pdb->set_trajectory_handler_callback(thcsec);
                if (debug) logfile << "DEBUG: Using secondaries callback (final iteration " << i+1 << ")" << endl;
            } else {
                pdb->set_trajectory_handler_callback(thcstr);
                if (debug) logfile << "DEBUG: Using stripping callback (final iteration " << i+1 << ")" << endl;
            }
        }
        
        // Initialize surface collision callback - only on last iteration.
        // The callback caches Geometry& and ParticleDataBase3D*, so it must be rebuilt
        // whenever either has been recreated; surfaceCollisionCallback was cleared at
        // the top of this run_simulation() call for exactly that reason.
        if (parameters->getIncludeSurfaceCollisions() > 0) {
            if (i == n_iterations - 1) {
                // Last iteration: enable surface collisions
                if (!surfaceCollisionCallback) {
                    double mass = parameters->getMIons();
                    bool debug_surf = debugprint || parameters->getSurfaceCollisionsDebug();
                    Geometry* geom = geometryManager->getGeometry();
                    if (geom) {
                        surfaceCollisionCallback.reset(new SurfaceInteractionCallback(
                            *geom,
                            pdb,
                            mass,
                            debug_surf,
                            parameters->getSurfaceCollisionsMinimumZ(),
                            parameters->getSurfaceSecondaryElectronBundle(),
                            parameters->getSurfaceMaxSecondaryElectrons(),
                            parameters->getSurfaceSecondaryElectronEnergyEV()));
                    }
                }
                if (surfaceCollisionCallback) {
                    // Start the net-accounting ledger empty for this tracking pass. Cleared
                    // here rather than in the callback constructor so that a re-entered
                    // final iteration cannot accumulate emissions twice.
                    surfaceEventLedger.clear();
                    surfaceCollisionCallback->setEventLedger(&surfaceEventLedger);
                    diagnosticsManager->setSurfaceEventLedger(&surfaceEventLedger);
                    pdb->set_trajectory_end_callback(surfaceCollisionCallback.get());
                    if (debug) logfile << "DEBUG: Surface collision callback enabled on last iteration" << endl;
                }
            } else {
                // Not last iteration: disable surface collisions
                pdb->set_trajectory_end_callback(nullptr);
                if (debug) logfile << "DEBUG: Surface collision callback disabled (iteration " << i+1 << ")" << endl;
            }
        } else {
            // Surface collisions disabled in parameters
            pdb->set_trajectory_end_callback(nullptr);
        }
    
        
        try {
            ibsimu.message(1) << "Iteration " << i+1 << "/" << n_iterations << ": tracing particles..." << endl;
            ibsimu.message(1) << "Starting particle trajectory calculation..." << endl;
            
            // Check particle database size before iteration
            size_t initial_particles = pdb->size();
            ibsimu.message(1) << "Initial particle count: " << initial_particles << endl;
            
            // Monitor memory usage during secondary particle generation
            if (parameters->getIncludeStripping() > 1) {
                ibsimu.message(1) << "Secondary particle generation enabled - monitoring for instabilities..." << endl;
            }
            
            pdb->iterate_trajectories(*scharge, *efield, *bfield);
            
            // Check particle database size after iteration
            size_t final_particles = pdb->size();
            ibsimu.message(1) << "Final particle count: " << final_particles << endl;
            if (final_particles > initial_particles) {
                ibsimu.message(1) << "Generated " << (final_particles - initial_particles) << " secondary particles" << endl;
            }
            // One random-number stream per worker thread that actually entered a callback.
            ibsimu.message(1) << "Monte Carlo thread streams in use: "
                              << cbthread::stream_count() << endl;
            if (thcsec != nullptr && thcsec->slowNeutralsSkipped() > 0) {
                ibsimu.message(1) << "Slow neutral products accounted but not tracked: "
                                  << thcsec->slowNeutralsSkipped() << endl;
            }
            
            ibsimu.message(1) << "Particle trajectory calculation completed successfully." << endl;
        } catch (Error& e) {
            ibsimu.message(1) << "ERROR: Particle trajectory calculation failed" << endl;
            ibsimu.message(1) << "Error message: " << e.get_error_message() << endl;
            if (parameters->getIncludeStripping() > 1) {
                ibsimu.message(1) << "This crash occurred with secondary particle generation enabled." << endl;
                ibsimu.message(1) << "Possible causes:" << endl;
                ibsimu.message(1) << "  1. Memory overflow from too many secondary particles" << endl;
                ibsimu.message(1) << "  2. Invalid particle parameters in secondary generation" << endl;
                ibsimu.message(1) << "  3. Collision probability calculation issues" << endl;
                ibsimu.message(1) << "  4. Cross-section function returning NaN or infinity" << endl;
                ibsimu.message(1) << "Suggested fixes:" << endl;
                ibsimu.message(1) << "  1. Disable secondaries: set INCLUDE_STRIPPING = 1" << endl;
                ibsimu.message(1) << "  2. Reduce particle density or collision probabilities" << endl;
                ibsimu.message(1) << "  3. Check energy threshold conditions" << endl;
            } else {
                ibsimu.message(1) << "This usually indicates numerical instabilities in the second iteration." << endl;
                ibsimu.message(1) << "Possible solutions:" << endl;
                ibsimu.message(1) << "  1. Reduce mesh size for better stability" << endl;
                ibsimu.message(1) << "  2. Adjust space-charge averaging coefficient (ALPHA)" << endl;
                ibsimu.message(1) << "  3. Modify solver tolerances" << endl;
                ibsimu.message(1) << "  4. Use fewer iterations initially" << endl;
            }
            throw; // Re-throw to allow proper cleanup
        } catch (const std::exception& e) {
            ibsimu.message(1) << "ERROR: Standard exception in particle trajectory calculation: " << e.what() << endl;
            if (parameters->getIncludeStripping() > 1) {
                ibsimu.message(1) << "Secondary particle generation may have caused memory issues" << endl;
            }
            throw;
        } catch (...) {
            ibsimu.message(1) << "ERROR: Unknown exception in particle trajectory calculation" << endl;
            if (parameters->getIncludeStripping() > 1) {
                ibsimu.message(1) << "Unknown crash with secondary particle generation enabled" << endl;
            }
            throw;
        }

        // These callbacks are scoped to this tracking pass. Clear the database pointer
        // before releasing them so a later iteration cannot retain a dangling callback.
        pdb->set_trajectory_handler_callback(nullptr);
        delete thcstr;
        delete thcsec;
        thcstr = nullptr;
        thcsec = nullptr;
        
        rho_tot = pdb->get_rhosum() / beamlet_count;

        // Space charge averaging: scharge_ave = (scharge_old + alpha*scharge_new) / (1+alpha)
        // scharge is NOT modified in-place so the saved file contains the true last-iteration scharge.
        //
        // The i == 0 special case hands the first deposit over at FULL weight. That deposit
        // is the least physical one in the run -- the first solve has no space charge, so
        // emission is not perveance-limited -- and giving it to the first nonlinear solve
        // undamped is what empties the accelerator on iteration two in every run. Damping it
        // routes it through the same relaxation as every other deposit; with scharge_ave
        // still zero that weights it alpha/(1+alpha) rather than 1. Off by default, and it
        // moves the path to the fixed point, not the fixed point.
        if (i == 0 && !parameters->getDampFirstDeposit()) {
            scharge_ave = *scharge;
        } else {
            double coef = parameters->getAlphaCoeff();
            MeshScalarField scharge_scaled(*scharge);
            scharge_scaled *= coef;
            scharge_ave += scharge_scaled;
            scharge_ave *= (1.0/(1.0+coef));
        }
        
        ibsimu.message(1) << " DONE!" << endl;

        const unsigned int iteration_number = static_cast<unsigned int>(i + 1);
        const bool write_iteration_outputs = parameters->getOutputIterationEnabled() &&
            ((iteration_number % parameters->getOutputIterationEveryNIterations()) == 0U ||
             iteration_number == static_cast<unsigned int>(n_iterations));

        if (write_iteration_outputs) {
            fieldManager->setPotential(epot);
            fieldManager->setSpacecharge(scharge);
            fieldManager->setElectric(efield);

            if (parameters->getOutputVTKEnabled() &&
                parameters->getOutputIterationExportSimulationState()) {
                const std::string vtk_base = fileManager->buildIterationVTKBase(iteration_number);
                geometryManager->exportPotentialToVTK(*epot, vtk_base);
                geometryManager->exportSpacechargeToVTK(*scharge, vtk_base);
            }

            if (parameters->getOutputVTKEnabled() &&
                parameters->getOutputIterationExportTracedParticles() &&
                particleManager && particleManager->getParticles() &&
                particleManager->getParticles()->size() > 0) {
                particleManager->exportTrajectoriesToVTK(
                    fileManager->buildIterationVTKBase(iteration_number),
                    parameters->getMIons());
            }
        }

        bool saveITperf = write_iteration_outputs &&
                          parameters->getOutputSummaryEnabled() &&
                          parameters->getOutputIterationExportPlaneDiagnostics();
        if (saveITperf) {
            if (parameters->hasOutputIterationPlaneZPositions()) {
                const vector<double>& iteration_planes = parameters->getOutputIterationPlaneZPositions();
                for (size_t plane_index = 0; plane_index < iteration_planes.size(); ++plane_index) {
                    if (debug) {
                        logfile << "DEBUG:  Iteration summary at z=" << iteration_planes[plane_index] << "\n" << flush;
                    }
                    vector<double> plane_position(1, iteration_planes[plane_index]);
                    const string iterationsfile = fileManager->buildIterationDiagnosticFileForZPosition(
                        iteration_planes[plane_index]
                    );
                    diagnostic_data_alongZ(plane_position, i, iterationsfile, i != 0);
                }
            } else {
                vector<double> zlocitsumEG, zlocitsumOUT;
                Vec3D lastpt = geometry->max();
                double eg_iteration_plane = -1.0;
                if (parameters->hasDiagnosticTransmissionPlaneZPosition()) {
                    eg_iteration_plane = parameters->getDiagnosticTransmissionPlaneZPosition();
                } else {
                    const std::vector<double>& zgrids = geometryManager->getZGrids();
                    if (!zgrids.empty()) {
                        eg_iteration_plane = *std::min_element(zgrids.begin(), zgrids.end());
                    }
                }
                if (eg_iteration_plane >= 0.0) {
                    zlocitsumEG.push_back(eg_iteration_plane);
                }
                zlocitsumOUT.push_back(lastpt[2] - parameters->getMeshSize());

                if (debug && !zlocitsumEG.empty()) logfile << "DEBUG:  Iteration summary at z=" << zlocitsumEG[0] << "\n" << flush;
                if (debug) logfile << "DEBUG:  Iteration summary at z=" << zlocitsumOUT[0] << "\n" << flush;

                const string& iterationsfileEG = fileManager->getIterationsFileEG();
                const string& iterationsfileOUT = fileManager->getIterationsFileOUT();

                if (i==0) {
                    if (!zlocitsumEG.empty()) {
                        diagnostic_data_alongZ(zlocitsumEG, i, iterationsfileEG, false);
                    }
                    diagnostic_data_alongZ(zlocitsumOUT, i, iterationsfileOUT, false);
                }
                else {
                    if (!zlocitsumEG.empty()) {
                        diagnostic_data_alongZ(zlocitsumEG, i, iterationsfileEG, true);
                    }
                    diagnostic_data_alongZ(zlocitsumOUT, i, iterationsfileOUT, true);
                }
                if (zlocitsumEG.empty()) {
                    logfile << "Skipping EG iteration diagnostics because no transmission-plane z position is available\n" << flush;
                }
            }
            if (debug) logfile << "DEBUG:  Iteration summaries saved!\n" << flush;
        }

        if (debug) logfile << "DEBUG:  Iteration " << i+1 << "/" << n_iterations << " completed. Continuing...\n" << flush;
    }

    // Update managers with final fields
    fieldManager->setPotential(epot);
    fieldManager->setSpacecharge(scharge);
    fieldManager->setElectric(efield);

    ibsimu.message(1) << "Simulation end: saving outputs..." << endl;

    if (parameters->getOutputDataEnabled()) {
        const string epotfile = fileManager->getDataFolder() + fileManager->getFileTag() + "_epot.dat";
        const string pdbfile = fileManager->getDataFolder() + fileManager->getFileTag() + "_pdb.dat";
        const string schargefile = fileManager->getDataFolder() + fileManager->getFileTag() + "_scharge.dat";
        const string bfieldfile = fileManager->getDataFolder() + fileManager->getFileTag() + "_bfield.dat";

        epot->save(epotfile);
        pdb->save(pdbfile);
        scharge->save(schargefile);

        // Only save magnetic field if it exists and is not the zero field we created.
        if (bfield != nullptr && zero_bfield == nullptr) {
            bfield->save(bfieldfile);
        } else {
            ofstream bfield_empty(bfieldfile);
            bfield_empty.close();
        }

        ibsimu.message(1) << " Electrostatic potential saved" << endl;
        ibsimu.message(1) << " Space-charge distribution saved" << endl;
        ibsimu.message(1) << " Electric field saved" << endl;
        ibsimu.message(1) << " Magnetic field saved" << endl;
    } else {
        ibsimu.message(1) << "Data output disabled by outputs.data settings; skipping .dat file writes" << endl;
    }

    // Cleanup zero magnetic field if we created it
    if (zero_bfield != nullptr) {
        delete zero_bfield;
        zero_bfield = nullptr;
    }

    // Cleanup dynamically allocated solver
    if (solver != nullptr) {
        delete solver;
        solver = nullptr;
    }
    ibsimu.message(1) << "Simulation completed!" << endl;
}

bool ManageSimulation::check_EGext(double oriJ, double& extsimJ) {
    return particleManager->checkEGExtractedCurrent(oriJ, extsimJ, *parameters);
}

bool ManageSimulation::load_simulation() {
    if (!parameters->getOutputDataEnabled()) {
        ibsimu.message(1) << "Loading from .dat files is disabled because outputs.data.enabled is false" << endl;
        return false;
    }

    ibsimu.message(1) << "Loading simulation from .dat files..." << endl;
    
    // Get file paths
    string data_folder = fileManager->getDataFolder();
    string file_tag = fileManager->getFileTag();
    string epotfile = data_folder + file_tag + "_1_epot.dat";
    string pdbfile = data_folder + file_tag + "_1_pdb.dat";
    string schargefile = data_folder + file_tag + "_1_scharge.dat";
    string bfieldfile = data_folder + file_tag + "_1_bfield.dat";
    
    ibsimu.message(1) << "Data folder: " << data_folder << endl;
    ibsimu.message(1) << "File tag: " << file_tag << endl;
    
    // Check if essential files exist
    ifstream test_epot(epotfile);
    ifstream test_pdb(pdbfile);
    
    if (!test_epot.good()) {
        ibsimu.message(1) << "Error: Potential file not found: " << epotfile << endl;
        test_epot.close();
        return false;
    }
    if (!test_pdb.good()) {
        ibsimu.message(1) << "Error: Particle database file not found: " << pdbfile << endl;
        test_pdb.close();
        return false;
    }
    test_epot.close();
    test_pdb.close();
    
    try {
        // First load geometry (should already be created)
        Geometry* geometry = geometryManager->getGeometry();
        if (!geometry) {
            ibsimu.message(1) << "Error: No geometry available. Create geometry first." << endl;
            return false;
        }
        ibsimu.message(1) << "Using existing geometry" << endl;
        
        // Load electrostatic potential using constructor with geometry
        ibsimu.message(1) << "Loading electrostatic potential from: " << epotfile << endl;
        std::ifstream is_epot(epotfile);
        if (!is_epot.good()) {
            throw Error(ERROR_LOCATION, "couldn't open file '" + epotfile + "'");
        }
        EpotField* epot = new EpotField(is_epot, *geometry);
        is_epot.close();
        fieldManager->setPotential(epot);
        ibsimu.message(1) << "Electrostatic potential loaded successfully" << endl;
        
        // Load space charge if available
        ifstream test_scharge(schargefile);
        if (test_scharge.good()) {
            test_scharge.close();
            ibsimu.message(1) << "Loading space charge from: " << schargefile << endl;
            std::ifstream is_scharge(schargefile);
            if (!is_scharge.good()) {
                throw Error(ERROR_LOCATION, "couldn't open file '" + schargefile + "'");
            }
            MeshScalarField* scharge = new MeshScalarField(is_scharge);
            is_scharge.close();
            fieldManager->setSpacecharge(scharge);
            ibsimu.message(1) << "Space charge loaded successfully" << endl;
        } else {
            ibsimu.message(1) << "Space charge file not found, creating zero field" << endl;
            MeshScalarField* scharge = new MeshScalarField(*geometry);
            fieldManager->setSpacecharge(scharge);
        }
        
        // Load magnetic field if available
        ifstream test_bfield(bfieldfile);
        if (test_bfield.good()) {
            test_bfield.close();
            ibsimu.message(1) << "Loading magnetic field from: " << bfieldfile << endl;
            std::ifstream is_bfield(bfieldfile);
            if (!is_bfield.good()) {
                throw Error(ERROR_LOCATION, "couldn't open file '" + bfieldfile + "'");
            }
            MeshVectorField* bfield = new MeshVectorField(is_bfield);
            is_bfield.close();
            fieldManager->setMagnetic(bfield);
            ibsimu.message(1) << "Magnetic field loaded successfully" << endl;
        } else {
            ibsimu.message(1) << "Magnetic field file not found, creating zero field" << endl;
            bool fout[3] = {true, true, true};
            MeshVectorField* bfield = new MeshVectorField(*geometry, fout);
            fieldManager->setMagnetic(bfield);
        }
        
        // Create electric field from potential
        ibsimu.message(1) << "Creating electric field from potential..." << endl;
        EpotEfield* efield = new EpotEfield(*epot);
        field_extrpl_e efldextrpl[6] = { FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE,
                                         FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE,
                                         FIELD_EXTRAPOLATE, FIELD_EXTRAPOLATE };
        efield->set_extrapolation(efldextrpl);
        fieldManager->setElectric(efield);
        ibsimu.message(1) << "Electric field created successfully" << endl;
        
        // Load particle database using constructor with geometry
        ibsimu.message(1) << "Loading particle database from: " << pdbfile << endl;
        std::ifstream is_pdb(pdbfile);
        if (!is_pdb.good()) {
            throw Error(ERROR_LOCATION, "couldn't open file '" + pdbfile + "'");
        }
        ParticleDataBase3D* pdb = new ParticleDataBase3D(is_pdb, *geometry);
        is_pdb.close();
        particleManager->setParticles(pdb);
        ibsimu.message(1) << "Particle database loaded successfully with " << pdb->size() << " particles" << endl;
        
        ibsimu.message(1) << "All simulation data loaded successfully!" << endl;
        return true;
        
    } catch (const Error& e) {
        ibsimu.message(1) << "IBSimu Error during loading" << endl;
        return false;
    } catch (const exception& e) {
        ibsimu.message(1) << "Standard exception during loading: " << e.what() << endl;
        return false;
    } catch (...) {
        ibsimu.message(1) << "Unknown exception during loading" << endl;
        return false;
    }
}

bool ManageSimulation::trace_particles_with_loaded_fields(bool use_stripping) {
    ibsimu.message(1) << "Starting particle tracing with loaded fields..." << endl;
    
    try {
        // Verify all required fields are loaded
        Geometry* geometry = geometryManager->getGeometry();
        EpotField* epot = fieldManager->getPotential();
        EpotEfield* efield = fieldManager->getElectric();
        MeshVectorField* bfield = fieldManager->getMagnetic();
        MeshScalarField* scharge = fieldManager->getSpacecharge();
        ParticleDataBase3D* pdb = particleManager->getParticles();
        
        if (!geometry || !epot || !efield || !bfield || !scharge || !pdb) {
            ibsimu.message(1) << "Error: Missing required fields or geometry for particle tracing" << endl;
            ibsimu.message(1) << "Geometry: " << (geometry ? "OK" : "MISSING") << endl;
            ibsimu.message(1) << "Potential: " << (epot ? "OK" : "MISSING") << endl;
            ibsimu.message(1) << "Electric: " << (efield ? "OK" : "MISSING") << endl;
            ibsimu.message(1) << "Magnetic: " << (bfield ? "OK" : "MISSING") << endl;
            ibsimu.message(1) << "Space charge: " << (scharge ? "OK" : "MISSING") << endl;
            ibsimu.message(1) << "Particles: " << (pdb ? "OK" : "MISSING") << endl;
            return false;
        }
        
        ibsimu.message(1) << "All fields verified. Starting particle tracing..." << endl;
        ibsimu.message(1) << "Number of particles to trace: " << pdb->size() << endl;
        
        // Set up magnetic field suppression
        double usup = 10.0; 
        NPlasmaBfieldSuppression psup(*epot, usup);
        pdb->set_bfield_suppression(&psup);
        
        // Set relativistic mode
        pdb->set_relativistic(true);
        
        // Initialize stripping callbacks if requested
        THCallback_strip* thcstr = nullptr;
        THCallback_secondaries* thcsec = nullptr;
        
        if (use_stripping && parameters->getIncludeStripping() > 0) {
            ibsimu.message(1) << "Setting up stripping callbacks..." << endl;
            
            double mass = parameters->getMIons();
            string density_profile = parameters->getStrippingDensityProfile();
            vector<double> periodicity_empty; // no periodicity for main stripping
            const std::vector<SimulationParameters::CrossSectionProcessDefinition>& cross_section_processes =
                parameters->getCrossSectionProcesses();
            
            thcstr = new THCallback_strip(false, pdb, mass, periodicity_empty,
                                          cross_section_processes, density_profile,
                                          parameters->getStrippingMinimumZ());
            
            // if (parameters->getIncludeStripping() > 1) {
            if (true) { // Always create secondaries callback for tracing if stripping is enabled
                const vector<double> periodicity = parameters->getPeriodicityBounds();
                double secondary_z_min = parameters->getStrippingMinimumZ();
                thcsec = new THCallback_secondaries(pdb, mass, periodicity, cross_section_processes,
                                                    density_profile,
                                                    secondary_z_min,
                                                    parameters->getStrippingSkipSlowNeutrals());
                pdb->set_trajectory_handler_callback(thcsec);
                ibsimu.message(1) << "Using secondaries stripping callback" << endl;
                
                // Add warning about potential memory issues
                ibsimu.message(1) << "WARNING: Secondary particle generation enabled" << endl;
                ibsimu.message(1) << "This may cause memory issues or crashes with large particle numbers" << endl;
                ibsimu.message(1) << "Current particle count: " << pdb->size() << endl;
                
            } else {
                pdb->set_trajectory_handler_callback(thcstr);
                ibsimu.message(1) << "Using basic stripping callback" << endl;
            }
        } else {
            ibsimu.message(1) << "Stripping disabled for particle tracing" << endl;
        }
        
        // Initialize surface collision callback (secondary particle generation)
        SurfaceInteractionCallback* thc_surf = nullptr;
        
        if (parameters->getIncludeSurfaceCollisions() > 0) {
            ibsimu.message(1) << "Setting up surface collision callback..." << endl;
            
            double mass = parameters->getMIons();
            bool debug_surf = debug || parameters->getSurfaceCollisionsDebug();
            
            thc_surf = new SurfaceInteractionCallback(
                *geometry,
                pdb,
                mass,
                debug_surf,
                parameters->getSurfaceCollisionsMinimumZ(),
                parameters->getSurfaceSecondaryElectronBundle(),
                parameters->getSurfaceMaxSecondaryElectrons(),
                parameters->getSurfaceSecondaryElectronEnergyEV());
            pdb->set_trajectory_end_callback(thc_surf);
            
            ibsimu.message(1) << "Surface collision callback enabled" << endl;
            ibsimu.message(1) << "  - Electron backscattering and secondary emission" << endl;
            ibsimu.message(1) << "  - Ion backscattering and secondary electron emission" << endl;
            ibsimu.message(1) << "  - Surface-generated particles use generation offset +101" << endl;
        } else {
            ibsimu.message(1) << "Surface collisions disabled" << endl;
        }
        
        // Reset trajectories before tracing
        pdb->reset_trajectories();
        ibsimu.message(1) << "Particle trajectories reset" << endl;
        
        // Perform particle tracing
        ibsimu.message(1) << "Iterating particle trajectories..." << endl;
        pdb->iterate_trajectories(*scharge, *efield, *bfield);
        ibsimu.message(1) << "Particle trajectory iteration completed successfully!" << endl;
        
        if (parameters->getOutputDataEnabled()) {
            const string pdb_traced_file = fileManager->getDataFolder() + fileManager->getFileTag() + "_traced_pdb.dat";
            pdb->save(pdb_traced_file);
            ibsimu.message(1) << "Traced particle database saved to: " << pdb_traced_file << endl;
        }
        
        // Export traced particle trajectories
        if (parameters->getOutputVTKEnabled() && parameters->getOutputVTKExportTracedParticles() &&
            particleManager && particleManager->getParticles() && particleManager->getParticles()->size() > 0) {
            const string vtk_base = fileManager->getVTKFolder() + fileManager->getFileTag() + "_traced";
            particleManager->exportTrajectoriesToVTK(vtk_base, parameters->getMIons());
            ibsimu.message(1) << "Traced trajectories exported to VTK: " << vtk_base << "_trajectories.vtk" << endl;
        }
        
        // Cleanup stripping callbacks
        if (thcstr) delete thcstr;
        if (thcsec) delete thcsec;
        
        ibsimu.message(1) << "Particle tracing with loaded fields completed successfully!" << endl;
        return true;
        
    } catch (const Error& e) {
        ibsimu.message(1) << "IBSimu Error during particle tracing" << endl;
        return false;
    } catch (const exception& e) {
        ibsimu.message(1) << "Standard exception during particle tracing: " << e.what() << endl;
        return false;
    } catch (...) {
        ibsimu.message(1) << "Unknown exception during particle tracing" << endl;
        return false;
    }
}

void ManageSimulation::diagnostic_data_alongZ(const vector<double>& diagzpos, int iteration, 
                                             const std::string& outfile, bool append_at_end) {
    // Use the enhanced diagnostics function with field calculations
    diagnosticsManager->generateDiagnosticData(diagzpos, iteration, outfile, append_at_end,
                                              particleManager->getParticles(),
                                              geometryManager->getGeometry(),
                                              fieldManager->getPotential(),
                                              fieldManager->getMagnetic());
}

void ManageSimulation::diagnostic_data_alongZ(const vector<double>& diagzpos, int iteration, 
                                             const std::string& outfile) {
    diagnostic_data_alongZ(diagzpos, iteration, outfile, false);
}

void ManageSimulation::plot_simulation(int argc, char **argv) {
    if (!parameters->getOutputPlotsEnabled()) {
        ibsimu.message(1) << "Plot generation disabled by outputs.plots settings" << endl;
        return;
    }

    diagnosticsManager->createPlots(argc, argv,
                                   *parameters,
                                   geometryManager->getGeometry(),
                                   fieldManager->getPotential(),
                                   fieldManager->getMagnetic(),
                                   fieldManager->getElectric(),
                                   fieldManager->getSpacecharge(),
                                   particleManager->getParticles(),
                                   fileManager->getPlotFolder(),
                                   fileManager->getFileTag());
}

void ManageSimulation::plot_simulation(int argc, char **argv, particle_kind pk) {
    if (!parameters->getOutputPlotsEnabled()) {
        ibsimu.message(1) << "Plot generation disabled by outputs.plots settings" << endl;
        return;
    }

    diagnosticsManager->createPlots(argc, argv,
                                   *parameters,
                                   geometryManager->getGeometry(),
                                   fieldManager->getPotential(),
                                   fieldManager->getMagnetic(),
                                   fieldManager->getElectric(),
                                   fieldManager->getSpacecharge(),
                                   particleManager->getParticles(),
                                   particleManager->getParticleSpecies(),
                                   pk,
                                   fileManager->getPlotFolder(),
                                   fileManager->getFileTag());
}

void ManageSimulation::analysis(double zlocsummary) {
    if (!parameters->getOutputSummaryEnabled()) {
        ibsimu.message(1) << "Summary output disabled by outputs.summary settings" << endl;
        return;
    }

    std::vector<double> diagnostic_grid_ranges = geometryManager->getZGrids();

    // Use enhanced analysis with field calculations
    diagnosticsManager->performAnalysis(particleManager->getParticles(), *parameters,
                                       geometryManager->getGeometry(),
                                       fieldManager->getPotential(),
                                       fieldManager->getMagnetic(),zlocsummary,
                                       particleManager->getParticleSpecies(),
                                       true, fileManager.get(),
                                       diagnostic_grid_ranges);
}

void ManageSimulation::fill_particle_dbs() {
    particleManager->fillParticleDatabases(*parameters);
}

void ManageSimulation::print_traj_to_txt(const std::string& filename) {
    diagnosticsManager->printTrajectoryData(filename, particleManager->getParticles());
}

std::string ManageSimulation::save_emitter(const std::string& emitname, double zloc) {
    if (!parameters->getOutputSummaryEnabled()) {
        ibsimu.message(1) << "Emitter export disabled by outputs.summary settings" << endl;
        return std::string();
    }

    const std::string& configured = parameters->getDiagnosticEmitterExportFormat();
    EmitterExportFormat format = EMITTER_EXPORT_TEXT;
    if (configured == "binary") {
        format = EMITTER_EXPORT_BINARY;
    } else if (configured == "both") {
        format = EMITTER_EXPORT_BOTH;
    }

    return particleManager->saveEmitter(fileManager->getFileTag()+emitname, zloc,
                                        fileManager->getOutputSummaryFolder(), format);
}

void ManageSimulation::particles_end_location() {
    particleManager->analyzeParticleEndLocations(*parameters);
}

std::vector<double> ManageSimulation::analyze_grid_power_loads(particle_kind pk) {
    if (!particleManager->getParticles() || !geometryManager->getGeometry()) {
        ibsimu.message(1) << "Error: Missing particle database or geometry for grid power analysis" << endl;
        return std::vector<double>();
    }

    double mesh_size = parameters->getMeshSize();
    double ionmass = parameters->getMIons();

    ibsimu.message(1) << "Analyzing grid power loads..." << endl;

    // Call the diagnostics manager to perform the analysis
    std::vector<double> power_results = diagnosticsManager->analyzeGridPowerLoads(
        particleManager->getParticles(),
        *parameters,
        mesh_size,
        geometryManager->getGeometry(),
        ionmass,
        fileManager->getOutputSummaryFolder(),
        fileManager->getFileTag(),
        pk
    );
    
    ibsimu.message(1) << "Grid power analysis completed. Found " << power_results.size() << " power values." << endl;
    
    return power_results;
}

void ManageSimulation::set_file_tag(const std::string& filetag) {
    fileManager->setFileTag(filetag);
}

// PowerStruct implementation (kept for compatibility)
void PowerStruct::add(const Particle3D &pp) {
    Vec3D x = pp.location();
    Vec3D vel = pp.velocity();
    size_t ps = identify_particle_species(pp.m(), pp.q(), ionmass);
    // Exclude only un-extracted PRIMARY negative ions returning to the source: those are an
    // artifact of the plasma/meniscus model, not a beam load. The previous test omitted the
    // generation check and so also discarded stripped and surface-backscattered negative
    // ions travelling upstream, which are a genuine load. Callers that need the excluded
    // tally use the same predicate (see DiagnosticsManager::analyzeGridPowerLoads).
    bool addpart = !is_unextracted_primary_negative_ion(pp.m(), pp.q(), vel[2], pp.gen(), ionmass);

    if (addpart) {
        xdata.push_back(x[0]);
        ydata.push_back(x[1]);
        zdata.push_back(x[2]);

        kinddata.push_back(static_cast<int>(ps));
        vxdata.push_back(vel[0]);
        vydata.push_back(vel[1]);
        vzdata.push_back(vel[2]);
        mdata.push_back(pp.m());
        // Relativistic kinetic energy, in JOULES. The non-relativistic 0.5*m*v^2
        // underestimates badly for electrons -- 13.5% at 52.5 keV, 23% at 100 keV, 77% at
        // 1 MeV -- and electrons carry the large majority of the grid power load. Heavy
        // species are unaffected (<0.1%). This is the same expression already used in
        // THCallback.h:322, where the non-relativistic form was abandoned (it is still
        // there, commented out, at :321). velocity() returns true v, not gamma*v: the
        // iterator guards v2 >= SPEED_C2 and forms 1 - v2/SPEED_C2 directly
        // (particles.cpp:264-267).
        double v2 = vel.ssqr();
        double Ekin;
        if (std::isfinite(v2) && v2 > 0.0 && v2 < SPEED_C2) {
            Ekin = pp.m() * SPEED_C2 * (1.0 / sqrt(1.0 - v2 / SPEED_C2) - 1.0);
        } else {
            Ekin = 0.5 * pp.m() * v2;   // v = 0, or non-finite: fall back
        }

        // Derive power and current from ONE particle rate, rather than from a voltage.
        // The old form was power = IQ * (Ekin/q), which had two defects:
        //
        //  * Power inherited the sign of IQ/q. For a neutral, q == 0 was replaced by
        //    +CHARGE_E while IQ stays negative (child_particle_current keeps IQ negative
        //    for neutral and negative species), so every neutral deposited NEGATIVE power
        //    and silently cancelled real load. Energy deposition is unsigned: an atom does
        //    not cool a grid.
        //  * For a neutral, IQ is a particle-number-rate proxy, not a current, so its
        //    contribution to a current total is meaningless -- yet it was summed in.
        //    Observed in MTF_J_SEC_0_H0_grid_power_summary.txt: 0.002484 A of "current"
        //    at Z_max_exit from 1150 neutral H0 macroparticles.
        //
        // rate [1/s] * Ekin [J] = W is unconditionally positive, and the current is formed
        // from the *signed physical charge*, which is exactly zero for a neutral. For any
        // charged species rate*q == |IQ|*sign(q) == IQ, so no charged current changes.
        double q_raw   = pp.q();                              // signed [C]; 0 for neutrals
        double q_scale = (q_raw == 0.0) ? CHARGE_E : fabs(q_raw);
        double rate    = fabs(pp.IQ()) / q_scale;             // macroparticles per second

        wdata.push_back(rate * Ekin);                         // W, always >= 0
        curdata.push_back(q_raw == 0.0 ? 0.0 : rate * q_raw); // A, signed; 0 for neutrals
        // Equivalent current: the current this flux would carry if singly charged. Unsigned,
        // populated for every species including neutrals, and never summed into a current
        // total -- it exists so neutral flux stays visible (the NBI convention, e.g. "17 A
        // equivalent of neutral deuterium").
        eqcurdata.push_back(rate * CHARGE_E);
        qdata.push_back(q_raw);
        gendata.push_back(pp.gen());
    }
}

void PowerStruct::calculate_total_power() {
    total_power = 0.;
    total_current = 0.;
    total_equivalent_current = 0.;

    total_power_perspecies.assign(particle_kind_count(), 0.0);
    total_current_perspecies.assign(particle_kind_count(), 0.0);
    total_equivalent_current_perspecies.assign(particle_kind_count(), 0.0);

    breakdown.clear();

    for (size_t ii = 0; ii < wdata.size(); ii++) {
        total_power += wdata[ii];
        total_current += curdata[ii];
        total_equivalent_current += eqcurdata[ii];
        if (kinddata[ii] >= 0 && kinddata[ii] < static_cast<int>(total_power_perspecies.size())) {
            total_power_perspecies[kinddata[ii]] += wdata[ii];
            total_current_perspecies[kinddata[ii]] += curdata[ii];
            total_equivalent_current_perspecies[kinddata[ii]] += eqcurdata[ii];
        }

        // Species x generation cell. Keyed on the RAW generation and on the raw kind, so
        // PARTICLE_WRONG (-1) gets its own cell rather than being dropped -- the
        // per-species slots above skip it, which is why Sum(per-species) did not previously
        // reconcile with total_power. A std::map replaces the former fixed 6-element
        // pergen vectors, which a raw gen >= 101 indexed straight past the end of.
        PowerBreakdownEntry& cell = breakdown[PowerBreakdownKey(kinddata[ii], gendata[ii])];
        cell.power += wdata[ii];
        cell.current += curdata[ii];
        cell.equivalent_current += eqcurdata[ii];
        cell.count += 1;
    }
}

void PowerStruct::print(const std::string &filename) {
    ofstream ostr(filename.c_str());
    if (!ostr.is_open()) {
        cerr << "Error: Could not open file " << filename << " for writing\n";
        return;
    }
    
    ostr << "x\ty\tz\tvx\tvy\tvz\tm\tpower\tcurr\teqcurr\tcharge\tgen\tkind\n";
    for (size_t i = 0; i < xdata.size(); i++) {
        ostr << setw(12) << xdata[i] << "\t"
             << setw(12) << ydata[i] << "\t"
             << setw(12) << zdata[i] << "\t"
             << setw(12) << vxdata[i] << "\t"
             << setw(12) << vydata[i] << "\t"
             << setw(12) << vzdata[i] << "\t"
             << setw(12) << mdata[i] << "\t"
             << setw(12) << wdata[i] << "\t"
             << setw(12) << curdata[i] << "\t"
             << setw(12) << eqcurdata[i] << "\t"
             << setw(12) << qdata[i] << "\t"
             << setw(12) << gendata[i] << "\t"
             << setw(12) << kinddata[i] << "\n";
    }
    ostr << "\n";
    ostr.close();
}

void ManageSimulation::export_for_paraview(const std::string& base_filename) {
    ibsimu.message(1) << "Exporting simulation data for ParaView visualization..." << endl;
    
    // Export geometry
    if (geometryManager && geometryManager->getGeometry()) {
        // Only export solid boundaries during simulation run
        // (Other VTK export functions remain available for debugging)
        geometryManager->exportSolidsToVTK(base_filename);
    } else {
        ibsimu.message(1) << "Warning: No geometry available for export" << endl;
    }
    
    // Export potential field if available
    if (fieldManager && fieldManager->getPotential()) {
        geometryManager->exportPotentialToVTK(*fieldManager->getPotential(), base_filename);
    } else {
        ibsimu.message(1) << "Warning: No potential field available for export" << endl;
    }
    
    ibsimu.message(1) << "ParaView export completed with base filename: " << base_filename << endl;
    ibsimu.message(1) << "Files created:" << endl;
    ibsimu.message(1) << "  - " << base_filename << "_solids.vtk (solid boundaries)" << endl;
    ibsimu.message(1) << "  - " << base_filename << "_potential.vtk (potential field)" << endl;
}

void ManageSimulation::export_geometry_to_vtk(const std::string& base_filename) {
    if (!parameters->getOutputVTKEnabled() || !parameters->getOutputVTKExportGeometry()) {
        ibsimu.message(1) << "Geometry VTK export disabled by outputs.vtk settings" << endl;
        return;
    }

    // Create VTK directory if it doesn't exist
    string vtk_dir = base_filename.substr(0, base_filename.find_last_of('/'));
    FileManager::ensureDirectory(vtk_dir);
    
    ibsimu.message(1) << "Exporting geometry to VTK format at simulation start..." << endl;
    ibsimu.message(1) << "VTK directory: " << vtk_dir << endl;
    
    // Export geometry if available
    if (geometryManager && geometryManager->getGeometry()) {
        // Only export solid boundaries during simulation run
        // (Other VTK export functions remain available for debugging)
        geometryManager->exportSolidsToVTK(base_filename);
        
        ibsimu.message(1) << "Geometry VTK export completed!" << endl;
        ibsimu.message(1) << "Files created in " << vtk_dir << ":" << endl;
        ibsimu.message(1) << "  - " << base_filename.substr(base_filename.find_last_of('/')+1) << "_solids.vtk (solid boundaries)" << endl;
    } else {
        ibsimu.message(1) << "Warning: No geometry available for VTK export" << endl;
    }
}

void ManageSimulation::save_results_to_vtk() {
    if (!parameters->getOutputVTKEnabled()) {
        ibsimu.message(1) << "VTK export disabled by outputs.vtk settings" << endl;
        return;
    }

    if (!parameters->getOutputVTKExportSimulationState() &&
        !parameters->getOutputVTKExportTracedParticles() &&
        !parameters->getOutputVTKExportGeometry()) {
        ibsimu.message(1) << "All end-of-run VTK exports disabled by outputs.vtk settings" << endl;
        return;
    }

    // Export complete simulation results to VTK format for ParaView visualization
    string vtk_base = fileManager->getVTKFolder() + fileManager->getFileTag() + "_simulation";

    export_simulation_results_to_vtk(vtk_base, fieldManager->getSpacecharge());

}

void ManageSimulation::export_simulation_results_to_vtk(const std::string& base_filename,
                                                        const MeshScalarField* scharge) {
    if (!geometryManager || !geometryManager->getGeometry()) {
        ibsimu.message(1) << "Warning: No geometry available for VTK export" << endl;
        return;
    }
    
    // Create VTK directory if it doesn't exist
    string vtk_dir = base_filename.substr(0, base_filename.find_last_of('/'));
    FileManager::ensureDirectory(vtk_dir);
    
    ibsimu.message(1) << "Exporting complete simulation results to VTK format..." << endl;
    
    // Export space-charge field
    if (parameters->getOutputVTKExportSimulationState()) {
        if (scharge) {
            geometryManager->exportSpacechargeToVTK(*scharge, base_filename);
        } else {
            ibsimu.message(1) << "Warning: No space-charge field available for VTK export" << endl;
        }
    }
    
    // Export particle trajectories
    if (parameters->getOutputVTKExportTracedParticles() &&
        particleManager && particleManager->getParticles() && particleManager->getParticles()->size() > 0) {
        particleManager->exportTrajectoriesToVTK(base_filename, parameters->getMIons());
    } else if (parameters->getOutputVTKExportTracedParticles()) {
        ibsimu.message(1) << "Warning: No particle trajectories available for VTK export" << endl;
    }
    
    // Export potential field (already available but let's add it for completeness)
    if (parameters->getOutputVTKExportSimulationState()) {
        if (fieldManager && fieldManager->getPotential()) {
            geometryManager->exportPotentialToVTK(*fieldManager->getPotential(), base_filename);
        } else {
            ibsimu.message(1) << "Warning: No potential field available for VTK export" << endl;
        }
    }
    
    // Export geometry boundaries when requested.
    if (parameters->getOutputVTKExportGeometry()) {
        geometryManager->exportSolidsToVTK(base_filename);
    }
    
    ibsimu.message(1) << "VTK export completed! Files created in " << vtk_dir << ":" << endl;
    ibsimu.message(1) << "  - " << base_filename.substr(base_filename.find_last_of('/')+1) << "_scharge.vtk (space-charge field)" << endl;
    ibsimu.message(1) << "  - " << base_filename.substr(base_filename.find_last_of('/')+1) << "_trajectories.vtk (particle trajectories)" << endl;
    ibsimu.message(1) << "  - " << base_filename.substr(base_filename.find_last_of('/')+1) << "_potential.vtk (potential field)" << endl;
    ibsimu.message(1) << "  - " << base_filename.substr(base_filename.find_last_of('/')+1) << "_solids.vtk (solid boundaries)" << endl;
}
