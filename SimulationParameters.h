#ifndef SIMULATIONPARAMETERS_H_
#define SIMULATIONPARAMETERS_H_

#include <sys/types.h>

#include <cmath>   // M_PI, for ParticleSourceDefinition::emissionAreaM2()

#include <map>
#include <string>
#include <vector>

class SimulationParameters {
public:
    struct GeometryAperturePattern {
        std::string layout;
        uint countX;
        uint countY;
        double pitchXMeters;
        double pitchYMeters;
        double marginMeters;
        double xOffsetMeters;
        double yOffsetMeters;
        double rowShiftXMeters;
        bool outsidePatternIsSolid;

        GeometryAperturePattern()
            : layout("single"),
              countX(1U),
              countY(1U),
              pitchXMeters(0.0),
              pitchYMeters(0.0),
              marginMeters(0.0),
              xOffsetMeters(0.0),
              yOffsetMeters(0.0),
              rowShiftXMeters(0.0),
              outsidePatternIsSolid(true) {}
    };

    struct GeometrySolidDefinition {
        std::string name;
        std::string kind;
        std::string role;
        int stage;
        int boundaryId;
        bool hasExplicitVoltage;
        double voltageVolts;
        std::vector<double> zProfileMeters;
        std::vector<double> rProfileMeters;
        std::vector<double> roundingRadiiMeters;
        GeometryAperturePattern aperturePattern;

        GeometrySolidDefinition()
            : stage(-1),
              boundaryId(-1),
              hasExplicitVoltage(false),
              voltageVolts(0.0) {}
    };

    struct BoundaryConditionDefinition {
        std::string name;
        std::string conditionType;
        double value;

        BoundaryConditionDefinition()
            : conditionType("dirichlet"),
              value(0.0) {}
    };

    struct ParticleTypeDefinition {
        std::string id;
        std::string name;
        std::string kind;
        double chargeState;
        double massU;
        bool sourceable;

        ParticleTypeDefinition()
            : chargeState(0.0),
              massU(0.0),
              sourceable(false) {}
    };

    struct ParticleSourceDefinition {
        std::string id;
        std::string name;
        std::string particleTypeId;
        std::string kind;
        std::string sourceModel;
        double chargeState;
        double massU;
        uint particleCount;
        double currentDensityAm2;
        double perpendicularTemperatureEV;
        double parallelTemperatureEV;
        double axialEnergyEV;
        std::vector<double> centerMeters;
        std::vector<double> mainDirection;
        std::vector<double> inPlaneReferenceDirection;
        // Emission footprint. widthMeters/heightMeters describe the "uniform" rectangle;
        // radiusMeters describes the "cylindrical" disc. Exactly one pair is meaningful for
        // a given sourceModel, which is why every consumer should ask emissionAreaM2()
        // rather than reaching for the dimensions directly -- the beam current, and with it
        // the halo current, is J times that area whichever shape is in use.
        double widthMeters;
        double heightMeters;
        double radiusMeters;
        // Which beamlet of a patterned extraction this source feeds. Written by the
        // multi-beamlet expansion in the Python workflow; 1 / 0 / 0 for a case that was
        // never expanded, so a single-beamlet run reports beamlet 1 rather than "unknown".
        int beamletIndex;
        int beamletColumn;
        int beamletRow;

        ParticleSourceDefinition()
            : chargeState(0.0),
              massU(0.0),
              particleCount(0U),
              currentDensityAm2(0.0),
              perpendicularTemperatureEV(0.0),
              parallelTemperatureEV(0.0),
              axialEnergyEV(0.0),
              centerMeters(3, 0.0),
              mainDirection(3, 0.0),
              inPlaneReferenceDirection(3, 0.0),
              widthMeters(0.0),
              heightMeters(0.0),
              radiusMeters(0.0),
              beamletIndex(1),
              beamletColumn(0),
              beamletRow(0) {}

        /*! \brief True when this source emits from a disc rather than a rectangle. */
        bool isCylindrical() const { return sourceModel == "cylindrical"; }

        /*! \brief Area of the emission surface in m^2.
         *
         *  The single place that knows how a source model maps to an area. Total emitted
         *  current is currentDensityAm2 times this, which is what the beam-halo fraction is
         *  taken of; deriving it from widthMeters*heightMeters regardless of model would
         *  silently give a disc source the current of a rectangle that does not exist.
         */
        double emissionAreaM2() const {
            return isCylindrical() ? M_PI * radiusMeters * radiusMeters
                                   : widthMeters * heightMeters;
        }
    };

    struct MagneticFieldDefinition {
        std::string name;
        std::string sourceType;
        double scale;
        std::vector<double> constantValue;
        std::string filePath;

        MagneticFieldDefinition()
            : scale(1.0),
              constantValue(3, 0.0) {}
    };

        struct CrossSectionProcessProductDefinition {
            std::string particleKind;
            std::string speedClass;
            uint count;

            CrossSectionProcessProductDefinition()
                : count(1U) {}
        };

        struct CrossSectionProcessDefinition {
            std::string processId;
            std::string name;
            std::string projectileKind;
            std::string projectileFate;
                std::string sourcePath;
                uint fitDegree;
                std::vector<double> coefficients;
                bool scaleEnergyByIonMass;
                double minimumEnergyEV;
                double maximumEnergyEV;
            std::vector<CrossSectionProcessProductDefinition> products;

                CrossSectionProcessDefinition()
                        : fitDegree(0U),
                            scaleEnergyByIonMass(true),
                            minimumEnergyEV(0.0),
                            maximumEnergyEV(-1.0) {}
        };

    struct DiagnosticGridRangeDefinition {
                int id;
                bool includeInTotal;

        DiagnosticGridRangeDefinition()
                        : id(0),
                            includeInTotal(false) {}
    };

    struct DiagnosticMeniscusPlotDefinition {
        bool enabled;
        double zMinMeters;
        double zMaxMeters;
        double transverseMinMeters;
        double transverseMaxMeters;

        DiagnosticMeniscusPlotDefinition()
            : enabled(true),
              zMinMeters(0.0),
              zMaxMeters(0.034),
              transverseMinMeters(-0.01),
              transverseMaxMeters(0.01) {}
    };

private:
    uint B_ISON;
    uint INCLUDE_STRIPPING;
    uint INCLUDE_SURFACE_COLLISIONS;
    double ELECTRONS;

    double M_IONS;
    double Q_IONS;
    double J_ION;
    double TPERP;
    double TPAR;
    double E0_Z;
    double U_PLASMA;
    double INITIAL_PLASMA_MAX_Z;
    uint N_PARTICLES;

    double EG_VOLTAGE;
    double GG_VOLTAGE;
    double REP_VOLTAGE;
    double G1_VOLTAGE;
    double G2_VOLTAGE;
    double G3_VOLTAGE;
    double G4_VOLTAGE;
    double G5_VOLTAGE;

    double MESH_SIZE;
    uint ITERATIONS;
    uint BEAMLET_COUNT;
    uint SPLIT_DOMAIN;
    double JTOLERANCE;
    double ALPHA_COEFF;
    double T_POSITIVE;
    uint N_SOLIDS;
    uint MGSOLVER;
    uint SHIELD_MODEL;
    double BICGSTAB_EPS;
    uint BICGSTAB_MAX_ITERATIONS;
    double BICGSTAB_NEWTON_EPS;
    uint BICGSTAB_NEWTON_MAX_ITERATIONS;
    uint BICGSTAB_GLOBALLY_CONVERGENT_NEWTON;
    uint MG_LEVELS;
    double MG_TOLERANCE;
    uint MG_MAX_CYCLES;
    uint MG_GAMMA;
    uint MG_PRE_SMOOTH;
    uint MG_POST_SMOOTH;
    double MG_COARSE_RELAXATION;
    uint MG_COARSE_MAX_ITERATIONS;
    uint MG_LOCAL_PLASMA_MAX_ITERATIONS;

    uint SOLVER_SCHEDULE_ENABLED;
    double SOLVER_SCHEDULE_EARLY_EPS;
    double SOLVER_SCHEDULE_EARLY_NEWTON_EPS;
    uint SOLVER_SCHEDULE_TIGHTEN_LAST;

    uint DAMP_FIRST_DEPOSIT;
    uint PLASMA_MODEL_FROM_FIRST_ITERATION;

    uint FORCED_POT_ENABLED;
    double FORCED_POT_VOLTS;
    double FORCED_POT_MAX_Z;
    double FORCED_POT_HALF_WIDTH;

    double EXT_GAP;

    double DOMAIN_X_SIZE;
    double DOMAIN_Y_SIZE;
    double DOMAIN_Z_SIZE;
    double DOMAIN_Z_START;

    double EGEXTJ;
    uint domain_ii;
    std::string GEOMETRY_SOURCE_MODE;
    std::vector<GeometrySolidDefinition> GENERATED_GEOMETRY_SOLIDS;
    std::vector<ParticleTypeDefinition> PARTICLE_TYPES;
    std::vector<ParticleSourceDefinition> PARTICLE_SOURCES;
    std::map<int, BoundaryConditionDefinition> EXPLICIT_BOUNDARY_CONDITIONS;
    std::string MAGNETIC_FIELD_SOURCE_MODE;
    std::string MAGNETIC_FIELD_DIRECTORY;
    std::string MAGNETIC_FIELD_FILE;
    std::vector<MagneticFieldDefinition> MAGNETIC_FIELDS;
    std::vector<CrossSectionProcessDefinition> CROSS_SECTION_PROCESSES;
    std::string STRIPPING_DENSITY_PROFILE;
    double STRIPPING_MIN_Z;
    double SURFACE_COLLISIONS_MIN_Z;
    uint SURFACE_COLLISIONS_DEBUG;
    int SURFACE_SECONDARY_ELECTRON_BUNDLE;
    int SURFACE_MAX_SECONDARY_ELECTRONS;
    double SURFACE_SECONDARY_ELECTRON_ENERGY_EV;
    uint STRIPPING_SKIP_SLOW_NEUTRALS;
    uint THREAD_COUNT;
    uint PERIODIC_BOUNDARIES_ENABLED;
    double PERIODIC_X_MIN;
    double PERIODIC_X_MAX;
    double PERIODIC_Y_MIN;
    double PERIODIC_Y_MAX;
    std::string OUTPUT_SUMMARY_DIRECTORY;
    std::string OUTPUT_PLOTS_DIRECTORY;
    std::string OUTPUT_DATA_DIRECTORY;
    std::string OUTPUT_VTK_DIRECTORY;
    uint OUTPUT_SUMMARY_ENABLED;
    uint OUTPUT_PLOTS_ENABLED;
    uint OUTPUT_DATA_ENABLED;
    uint OUTPUT_VTK_ENABLED;
    uint OUTPUT_VTK_EXPORT_GEOMETRY;
    uint OUTPUT_VTK_EXPORT_SIMULATION_STATE;
    uint OUTPUT_VTK_EXPORT_TRACED_PARTICLES;
    std::string OUTPUT_LOGGING_CONSOLE_LEVEL;
    std::string OUTPUT_LOGGING_FILE_LEVEL;
    uint OUTPUT_LOGGING_CAPTURE_STDOUT;
    uint OUTPUT_LOGGING_WRITE_DEBUG_ARTIFACTS;
    std::string OUTPUT_LOGGING_STRUCTURED_LOG_FILE;
    uint OUTPUT_ITERATION_ENABLED;
    uint OUTPUT_ITERATION_EVERY_N_ITERATIONS;
    uint OUTPUT_ITERATION_EXPORT_PLANE_DIAGNOSTICS;
    uint OUTPUT_ITERATION_EXPORT_SIMULATION_STATE;
    uint OUTPUT_ITERATION_EXPORT_TRACED_PARTICLES;
    std::vector<double> OUTPUT_ITERATION_PLANE_Z_POSITIONS;
    std::vector<double> DIAGNOSTIC_SAMPLE_Z_POSITIONS;
    double DIAGNOSTIC_SUMMARY_Z_POSITION;
    double DIAGNOSTIC_EMITTER_EXPORT_Z_POSITION;
    std::string DIAGNOSTIC_EMITTER_EXPORT_FORMAT;
    double DIAGNOSTIC_TRANSMISSION_PLANE_Z_POSITION;
    double DIAGNOSTIC_APERTURE_RADIUS;
    uint DIAGNOSTIC_WRITE_PER_SPECIES_DIAGNOSTICS;
    uint DIAGNOSTIC_WRITE_PER_SPECIES_GRID_POWER;
    uint DIAGNOSTIC_WRITE_PER_SPECIES_PLOTS;
    uint DIAGNOSTIC_WRITE_NEGATIVE_ION_SUMMARY;
    uint DIAGNOSTIC_WRITE_POWER_DENSITY_MAP;
    std::vector<DiagnosticGridRangeDefinition> DIAGNOSTIC_GRID_POWER_RANGES;
    DiagnosticMeniscusPlotDefinition DIAGNOSTIC_MENISCUS_PLOT;

    // Beamlet halo, after Pimazzoni et al., Fus. Eng. Des. 192 (2023) 113621, Sec. 2:
    // halo particles are emitted from the downstream chamfer of the plasma grid, normal to
    // that surface, with a small axial energy, and carry a fixed fraction of the core
    // current. Disabled unless the case asks for it, so an existing case is unaffected.
    uint BEAM_HALO_ENABLED;
    double BEAM_HALO_CURRENT_FRACTION_PERCENT;
    double BEAM_HALO_AXIAL_ENERGY_EV;
    // Seed for the halo sampling generator. Fixed by default so a run is reproducible, but
    // settable, because it used to be a literal in ParticleManager with no way to vary it:
    // every case of a scan then drew the identical halo realization, so repeat runs were
    // correlated and could not be used as independent samples.
    unsigned long long BEAM_HALO_RANDOM_SEED;

public:
    SimulationParameters();
    ~SimulationParameters() = default;

    void readParametersFromFile(const std::string& input);
    void setDefaultValues();

    uint getBIsOn() const { return B_ISON; }
    uint getIncludeStripping() const { return INCLUDE_STRIPPING; }
    uint getIncludeSurfaceCollisions() const { return INCLUDE_SURFACE_COLLISIONS; }
    double getElectrons() const { return ELECTRONS; }

    double getMIons() const { return M_IONS; }
    double getQIons() const { return Q_IONS; }
    double getJIon() const { return J_ION; }
    double getTPerp() const { return TPERP; }
    double getTPar() const { return TPAR; }
    double getE0Z() const { return E0_Z; }
    double getUPlasma() const { return U_PLASMA; }
    double getInitialPlasmaMaxZ() const { return INITIAL_PLASMA_MAX_Z; }
    uint getNParticles() const { return N_PARTICLES; }

    double getEGVoltage() const { return EG_VOLTAGE; }
    double getGGVoltage() const { return GG_VOLTAGE; }
    double getREPVoltage() const { return REP_VOLTAGE; }
    double getG1Voltage() const { return G1_VOLTAGE; }
    double getG2Voltage() const { return G2_VOLTAGE; }
    double getG3Voltage() const { return G3_VOLTAGE; }
    double getG4Voltage() const { return G4_VOLTAGE; }
    double getG5Voltage() const { return G5_VOLTAGE; }

    double getMeshSize() const { return MESH_SIZE; }
    uint getIterations() const { return ITERATIONS; }

    /*! \brief Number of beamlets each particle source was replicated into.
     *
     *  1 for a single-beamlet case. IBSimu adds J/v to its rhosum once per
     *  add_rectangular_beam_* call, so an N-beamlet lattice reports N times the plasma
     *  charge density. Every beamlet is extracted from the same plasma, so the meniscus
     *  model needs the per-aperture density: ManageSimulation divides rhosum by this.
     */
    uint getBeamletCount() const { return BEAMLET_COUNT < 1U ? 1U : BEAMLET_COUNT; }
    uint getSplitDomain() const { return SPLIT_DOMAIN; }
    double getJTolerance() const { return JTOLERANCE; }
    double getAlphaCoeff() const { return ALPHA_COEFF; }
    double getTPositive() const { return T_POSITIVE; }
    uint getNSolids() const { return N_SOLIDS; }
    uint getMGSolver() const { return MGSOLVER; }
    uint getShieldModel() const { return SHIELD_MODEL; }
    double getBiCGSTABEps() const { return BICGSTAB_EPS; }
    uint getBiCGSTABMaxIterations() const { return BICGSTAB_MAX_ITERATIONS; }
    double getBiCGSTABNewtonEps() const { return BICGSTAB_NEWTON_EPS; }
    uint getBiCGSTABNewtonMaxIterations() const { return BICGSTAB_NEWTON_MAX_ITERATIONS; }
    bool getBiCGSTABGloballyConvergentNewton() const { return BICGSTAB_GLOBALLY_CONVERGENT_NEWTON != 0U; }
    uint getMGLevels() const { return MG_LEVELS; }
    double getMGTolerance() const { return MG_TOLERANCE; }
    uint getMGMaxCycles() const { return MG_MAX_CYCLES; }
    uint getMGGamma() const { return MG_GAMMA; }
    uint getMGPreSmooth() const { return MG_PRE_SMOOTH; }
    uint getMGPostSmooth() const { return MG_POST_SMOOTH; }
    double getMGCoarseRelaxation() const { return MG_COARSE_RELAXATION; }
    uint getMGCoarseMaxIterations() const { return MG_COARSE_MAX_ITERATIONS; }
    uint getMGLocalPlasmaMaxIterations() const { return MG_LOCAL_PLASMA_MAX_ITERATIONS; }

    /*! \brief Whether the Poisson solve is run at a looser tolerance on early iterations.
     *
     *  The outer loop is a Picard iteration: solve Poisson for the current space charge,
     *  retrace, deposit a new charge density, repeat under an alpha relaxation. Every
     *  intermediate solve is therefore discarded, so converging each one to the authored
     *  tolerance buys nothing -- only the last few, which set the fixed point the
     *  diagnostics are taken from, have to be tight.
     *
     *  Off by default, so a case that does not ask for it is bit-for-bit what it was.
     */
    bool getSolverScheduleEnabled() const { return SOLVER_SCHEDULE_ENABLED != 0U; }

    /*! \brief Linear-solve tolerance for the early iterations.
     *
     *  Clamped so it can never be tighter than the authored eps: the schedule is only ever
     *  allowed to make early iterations cheaper, never more expensive.
     */
    double getSolverScheduleEarlyEps() const {
        return SOLVER_SCHEDULE_EARLY_EPS > BICGSTAB_EPS ? SOLVER_SCHEDULE_EARLY_EPS
                                                        : BICGSTAB_EPS;
    }

    /*! \brief Newton tolerance for the early iterations, clamped the same way. */
    double getSolverScheduleEarlyNewtonEps() const {
        return SOLVER_SCHEDULE_EARLY_NEWTON_EPS > BICGSTAB_NEWTON_EPS
                   ? SOLVER_SCHEDULE_EARLY_NEWTON_EPS
                   : BICGSTAB_NEWTON_EPS;
    }

    /*! \brief Early multigrid CYCLE tolerance, clamped against the authored one.
     *
     *  Separate from getSolverScheduleEarlyEps() because the two solvers measure different
     *  things and clamping the multigrid value against the BiCGSTAB residual tolerance would
     *  be meaningless. The multigrid analogue of "how hard to drive this solve" is mgeps,
     *  not eps: EpotMGSolver::set_eps() sets the coarsest-level SOR tolerance, which the
     *  run setup never touches and which must keep its 1e-10 default.
     */
    double getSolverScheduleEarlyMGTolerance() const {
        return SOLVER_SCHEDULE_EARLY_EPS > MG_TOLERANCE ? SOLVER_SCHEDULE_EARLY_EPS
                                                        : MG_TOLERANCE;
    }

    /*! \brief How many trailing iterations run at the authored tolerances.
     *
     *  Never zero: the final iteration produces every diagnostic and every field export,
     *  so it has to be solved at the tolerance the case asked for. A value at or above the
     *  iteration count makes the schedule a no-op rather than an error.
     */
    uint getSolverScheduleTightenLastIterations() const {
        return SOLVER_SCHEDULE_TIGHTEN_LAST < 1U ? 1U : SOLVER_SCHEDULE_TIGHTEN_LAST;
    }

    /*! \brief Whether the first space-charge deposit is relaxed like every other one.
     *
     *  The averaging step special-cases the first iteration and assigns the raw deposit at
     *  full weight. That deposit is the least physical one in the run: the first Poisson
     *  solve sees no space charge at all, so emission is not perveance-limited and the
     *  extracted current overshoots badly. Handing it undamped to the first nonlinear solve
     *  is what collapses the downstream current on iteration two.
     *
     *  Enabled, the first deposit goes through the same alpha relaxation as the rest, which
     *  with scharge_ave still zero weights it alpha/(1+alpha). Off by default; this changes
     *  the path to the fixed point, not the fixed point itself.
     */
    bool getDampFirstDeposit() const { return DAMP_FIRST_DEPOSIT != 0U; }

    /*! \brief Whether the nonlinear plasma model is active from the very first solve.
     *
     *  Historically it is installed at the start of the second iteration, so the first trace
     *  runs in a vacuum field and emits well above the perveance limit. Enabling it from the
     *  first iteration makes that trace perveance-limited, so the overshoot never enters the
     *  space charge in the first place.
     *
     *  Off by default. rho_h is computed from the particle database before the loop starts,
     *  so the model has everything it needs at iteration zero.
     */
    bool getPlasmaModelFromFirstIteration() const {
        return PLASMA_MODEL_FROM_FIRST_ITERATION != 0U;
    }

    /*! \brief Pin the upstream volume outside the beamlet to a fixed potential.
     *
     *  The nsimp plasma model adds a uniform positive compensating charge rho_h to every
     *  vacuum node. Inside the beamlet the traced negative space charge cancels it, but
     *  outside the beamlet nothing does, so the potential between the z-min plane and the
     *  PG floats up to a few volts (measured: ~5 V at r >= 10 mm in Single_beamlet-1).
     *  Enabling this installs IBSimu's set_forced_potential_volume over the region
     *  z < maxZ and (|x| > halfWidth or |y| > halfWidth), which is what that API is for:
     *  "stabilize plasma close non-physical boundaries". Off by default.
     */
    bool getForcedPotentialEnabled() const { return FORCED_POT_ENABLED != 0U; }
    double getForcedPotentialVolts() const { return FORCED_POT_VOLTS; }
    /*! \brief Upstream extent of the forced volume; <= 0 means "use initialPlasmaMaxZMeters". */
    double getForcedPotentialMaxZ() const {
        return FORCED_POT_MAX_Z > 0.0 ? FORCED_POT_MAX_Z : INITIAL_PLASMA_MAX_Z;
    }
    double getForcedPotentialHalfWidth() const { return FORCED_POT_HALF_WIDTH; }

    double getExtGap() const { return EXT_GAP; }
    double getEGExtJ() const { return EGEXTJ; }
    uint getDomainII() const { return domain_ii; }
    const std::string& getGeometrySourceMode() const { return GEOMETRY_SOURCE_MODE; }
    bool hasGeneratedGeometrySolids() const {
        return GEOMETRY_SOURCE_MODE == "generated-data" && !GENERATED_GEOMETRY_SOLIDS.empty();
    }
    const std::vector<GeometrySolidDefinition>& getGeneratedGeometrySolids() const {
        return GENERATED_GEOMETRY_SOLIDS;
    }
    bool hasParticleSources() const {
        return !PARTICLE_SOURCES.empty();
    }
    const std::vector<ParticleTypeDefinition>& getParticleTypes() const {
        return PARTICLE_TYPES;
    }
    const std::vector<ParticleSourceDefinition>& getParticleSources() const {
        return PARTICLE_SOURCES;
    }
    bool tryGetBoundaryCondition(int boundaryId, BoundaryConditionDefinition& definition) const {
        std::map<int, BoundaryConditionDefinition>::const_iterator it =
            EXPLICIT_BOUNDARY_CONDITIONS.find(boundaryId);
        if (it == EXPLICIT_BOUNDARY_CONDITIONS.end()) {
            return false;
        }
        definition = it->second;
        return true;
    }
    const std::string& getMagneticFieldSourceMode() const { return MAGNETIC_FIELD_SOURCE_MODE; }
    const std::string& getMagneticFieldDirectory() const { return MAGNETIC_FIELD_DIRECTORY; }
    const std::string& getMagneticFieldFile() const { return MAGNETIC_FIELD_FILE; }
    const std::vector<MagneticFieldDefinition>& getMagneticFields() const { return MAGNETIC_FIELDS; }
    const std::vector<CrossSectionProcessDefinition>& getCrossSectionProcesses() const {
        return CROSS_SECTION_PROCESSES;
    }
    const std::string& getStrippingDensityProfile() const { return STRIPPING_DENSITY_PROFILE; }
    double getStrippingMinimumZ() const;
    double getSurfaceCollisionsMinimumZ() const { return SURFACE_COLLISIONS_MIN_Z; }
    bool getSurfaceCollisionsDebug() const { return SURFACE_COLLISIONS_DEBUG != 0U; }

    /*! \brief Max macroparticles carrying one impact's secondary-electron yield.
     *
     *  A single impact can emit up to 26 secondary electrons. Representing each as its own
     *  unit-weight macroparticle is the dominant source of population growth in a run with
     *  surface collisions enabled. With this set to N the same yield is carried by at most
     *  N weighted macroparticles, which is mean-preserving -- see
     *  SurfaceInteractionCallback::generateSecondaryElectrons for the derivation.
     *
     *  0 restores the original one-macroparticle-per-electron sampler exactly.
     */
    int getSurfaceSecondaryElectronBundle() const { return SURFACE_SECONDARY_ELECTRON_BUNDLE; }

    /*! \brief Per-impact cap on secondary electrons from ONE ion or neutral impact.
     *
     *  Reaches SurfaceInteractionCallback::generateSecondaryElectrons as lsec_max: once this
     *  many have been emitted from a single impact the sampler stops, even if the yield
     *  eta_SEC would allow more. Default 26, matching the Fortran (ion_surf_coll.f:101).
     *
     *  This caps ION and NEUTRAL impacts only. Electron impacts keep their own separate
     *  cap of 3 (e_surf_coll.f:91), which is unreachable in practice because
     *  eta_SEC = ETA1*exp(CTsec*(1-cos theta)) <= 1.13*exp(1.005) = 3.09, so exposing it
     *  would be a control that cannot do anything.
     *
     *  0 means "unset, use the default" rather than "emit no secondary electrons": the GUI
     *  writes 0 for an unconfigured field, and silently switching off secondary emission
     *  is not a reasonable reading of that.
     */
    int getSurfaceMaxSecondaryElectrons() const { return SURFACE_MAX_SECONDARY_ELECTRONS; }

    /*! \brief Birth energy of a true secondary electron [eV].
     *
     *  Fubiani et al. emit true secondaries at a fixed energy rather than sampling the 0-50 eV
     *  spectrum, on the grounds that it is negligible next to the energy gained in the
     *  accelerating field (Fubiani et al. 2008, Sec. II A). Default 10.0 eV, their value.
     *
     *  As with the cap, 0 means "unset, use the default": a 0 eV secondary would be born
     *  with zero velocity and never leave the surface.
     */
    double getSurfaceSecondaryElectronEnergyEV() const { return SURFACE_SECONDARY_ELECTRON_ENERGY_EV; }

    /*! \brief Account slow neutral gas-reaction products without tracking them.
     *
     *  Slow (few-eV) neutrals are field-blind, never reach an electrode within the step
     *  budget, and so contribute to no grid power or current column -- but each still costs
     *  a full 10000-step integration. Enabling this skips their creation.
     *
     *  Off by default because it is not free: ibsimu deposits space charge from IQ without
     *  consulting the charge state, so these macroparticles currently contribute to the
     *  space-charge field of the pass that creates them. That is always the final tracking
     *  pass, whose space charge is never fed back into a Poisson solve, so no reported
     *  trajectory or field changes -- but the saved scharge and density diagnostics do.
     */
    bool getStrippingSkipSlowNeutrals() const { return STRIPPING_SKIP_SLOW_NEUTRALS != 0U; }

    /*! \brief Worker threads for trajectory tracking; 0 selects the built-in default. */
    uint getThreadCount() const { return THREAD_COUNT; }
    bool getPeriodicBoundariesEnabled() const { return PERIODIC_BOUNDARIES_ENABLED != 0U; }
    std::vector<double> getPeriodicityBounds() const;
    const std::string& getOutputSummaryDirectory() const { return OUTPUT_SUMMARY_DIRECTORY; }
    const std::string& getOutputPlotsDirectory() const { return OUTPUT_PLOTS_DIRECTORY; }
    const std::string& getOutputDataDirectory() const { return OUTPUT_DATA_DIRECTORY; }
    const std::string& getOutputVTKDirectory() const { return OUTPUT_VTK_DIRECTORY; }
    bool getOutputSummaryEnabled() const { return OUTPUT_SUMMARY_ENABLED != 0U; }
    bool getOutputPlotsEnabled() const { return OUTPUT_PLOTS_ENABLED != 0U; }
    bool getOutputDataEnabled() const { return OUTPUT_DATA_ENABLED != 0U; }
    bool getOutputVTKEnabled() const { return OUTPUT_VTK_ENABLED != 0U; }
    bool getOutputVTKExportGeometry() const { return OUTPUT_VTK_EXPORT_GEOMETRY != 0U; }
    bool getOutputVTKExportSimulationState() const { return OUTPUT_VTK_EXPORT_SIMULATION_STATE != 0U; }
    bool getOutputVTKExportTracedParticles() const { return OUTPUT_VTK_EXPORT_TRACED_PARTICLES != 0U; }
    const std::string& getOutputLoggingConsoleLevel() const { return OUTPUT_LOGGING_CONSOLE_LEVEL; }
    const std::string& getOutputLoggingFileLevel() const { return OUTPUT_LOGGING_FILE_LEVEL; }
    bool getOutputLoggingCaptureStdout() const { return OUTPUT_LOGGING_CAPTURE_STDOUT != 0U; }
    bool getOutputLoggingWriteDebugArtifacts() const { return OUTPUT_LOGGING_WRITE_DEBUG_ARTIFACTS != 0U; }
    const std::string& getOutputLoggingStructuredLogFile() const { return OUTPUT_LOGGING_STRUCTURED_LOG_FILE; }
    bool getOutputIterationEnabled() const { return OUTPUT_ITERATION_ENABLED != 0U; }
    uint getOutputIterationEveryNIterations() const { return OUTPUT_ITERATION_EVERY_N_ITERATIONS; }
    bool getOutputIterationExportPlaneDiagnostics() const {
        return OUTPUT_ITERATION_EXPORT_PLANE_DIAGNOSTICS != 0U;
    }
    bool getOutputIterationExportSimulationState() const {
        return OUTPUT_ITERATION_EXPORT_SIMULATION_STATE != 0U;
    }
    bool getOutputIterationExportTracedParticles() const {
        return OUTPUT_ITERATION_EXPORT_TRACED_PARTICLES != 0U;
    }
    bool hasOutputIterationPlaneZPositions() const {
        return !OUTPUT_ITERATION_PLANE_Z_POSITIONS.empty();
    }
    const std::vector<double>& getOutputIterationPlaneZPositions() const {
        return OUTPUT_ITERATION_PLANE_Z_POSITIONS;
    }
    bool hasDiagnosticSampleZPositions() const { return !DIAGNOSTIC_SAMPLE_Z_POSITIONS.empty(); }
    const std::vector<double>& getDiagnosticSampleZPositions() const { return DIAGNOSTIC_SAMPLE_Z_POSITIONS; }
    bool hasDiagnosticSummaryZPosition() const { return DIAGNOSTIC_SUMMARY_Z_POSITION >= 0.0; }
    double getDiagnosticSummaryZPosition() const { return DIAGNOSTIC_SUMMARY_Z_POSITION; }
    bool hasDiagnosticEmitterExportZPosition() const { return DIAGNOSTIC_EMITTER_EXPORT_Z_POSITION >= 0.0; }
    double getDiagnosticEmitterExportZPosition() const { return DIAGNOSTIC_EMITTER_EXPORT_Z_POSITION; }
    /*! \brief "text", "binary" or "both" for the exit-plane dump; "text" when unset. */
    const std::string& getDiagnosticEmitterExportFormat() const { return DIAGNOSTIC_EMITTER_EXPORT_FORMAT; }
    bool hasDiagnosticTransmissionPlaneZPosition() const { return DIAGNOSTIC_TRANSMISSION_PLANE_Z_POSITION >= 0.0; }
    double getDiagnosticTransmissionPlaneZPosition() const { return DIAGNOSTIC_TRANSMISSION_PLANE_Z_POSITION; }
    double getDiagnosticApertureRadiusMeters() const { return DIAGNOSTIC_APERTURE_RADIUS; }
    bool getDiagnosticWritePerSpeciesDiagnostics() const { return DIAGNOSTIC_WRITE_PER_SPECIES_DIAGNOSTICS != 0U; }
    bool getDiagnosticWritePerSpeciesGridPower() const { return DIAGNOSTIC_WRITE_PER_SPECIES_GRID_POWER != 0U; }
    bool getDiagnosticWritePerSpeciesPlots() const { return DIAGNOSTIC_WRITE_PER_SPECIES_PLOTS != 0U; }
    bool getDiagnosticWriteNegativeIonSummary() const { return DIAGNOSTIC_WRITE_NEGATIVE_ION_SUMMARY != 0U; }
    bool getDiagnosticWritePowerDensityMap() const { return DIAGNOSTIC_WRITE_POWER_DENSITY_MAP != 0U; }
    bool getBeamHaloEnabled() const { return BEAM_HALO_ENABLED != 0U; }
    /// Halo current as a percentage of the summed core source current.
    double getBeamHaloCurrentFractionPercent() const { return BEAM_HALO_CURRENT_FRACTION_PERCENT; }
    double getBeamHaloAxialEnergyEV() const { return BEAM_HALO_AXIAL_ENERGY_EV; }
    /// Seed for the halo sampling generator; set beamHalo.randomSeed to vary it per run.
    unsigned long long getBeamHaloRandomSeed() const { return BEAM_HALO_RANDOM_SEED; }
    bool hasDiagnosticGridPowerRanges() const { return !DIAGNOSTIC_GRID_POWER_RANGES.empty(); }
    const std::vector<DiagnosticGridRangeDefinition>& getDiagnosticGridPowerRanges() const {
        return DIAGNOSTIC_GRID_POWER_RANGES;
    }
    const DiagnosticMeniscusPlotDefinition& getDiagnosticMeniscusPlot() const {
        return DIAGNOSTIC_MENISCUS_PLOT;
    }

    double getDomainXSize() const { return DOMAIN_X_SIZE; }
    double getDomainYSize() const { return DOMAIN_Y_SIZE; }
    double getDomainZSize() const { return DOMAIN_Z_SIZE; }
    double getDomainZStart() const { return DOMAIN_Z_START; }

    double getDomainXSizeOrDefault() const;
    double getDomainYSizeOrDefault() const;
    double getDomainZSizeOrDefault() const;

    void setJIon(double j) { J_ION = j; }
    void setIterations(uint itn) { ITERATIONS = itn; }
    void setEGExtJ(double setJ) { EGEXTJ = setJ; }
    void setIncludeStripping(uint strip) { INCLUDE_STRIPPING = strip; }
    void setIncludeSurfaceCollisions(uint surf) { INCLUDE_SURFACE_COLLISIONS = surf; }

private:
    void parseJsonFile(const std::string& configFile);
    void finalizeDerivedParameters();
};

#endif /* SIMULATIONPARAMETERS_H_ */
