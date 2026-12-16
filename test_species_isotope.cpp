/*! \file test_species_isotope.cpp
 *  \brief Species classification must stay isotope-aware.
 *
 *  identify_particle_species() does not recognise absolute hydrogen masses. It
 *  classifies by ROLE relative to ION_MASS, so the same PARTICLE_H* values mean
 *  "negative ion", "molecular positive ion" and so on whichever isotope is being
 *  run. A deuterium campaign depends entirely on that:
 *
 *    - The gas-phase cross-section lookup divides a projectile's energy by the
 *      isotope factor ION_MASS, which is only correct if every species really is
 *      the deuterated counterpart of the table's species.
 *    - The surface model's molecular yield boost fires on the species, never on
 *      the mass, because atomic D and molecular H2 are both 2 u. If D- were ever
 *      to classify as a molecular kind it would silently pick up a x2.197
 *      electron yield, and D- is the bulk of the heavy flux onto the grids.
 *
 *  Both windows are expressed as multiples of ION_MASS, so they are easy to break
 *  by "simplifying" them to literal hydrogen masses. This test pins them down.
 *
 *  Deliberately depends on funct.cpp alone, so it builds and runs in a second
 *  without linking IBSimu:  make test_species_isotope
 */

#include "funct.h"

#include <cmath>
#include <cstdio>

namespace {

const double U_KG = 1.66053906660e-27;
const double E_C = 1.602176634e-19;
const double ELECTRON_MASS_U = 5.48579909065e-4;

struct SpeciesCase {
    const char* description;
    double mass_in_ion_masses;  // 1 for the atom, 2 for the molecule, 3 for the trimer
    double charge_e;
    particle_kind expected;
};

const SpeciesCase SPECIES[] = {
    { "negative ion       ", 1.0, -1.0, PARTICLE_HM  },
    { "neutral atom       ", 1.0,  0.0, PARTICLE_H0  },
    { "positive ion       ", 1.0,  1.0, PARTICLE_HP  },
    { "molecular pos ion  ", 2.0,  1.0, PARTICLE_H2P },
    { "molecular neutral  ", 2.0,  0.0, PARTICLE_H20 },
    { "triatomic pos ion  ", 3.0,  1.0, PARTICLE_H3P },
};

int check_family( double ion_mass_u, const char* label ) {
    int failures = 0;
    set_active_particle_family( infer_particle_family( ion_mass_u ) );
    printf( "== %s, ION_MASS = %.1f u ==\n", label, ion_mass_u );

    for( size_t ii = 0; ii < sizeof(SPECIES)/sizeof(SPECIES[0]); ++ii ) {
        const SpeciesCase& sc = SPECIES[ii];
        double mass_u = sc.mass_in_ion_masses*ion_mass_u;

        particle_kind got = identify_particle_species( mass_u*U_KG, sc.charge_e*E_C,
                                                       ion_mass_u );
        // particle_kind_mass_u() is what builds reaction products, so the two have to
        // agree: a kind whose mass does not come back is a product created too light.
        double round_trip = particle_kind_mass_u( got, ion_mass_u );

        bool ok = ( got == sc.expected ) && ( fabs(round_trip - mass_u) < 1.0e-9 );
        if( !ok ) ++failures;

        printf( "   %s m = %5.2f u -> %-5s mass_u round-trip %5.2f  %s\n",
                sc.description, mass_u, get_particle_name(got).c_str(), round_trip,
                ok ? "ok" : "*** MISMATCH ***" );
    }

    // An electron is not a hydrogen isotope: it must classify as an electron no
    // matter what the working species is. The gas-phase scaling relies on this to
    // know that its energy is not to be divided by ION_MASS.
    particle_kind electron = identify_particle_species( ELECTRON_MASS_U*U_KG, -E_C,
                                                        ion_mass_u );
    bool electron_ok = ( electron == PARTICLE_E );
    if( !electron_ok ) ++failures;
    printf( "   electron            m = %.6f u -> %-5s %s\n\n",
            ELECTRON_MASS_U, get_particle_name(electron).c_str(),
            electron_ok ? "ok" : "*** MISMATCH ***" );

    return failures;
}

} // namespace


int main() {
    int failures = 0;
    failures += check_family( 1.0, "hydrogen" );
    failures += check_family( 2.0, "deuterium" );

    if( failures ) {
        printf( "FAILED: %d species did not classify as expected\n", failures );
        return 1;
    }
    printf( "PASSED: every species classifies and round-trips in both families\n" );
    return 0;
}
