// test_stability.cpp - tests for stability.hpp (Praditi)
// Puts planets in chosen spots in a real TRAPPIST-1 setup (AU, yr, Msun, 3D)
// and checks each criterion triggers exactly when it should.
//
// build: g++ -O2 -std=c++17 test_stability.cpp -o test_stability
// run:   ./test_stability

#include "stability.hpp"
#include <cstdio>
#include <cstring>

const int ND = 3;
const double G = 4.0 * STAB_PI * STAB_PI;

// planet data (Agol et al. 2021)
const double M_STAR = 0.0898;                       // Msun
const double R_STAR = 0.1192 * 0.00465047;          // Rsun -> AU
const double A[7]  = {0.01154, 0.01580, 0.02227, 0.02925, 0.03849, 0.04683, 0.06189};
const double ME[7] = {1.374, 1.308, 0.388, 0.692, 1.039, 1.321, 0.326};
const double RE[7] = {1.116, 1.097, 0.788, 0.920, 1.045, 1.129, 0.755};   // Earth radii
const double MEARTH = 3.0034896e-6, REARTH = 4.26352e-5;                  // Msun, AU

double x[NB*ND], v[NB*ND], m[NB], R[NB];
int failures = 0;

// circular orbits in the xy plane, star at rest at the origin
void make_system()
{
    memset(x, 0, sizeof x);
    memset(v, 0, sizeof v);
    m[0] = M_STAR;  R[0] = R_STAR;
    for (int i = 1; i < NB; i++)
    {
        double phi = 0.9 * i, a = A[i-1];
        m[i] = ME[i-1] * MEARTH;
        R[i] = RE[i-1] * REARTH;
        double vc = sqrt(G * (M_STAR + m[i]) / a);
        x[ND*i] = a * cos(phi);   x[ND*i + 1] = a * sin(phi);
        v[ND*i] = -vc * sin(phi); v[ND*i + 1] = vc * cos(phi);
    }
}

// put planet j at distance d from planet i, pointing away from the star
void place_near(int i, int j, double d)
{
    double r = sqrt(x[ND*i]*x[ND*i] + x[ND*i+1]*x[ND*i+1]);
    for (int k = 0; k < 2; k++) x[ND*j + k] = x[ND*i + k] * (1 + d / r);
}

// move planet i to distance r_new with speed s:
// radial = true -> along the line to the star (s > 0 out, s < 0 in), false -> sideways
void set_planet(int i, double r_new, double s, bool radial)
{
    double r = sqrt(x[ND*i]*x[ND*i] + x[ND*i+1]*x[ND*i+1]);
    double ux = x[ND*i] / r, uy = x[ND*i+1] / r;
    x[ND*i] = r_new * ux;  x[ND*i+1] = r_new * uy;
    if (radial) { v[ND*i] = s * ux;  v[ND*i+1] = s * uy; }
    else        { v[ND*i] = -s * uy; v[ND*i+1] = s * ux; }
}

// print PASS/FAIL for stab_check
void expect(const char* name, StabResult r, int code, int i, int j, bool want_flag)
{
    bool flag = r.hill_flags != 0;
    bool ok = r.code == code && r.i == i && r.j == j && flag == want_flag;
    printf("[%s] %-44s %-17s i=%2d j=%2d hill_flag=%d\n", ok ? "PASS" : "FAIL",
           name, stab_name(r.code), r.i, r.j, (int)flag);
    if (!ok) failures++;
}

// print PASS/FAIL for stab_check_exploratory
void expect_x(const char* name, StabExplore r, int code, unsigned flags)
{
    bool ok = r.code == code && r.flags == flags;
    printf("[%s] %-44s %-17s flags=%u (enc=%#x hill=%#x infall=%#x) min_sep=%.2f (%d,%d)\n",
           ok ? "PASS" : "FAIL", name, stab_name(r.code), r.flags,
           r.encounter_flags, r.hill_flags, r.infall_flags, r.min_sep_hill, r.min_i, r.min_j);
    if (!ok) failures++;
}

int main()
{
    make_system();
    StabLimits L = stab_setup(x, v, m, R, ND, G);
    double rL_b = roche_lobe_radius(A[0], m[1], m[0]);
    double mH_bc = mutual_hill_radius(A[0], A[0], m[1], m[2], m[0]);
    double rlim_star_b = roche_limit(R[0], L.rho[0], L.rho[1]);
    double rlim_bc = roche_limit(R[1], L.rho[1], L.rho[2]);
    double rh = A[6];                                       // planet h's distance
    double v_esc = sqrt(2.0 * G * (m[0] + m[7]) / (2.1 * rh));   // escape speed at 2.1 r_h

    printf("== stab_check (stops on first problem) ==\n");
    make_system();
    expect("normal system", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    place_near(1, 2, 1.5 * rL_b);
    expect("c within 2 Roche lobes of b", stab_check(x, v, m, L), CLOSE_ENCOUNTER, 1, 2, false);

    StabLimits Lflag = L;
    Lflag.use_close_encounter = false;
    make_system();
    place_near(1, 2, 0.8 * mH_bc);
    expect("c inside b's Hill radius (flag only)", stab_check(x, v, m, Lflag), STABLE, -1, -1, true);

    make_system();
    place_near(1, 2, 0.9 * (R[1] + R[2]));
    expect("b and c touching", stab_check(x, v, m, Lflag), COLLISION, 1, 2, false);

    make_system();
    place_near(1, 2, 0.5 * (rlim_bc + R[1] + R[2]));
    expect("c inside b-c Roche limit", stab_check(x, v, m, Lflag), TIDAL_DISRUPTION, 1, 2, false);

    StabLimits Lnoinf = L;
    Lnoinf.use_infall = false;
    make_system();
    x[ND*1] *= 0.9 * rlim_star_b / A[0];  x[ND*1 + 1] *= 0.9 * rlim_star_b / A[0];
    expect("b inside star's Roche limit", stab_check(x, v, m, Lnoinf), TIDAL_DISRUPTION, 0, 1, false);

    make_system();
    x[ND*1] *= 0.9;  x[ND*1 + 1] *= 0.9;
    expect("b moved 10% inward (infall)", stab_check(x, v, m, L), INFALL, 0, 1, false);

    // escape needs all three: beyond 2 r_h, unbound (eps > 0), moving outward
    make_system();
    set_planet(7, 2.1 * rh, 1.2 * v_esc, true);
    expect("h beyond 2x, unbound, moving out: ESCAPE", stab_check(x, v, m, L), ESCAPE, 0, 7, false);

    make_system();
    set_planet(7, 2.1 * rh, 0.8 * v_esc, true);
    expect("h beyond 2x, moving out but bound", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    set_planet(7, 2.1 * rh, -1.2 * v_esc, true);
    expect("h beyond 2x, unbound but moving in", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    set_planet(7, 2.1 * rh, 1.2 * v_esc, false);
    expect("h beyond 2x, unbound but sideways (r.v=0)", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    set_planet(7, 1.5 * rh, 1.2 * v_esc, true);
    expect("h unbound + outward but inside 2x", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    for (int i = 0; i < NB; i++) { x[ND*i] += 0.01; x[ND*i + 1] -= 0.02; x[ND*i + 2] += 0.005; }
    expect("whole system shifted in 3D", stab_check(x, v, m, L), STABLE, -1, -1, false);

    make_system();
    x[ND*7 + 2] = 0.5 * A[6];
    expect("h pushed out of plane (3D)", stab_check(x, v, m, L), STABLE, -1, -1, false);


    printf("\n== stab_check_exploratory (stops only on break-up, flags the rest) ==\n");
    StabExplore e;

    make_system();
    e = stab_check_exploratory(x, v, m, L);
    expect_x("normal system", e, STABLE, 0u);
    // planets are spread out here, so just check the closest pair is well apart
    if (!(e.min_sep_hill > 5.0)) { printf("[FAIL] min_sep_hill too small\n"); failures++; }

    // between the mutual Hill radius (3.6e-4 AU) and 2 Roche lobes (4.0e-4 AU): encounter flag only
    make_system();
    place_near(1, 2, 1.05 * mH_bc);
    e = stab_check_exploratory(x, v, m, L);
    expect_x("close encounter: flagged, not stopped", e, STABLE, FLAG_CLOSE_ENCOUNTER);
    if (!(e.min_i == 1 && e.min_j == 2 && e.encounter_flags == (1u << pair_index(1, 2))))
        { printf("[FAIL] wrong pair recorded\n"); failures++; }

    make_system();
    place_near(1, 2, 0.8 * mH_bc);
    e = stab_check_exploratory(x, v, m, L);
    expect_x("inside Hill radius: both flags", e, STABLE, FLAG_CLOSE_ENCOUNTER | FLAG_HILL);
    double expect_sep = 0.8 * mH_bc / mutual_hill_radius(A[0], A[0] + 0.8 * mH_bc, m[1], m[2], m[0]);
    if (fabs(e.min_sep_hill - expect_sep) > 1e-9)
        { printf("[FAIL] min_sep_hill %.6f, expected %.6f\n", e.min_sep_hill, expect_sep); failures++; }

    make_system();
    x[ND*1] *= 0.9;  x[ND*1 + 1] *= 0.9;
    e = stab_check_exploratory(x, v, m, L);
    expect_x("infall: flagged, not stopped", e, STABLE, FLAG_INFALL);

    make_system();
    x[ND*1] *= 0.9;  x[ND*1 + 1] *= 0.9;
    place_near(3, 4, 0.8 * mutual_hill_radius(A[2], A[2], m[3], m[4], m[0]));
    e = stab_check_exploratory(x, v, m, L);
    expect_x("infall + Hill + encounter together", e, STABLE,
             FLAG_INFALL | FLAG_HILL | FLAG_CLOSE_ENCOUNTER);

    make_system();
    place_near(1, 2, 0.9 * (R[1] + R[2]));
    expect_x("collision: stops", stab_check_exploratory(x, v, m, L), COLLISION, 0u);

    make_system();
    place_near(1, 2, 0.5 * (rlim_bc + R[1] + R[2]));
    expect_x("Roche limit: stops", stab_check_exploratory(x, v, m, L), TIDAL_DISRUPTION, 0u);

    make_system();
    set_planet(7, 2.1 * rh, 1.2 * v_esc, true);
    expect_x("escape: stops", stab_check_exploratory(x, v, m, L), ESCAPE, 0u);

    make_system();
    set_planet(7, 2.1 * rh, -1.2 * v_esc, true);
    expect_x("beyond 2x but moving in: no escape", stab_check_exploratory(x, v, m, L), STABLE, 0u);

    printf("\nescape distance %.4f AU, infall distance %.5f AU (%.3f a_b)\n",
           L.r_escape, L.r_infall, L.r_infall / A[0]);
    printf(failures == 0 ? "All tests passed.\n" : "SOME TESTS FAILED.\n");
    return failures;
}
