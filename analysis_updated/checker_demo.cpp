// checker_demo.cpp - runs TRAPPIST-1 once with both stability checkers (Praditi)
// Shows when stab_check would stop the run, and what stab_check_exploratory
// sees after that. Planet masses can be scaled to force an instability.
//
// build: g++ -O3 -std=c++17 -Dnd=3 -I../cpp ../cpp/integrator.cpp ../cpp/kepler_ic.cpp checker_demo.cpp -o checker_demo
// run:   ./checker_demo <mass factor> <years>    e.g. ./checker_demo 10 300
// output: results/checker_demo_f<factor>.csv  (time, closest pair in Hill radii, flags)

#include <cstdio>
#include <cstdlib>
#include <vector>
#include "integrator.hpp"
#include "kepler_ic.hpp"
#include "stability.hpp"

int main(int argc, char** argv)
{
    double f     = argc > 1 ? atof(argv[1]) : 1.0;
    double years = argc > 2 ? atof(argv[2]) : 300.0;

    // starting state from Agol et al. 2021, planet masses times f
    const int n = trappist_n;
    double x[nd*n], v[nd*n], m[n], R[n];
    trappist1_state(0.0, x, v, m);
    for (int i = 1; i < n; i++) m[i] *= f;

    // radii in AU (star in solar radii, planets in Earth radii)
    const double RE[7] = {1.116, 1.097, 0.788, 0.920, 1.045, 1.129, 0.755};
    R[0] = 0.1192 * 0.00465047;
    for (int i = 1; i < n; i++) R[i] = RE[i-1] * 4.26352e-5;

    StabLimits L = stab_setup(x, v, m, R, nd, gg);
    std::vector<double> w(wsize(n));
    double dt = 1.510826 / 365.25 / 100.0;     // P_b / 100
    long nsteps = (long)(years / dt);
    long every = nsteps / 3000 > 0 ? nsteps / 3000 : 1;   // about 3000 rows per file

    char name[64];
    snprintf(name, sizeof name, "results/checker_demo_f%g.csv", f);
    FILE* out = fopen(name, "w");
    if (!out) { printf("cannot open %s (does results/ exist?)\n", name); return 1; }
    fprintf(out, "t_yr,min_sep_hill,flags\n");

    double t_stop = -1;            // when stab_check would have stopped
    StabResult first = {STABLE, -1, -1, 0u};
    unsigned all_flags = 0;        // every flag seen during the run
    long n_flagged = 0;
    double row_min = 1e300;        // closest pair since the last row
    unsigned row_flags = 0;

    for (long s = 1; s <= nsteps; s++)
    {
        fr4_step(n, x, v, m, dt, w.data());
        double t = s * dt;

        if (t_stop < 0)
        {
            StabResult r = stab_check(x, v, m, L);
            if (r.code != STABLE) { t_stop = t; first = r; }
        }

        StabExplore e = stab_check_exploratory(x, v, m, L);
        all_flags |= e.flags;
        row_flags |= e.flags;
        if (e.flags) n_flagged++;
        if (e.code == STABLE && e.min_sep_hill < row_min) row_min = e.min_sep_hill;

        if (s % every == 0 || e.code != STABLE)
        {
            fprintf(out, "%.6f,%.5f,%u\n", t, row_min, row_flags);
            row_min = 1e300;
            row_flags = 0;
        }

        if (e.code != STABLE)
        {
            printf("f = %g: stab_check stopped at %.3f yr (%s, bodies %d-%d)\n",
                   f, t_stop, stab_name(first.code), first.i, first.j);
            printf("        exploratory stopped at %.3f yr (%s, bodies %d-%d)\n",
                   t, stab_name(e.code), e.i, e.j);
            printf("        flags seen: %u, steps flagged: %.1f%%\n", all_flags, 100.0 * n_flagged / s);
            fclose(out);
            return 0;
        }
    }

    printf("f = %g: no break-up in %.0f yr, flags seen: %u\n", f, years, all_flags);
    if (t_stop >= 0)
        printf("        stab_check would have stopped at %.3f yr (%s)\n", t_stop, stab_name(first.code));
    fclose(out);
    return 0;
}
