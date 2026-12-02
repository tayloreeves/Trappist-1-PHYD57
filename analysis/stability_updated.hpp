
#pragma once
#include <cmath>

#ifndef HD
#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif
#endif

const double STAB_PI = 3.14159265358979323846;
const int NB = 8;
const int NPAIR = 21;


// Stability classification
enum {
    STABLE = 0,
    COLLISION,
    TIDAL_DISRUPTION,
    CLOSE_ENCOUNTER,
    ESCAPE,
    INFALL
};


// Stability parameters
// Masses and radii never change during a run, so everything that depends
// only on them is worked out once in stab_setup instead of every check.
struct StabLimits {
    int dim;
    double G;
    double R[NB];
    double rho[NB];
    double r_escape;
    double r_infall;
    double encounter_factor;
    double hill_factor;
    bool use_close_encounter;
    bool use_infall;

    // precomputed in stab_setup
    double rl_star[NB];      // star's Roche limit for each planet
    double coll_star[NB];    // R_star + R_planet
    double lobe_fac[NB];     // Roche lobe radius / distance from star
    double rl_pair[NPAIR];   // larger of the two planet-planet Roche limits
    double coll_pair[NPAIR]; // R_i + R_j
    double hill_fac[NPAIR];  // mutual Hill radius / (r_i + r_j)
};


// Stability output
struct StabResult {
    int code;
    int i, j;
    unsigned int hill_flags;
};


// Hill radius
HD inline double hill_radius(double r, double m, double M)
{
    return r * cbrt(m / (3.0 * M));
}


// Mutual Hill radius
HD inline double mutual_hill_radius(
    double r1, double r2,
    double m1, double m2, double M)
{
    return cbrt((m1 + m2) / (3.0 * M))
           * 0.5 * (r1 + r2);
}


// Roche lobe radius (Eggleton 1983)
HD inline double roche_lobe_radius(
    double r, double m, double M)
{
    double q = m / M;
    double q13 = cbrt(q);
    double q23 = q13 * q13;

    return r * 0.49 * q23 /
           (0.6 * q23 + log(1.0 + q13));
}


// Fluid Roche limit
HD inline double roche_limit(
    double R_primary,
    double rho_primary,
    double rho_secondary)
{
    return 2.44 * R_primary *
           cbrt(rho_primary / rho_secondary);
}


// Unique index for each of the 21 planet pairs
HD inline int pair_index(int i, int j)
{
    return (i - 1) * (14 - i) / 2 + (j - i - 1);
}


// Initialize stability limits once per system
HD inline StabLimits stab_setup(
    const double* x,
    const double* v,
    const double* m,
    const double* R,
    int dim,
    double G)
{
    StabLimits L;

    L.dim = dim;
    L.G = G;

    L.encounter_factor = 2.0;
    L.hill_factor = 1.0;

    L.use_close_encounter = true;
    L.use_infall = true;


    // Physical radii and mean densities
    for (int i = 0; i < NB; i++)
    {
        L.R[i] = R[i];

        L.rho[i] = m[i] /
            (4.0 / 3.0 * STAB_PI *
             R[i] * R[i] * R[i]);
    }


    // Constant parts of the checks (only depend on masses and radii)
    for (int i = 1; i < NB; i++)
    {
        L.rl_star[i] = roche_limit(L.R[0], L.rho[0], L.rho[i]);
        L.coll_star[i] = L.R[0] + L.R[i];
        L.lobe_fac[i] = roche_lobe_radius(1.0, m[i], m[0]);
    }

    for (int i = 1; i < NB; i++)
    {
        for (int j = i+1; j < NB; j++)
        {
            int p = pair_index(i, j);

            double rl_ij = roche_limit(L.R[i], L.rho[i], L.rho[j]);
            double rl_ji = roche_limit(L.R[j], L.rho[j], L.rho[i]);

            L.rl_pair[p] = rl_ij > rl_ji ? rl_ij : rl_ji;
            L.coll_pair[p] = L.R[i] + L.R[j];
            L.hill_fac[p] = cbrt((m[i] + m[j]) / (3.0 * m[0])) * 0.5;
        }
    }


    // Escape threshold:
    // Twice planet h's initial distance from the star
    double r2 = 0.0;

    for (int k = 0; k < dim; k++)
    {
        double d = x[dim*7+k] - x[k];

        r2 += d*d;
    }

    L.r_escape = 2.0 * sqrt(r2);


    // Infall threshold:
    // Planet b's initial periapsis minus two Hill radii
    double r = 0.0;
    double vv = 0.0;
    double rv = 0.0;

    for (int k = 0; k < dim; k++)
    {
        double dr = x[dim*1+k] - x[k];
        double dv = v[dim*1+k] - v[k];

        r += dr*dr;
        vv += dv*dv;
        rv += dr*dv;
    }

    r = sqrt(r);

    double mu = G * (m[0] + m[1]);


    // Semimajor axis from vis-viva equation
    double a = 1.0 / (2.0/r - vv/mu);


    // Eccentricity vector magnitude squared
    double e2 = 0.0;

    for (int k = 0; k < dim; k++)
    {
        double dr = x[dim*1+k] - x[k];
        double dv = v[dim*1+k] - v[k];

        double ek =
            ((vv - mu/r)*dr - rv*dv) / mu;

        e2 += ek*ek;
    }

    L.r_infall =
        a * (1.0 - sqrt(e2))
        - 2.0 * hill_radius(a, m[1], m[0]);

    return L;
}


// Check stability during integration
// Uses the values precomputed in stab_setup, so no cbrt/log calls here.
// m is no longer needed but kept so existing calls don't change.
HD inline StabResult stab_check(
    const double* x,
    const double* m,
    const StabLimits& L)
{
    (void)m;

    StabResult res = {STABLE, -1, -1, 0u};

    const int dim = L.dim;

    double rs[NB];


    // Planet-star interactions
    for (int i = 1; i < NB; i++)
    {
        double r2 = 0.0;

        for (int k = 0; k < dim; k++)
        {
            double d = x[dim*i+k] - x[k];

            r2 += d*d;
        }

        double r = sqrt(r2);

        rs[i] = r;

        int code = STABLE;


        // Physical collision
        if (r < L.coll_star[i])
        {
            code = COLLISION;
        }

        // Tidal disruption
        else if (r < L.rl_star[i])
        {
            code = TIDAL_DISRUPTION;
        }

        // Escape
        else if (r > L.r_escape)
        {
            code = ESCAPE;
        }

        // Infall
        else if (L.use_infall && r < L.r_infall)
        {
            code = INFALL;
        }


        if (code != STABLE)
        {
            res.code = code;
            res.i = 0;
            res.j = i;

            return res;
        }
    }


    // Planet-planet interactions
    for (int i = 1; i < NB; i++)
    {
        for (int j = i+1; j < NB; j++)
        {
            int p = pair_index(i, j);

            double d2 = 0.0;

            for (int k = 0; k < dim; k++)
            {
                double d = x[dim*i+k]
                         - x[dim*j+k];

                d2 += d*d;
            }

            double d = sqrt(d2);

            int code = STABLE;


            // Physical collision
            if (d < L.coll_pair[p])
            {
                code = COLLISION;
            }

            // Tidal disruption
            else if (d < L.rl_pair[p])
            {
                code = TIDAL_DISRUPTION;
            }

            // Close encounter: Roche lobe radius grows linearly with distance from the star
            else if (L.use_close_encounter)
            {
                double li = rs[i] * L.lobe_fac[i];
                double lj = rs[j] * L.lobe_fac[j];

                if (d < L.encounter_factor *
                    (li > lj ? li : lj))
                {
                    code = CLOSE_ENCOUNTER;
                }
            }


            if (code != STABLE)
            {
                res.code = code;
                res.i = i;
                res.j = j;

                return res;
            }


            // Mutual Hill radius intrusion:
            // Flag the encounter without terminating
            if (d < L.hill_factor *
                (L.hill_fac[p] * (rs[i] + rs[j])))
            {
                res.hill_flags |=
                    1u << p;
            }
        }
    }

    return res;
}


// Convert numerical stability code into text
inline const char* stab_name(int code)
{
    switch (code)
    {
        case STABLE:           return "stable";
        case COLLISION:        return "collision";
        case TIDAL_DISRUPTION: return "tidal_disruption";
        case CLOSE_ENCOUNTER:  return "close_encounter";
        case ESCAPE:           return "escape";
        case INFALL:           return "infall";
        default:               return "unknown";
    }
}
