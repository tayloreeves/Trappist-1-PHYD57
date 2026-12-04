// stability.hpp - stability checks for one TRAPPIST-1 copy (Praditi)
//
// Same layout as the integrator: x[dim*i+k] = coordinate k of body i (same for v).
// Body 0 = star, bodies 1-7 = planets b-h. Units: AU, yr, Msun, G = 4 pi^2.
// Works in C++ and CUDA (HD = __host__ __device__ under nvcc).
//
// stab_setup              - once per copy, before the run
// stab_check              - stops at the first problem (WHEN a copy becomes unstable)
// stab_check_exploratory  - stops only on collision, Roche limit or escape;
//                           flags everything else (HOW instability develops)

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
const int NB = 8;       // star + 7 planets
const int NPAIR = 21;   // number of planet pairs


// Result codes
enum {
    STABLE = 0,
    COLLISION,
    TIDAL_DISRUPTION,   // inside the Roche limit
    CLOSE_ENCOUNTER,
    ESCAPE,
    INFALL
};

// Flags from the exploratory checker (can be combined)
enum {
    FLAG_CLOSE_ENCOUNTER = 1,
    FLAG_HILL            = 2,
    FLAG_INFALL          = 4
};


// Limits for one copy. Anything that only depends on masses and radii
// is worked out once here instead of at every check.
struct StabLimits {
    int dim;
    double G;
    double R[NB];             // physical radii
    double rho[NB];           // mean densities
    double r_escape;          // escape distance
    double r_infall;          // infall distance
    double encounter_factor;  // close encounter = this many Roche lobes (2)
    double hill_factor;       // Hill flag = this many mutual Hill radii (1)
    bool use_close_encounter;
    bool use_infall;

    double rl_star[NB];       // star's Roche limit for each planet
    double coll_star[NB];     // R_star + R_planet
    double lobe_fac[NB];      // Roche lobe radius / distance from star
    double rl_pair[NPAIR];    // Roche limit for each planet pair
    double coll_pair[NPAIR];  // R_i + R_j
    double hill_fac[NPAIR];   // mutual Hill radius / (r_i + r_j)
};

// Result of stab_check
struct StabResult {
    int code;                 // STABLE or the reason for stopping
    int i, j;                 // bodies involved (-1 if stable)
    unsigned int hill_flags;  // one bit per pair inside its mutual Hill radius
};

// Result of stab_check_exploratory
struct StabExplore {
    int code;                       // STABLE, or COLLISION / TIDAL_DISRUPTION / ESCAPE
    int i, j;                       // bodies involved in a stop (-1 if none)
    unsigned int flags;             // FLAG_* bits raised in this check
    unsigned int encounter_flags;   // one bit per pair in a close encounter
    unsigned int hill_flags;        // one bit per pair inside its mutual Hill radius
    unsigned int infall_flags;      // bit (i-1) for planet i inside the infall distance
    double min_sep_hill;            // closest pair distance / its mutual Hill radius
    int min_i, min_j;               // the closest pair
};


// Hill radius: r_H = r (m / 3M)^(1/3)
HD inline double hill_radius(double r, double m, double M)
{
    return r * cbrt(m / (3.0 * M));
}

// Mutual Hill radius: ((m1 + m2) / 3M)^(1/3) * (r1 + r2) / 2
HD inline double mutual_hill_radius(double r1, double r2, double m1, double m2, double M)
{
    return cbrt((m1 + m2) / (3.0 * M)) * 0.5 * (r1 + r2);
}

// Roche lobe radius (Eggleton 1983), q = m / M
HD inline double roche_lobe_radius(double r, double m, double M)
{
    double q13 = cbrt(m / M);
    double q23 = q13 * q13;
    return r * 0.49 * q23 / (0.6 * q23 + log(1.0 + q13));
}

// Fluid Roche limit: 2.44 R_p (rho_p / rho_s)^(1/3)
HD inline double roche_limit(double R_primary, double rho_primary, double rho_secondary)
{
    return 2.44 * R_primary * cbrt(rho_primary / rho_secondary);
}

// Number 0-20 for each planet pair (i < j), used as a bit position
HD inline int pair_index(int i, int j)
{
    return (i - 1) * (14 - i) / 2 + (j - i - 1);
}


// Escape: all three must be true (r = planet's distance from the star)
//   1. unbound:       eps = v^2/2 - G(M + m)/r > 0
//   2. moving out:    r . v > 0
//   3. far away:      r > r_escape
HD inline bool is_escaping(const double* x, const double* v, const double* m,
                           const StabLimits& L, int i, double r)
{
    if (r <= L.r_escape) return false;

    double v2 = 0.0, rv = 0.0;
    for (int k = 0; k < L.dim; k++)
    {
        double dr = x[L.dim*i+k] - x[k];   // position relative to the star
        double dv = v[L.dim*i+k] - v[k];   // velocity relative to the star
        v2 += dv*dv;
        rv += dr*dv;
    }

    double eps = 0.5*v2 - L.G * (m[0] + m[i]) / r;
    return eps > 0.0 && rv > 0.0;
}


// Set up the limits from the starting state
HD inline StabLimits stab_setup(const double* x, const double* v, const double* m,
                                const double* R, int dim, double G)
{
    StabLimits L;
    L.dim = dim;
    L.G = G;
    L.encounter_factor = 2.0;
    L.hill_factor = 1.0;
    L.use_close_encounter = true;
    L.use_infall = true;

    for (int i = 0; i < NB; i++)
    {
        L.R[i] = R[i];
        L.rho[i] = m[i] / (4.0 / 3.0 * STAB_PI * R[i] * R[i] * R[i]);
    }

    // star-planet limits
    for (int i = 1; i < NB; i++)
    {
        L.rl_star[i]   = roche_limit(L.R[0], L.rho[0], L.rho[i]);
        L.coll_star[i] = L.R[0] + L.R[i];
        L.lobe_fac[i]  = roche_lobe_radius(1.0, m[i], m[0]);
    }

    // planet-planet limits (Roche limit: use the larger of the two directions)
    for (int i = 1; i < NB; i++)
    {
        for (int j = i+1; j < NB; j++)
        {
            int p = pair_index(i, j);
            double rl_ij = roche_limit(L.R[i], L.rho[i], L.rho[j]);
            double rl_ji = roche_limit(L.R[j], L.rho[j], L.rho[i]);
            L.rl_pair[p]   = rl_ij > rl_ji ? rl_ij : rl_ji;
            L.coll_pair[p] = L.R[i] + L.R[j];
            L.hill_fac[p]  = cbrt((m[i] + m[j]) / (3.0 * m[0])) * 0.5;
        }
    }

    // escape distance: twice planet h's starting distance
    double r2 = 0.0;
    for (int k = 0; k < dim; k++)
    {
        double d = x[dim*7+k] - x[k];
        r2 += d*d;
    }
    L.r_escape = 2.0 * sqrt(r2);

    // infall distance: planet b's closest point to the star, a(1 - e), minus 2 Hill radii
    // (a from vis-viva, e from the eccentricity vector, both at the start)
    double r = 0.0, vv = 0.0, rv = 0.0;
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
    double a = 1.0 / (2.0/r - vv/mu);

    double e2 = 0.0;
    for (int k = 0; k < dim; k++)
    {
        double dr = x[dim*1+k] - x[k];
        double dv = v[dim*1+k] - v[k];
        double ek = ((vv - mu/r)*dr - rv*dv) / mu;
        e2 += ek*ek;
    }
    L.r_infall = a * (1.0 - sqrt(e2)) - 2.0 * hill_radius(a, m[1], m[0]);

    return L;
}


// Main checker: returns at the first problem found
HD inline StabResult stab_check(const double* x, const double* v, const double* m,
                                const StabLimits& L)
{
    StabResult res = {STABLE, -1, -1, 0u};
    const int dim = L.dim;
    double rs[NB];   // distance of each planet from the star

    // star-planet checks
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
        if (r < L.coll_star[i])                        code = COLLISION;
        else if (r < L.rl_star[i])                     code = TIDAL_DISRUPTION;
        else if (is_escaping(x, v, m, L, i, r))        code = ESCAPE;
        else if (L.use_infall && r < L.r_infall)       code = INFALL;

        if (code != STABLE)
        {
            res.code = code;
            res.i = 0;
            res.j = i;
            return res;
        }
    }

    // planet-planet checks
    for (int i = 1; i < NB; i++)
    {
        for (int j = i+1; j < NB; j++)
        {
            int p = pair_index(i, j);
            double d2 = 0.0;
            for (int k = 0; k < dim; k++)
            {
                double d = x[dim*i+k] - x[dim*j+k];
                d2 += d*d;
            }
            double d = sqrt(d2);

            int code = STABLE;
            if (d < L.coll_pair[p])        code = COLLISION;
            else if (d < L.rl_pair[p])     code = TIDAL_DISRUPTION;
            else if (L.use_close_encounter)
            {
                // Roche lobe grows with distance from the star
                double li = rs[i] * L.lobe_fac[i];
                double lj = rs[j] * L.lobe_fac[j];
                if (d < L.encounter_factor * (li > lj ? li : lj)) code = CLOSE_ENCOUNTER;
            }

            if (code != STABLE)
            {
                res.code = code;
                res.i = i;
                res.j = j;
                return res;
            }

            // inside the mutual Hill radius: flag only
            if (d < L.hill_factor * L.hill_fac[p] * (rs[i] + rs[j]))
                res.hill_flags |= 1u << p;
        }
    }

    return res;
}


// Exploratory checker: stops only on collision, Roche limit or escape.
// Close encounter, Hill entry and infall are flagged and the run continues.
// Also finds the closest planet pair in mutual Hill radii (all 21 pairs).
HD inline StabExplore stab_check_exploratory(const double* x, const double* v, const double* m,
                                             const StabLimits& L)
{
    StabExplore res;
    res.code = STABLE;
    res.i = -1;
    res.j = -1;
    res.flags = 0u;
    res.encounter_flags = 0u;
    res.hill_flags = 0u;
    res.infall_flags = 0u;
    res.min_sep_hill = 1e300;
    res.min_i = -1;
    res.min_j = -1;

    const int dim = L.dim;
    double rs[NB];

    // star-planet checks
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
        if (r < L.coll_star[i])                     code = COLLISION;
        else if (r < L.rl_star[i])                  code = TIDAL_DISRUPTION;
        else if (is_escaping(x, v, m, L, i, r))     code = ESCAPE;

        if (code != STABLE)
        {
            res.code = code;
            res.i = 0;
            res.j = i;
            return res;
        }

        if (r < L.r_infall)   // infall: flag only
        {
            res.flags |= FLAG_INFALL;
            res.infall_flags |= 1u << (i - 1);
        }
    }

    // planet-planet checks
    for (int i = 1; i < NB; i++)
    {
        for (int j = i+1; j < NB; j++)
        {
            int p = pair_index(i, j);
            double d2 = 0.0;
            for (int k = 0; k < dim; k++)
            {
                double d = x[dim*i+k] - x[dim*j+k];
                d2 += d*d;
            }
            double d = sqrt(d2);

            int code = STABLE;
            if (d < L.coll_pair[p])        code = COLLISION;
            else if (d < L.rl_pair[p])     code = TIDAL_DISRUPTION;

            if (code != STABLE)
            {
                res.code = code;
                res.i = i;
                res.j = j;
                return res;
            }

            // close encounter: flag only
            double li = rs[i] * L.lobe_fac[i];
            double lj = rs[j] * L.lobe_fac[j];
            if (d < L.encounter_factor * (li > lj ? li : lj))
            {
                res.flags |= FLAG_CLOSE_ENCOUNTER;
                res.encounter_flags |= 1u << p;
            }

            // inside the mutual Hill radius: flag only
            double rh = L.hill_fac[p] * (rs[i] + rs[j]);
            if (d < L.hill_factor * rh)
            {
                res.flags |= FLAG_HILL;
                res.hill_flags |= 1u << p;
            }

            // keep track of the closest pair
            double sep = d / rh;
            if (sep < res.min_sep_hill)
            {
                res.min_sep_hill = sep;
                res.min_i = i;
                res.min_j = j;
            }
        }
    }

    return res;
}


// Result code as text (for CSV output)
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
