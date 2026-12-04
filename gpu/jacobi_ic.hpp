#ifndef JACOBI_IC_HPP
#define JACOBI_IC_HPP

#include <cmath>
#include "../cpp/kepler_ic.hpp"

// CPU initialization. Units: AU, years, solar masses.
// q[i], u[i] are relative to the COM of bodies 0,...,i-1.
// Body 0 is the star; its Jacobi slot is unused.
inline int jacobi_to_barycentric(const double *q, const double *u,
                                  const double *m, double *x, double *v)
{
    double M = m[0];
    double cx[nd] = {}, cv[nd] = {};
    if (!(M > 0 && M < 1e100)) return 1;
    for (int k = 0; k < nd; ++k) x[k] = v[k] = 0.0;

    // Temporarily place the star at the origin.
    for (int i = 1; i < trappist_n; ++i)
    {
        if (!(m[i] > 0 && m[i] < 1e100)) return 1;
        const double f = m[i] / (M + m[i]);
        for (int k = 0; k < nd; ++k)
        {
            const int j = nd*i + k;
            if (!(std::fabs(q[j]) < 1e100 && std::fabs(u[j]) < 1e100)) return 1;
            x[j] = cx[k] + q[j];
            v[j] = cv[k] + u[j];
            cx[k] += f*q[j];
            cv[k] += f*u[j];
        }
        M += m[i];
    }

    // cx and cv now describe the COM of the entire system.
    for (int i = 0; i < trappist_n; ++i)
        for (int k = 0; k < nd; ++k)
        {
            x[nd*i+k] -= cx[k];
            v[nd*i+k] -= cv[k];
        }
    return 0;
}

// Five inputs per planet, in the order of Agol et al. (2021), Table 2.
// mass_ratio is dimensionless, NOT in units of 1e-5.
struct JacobiPlanet
{
    double mass_ratio, period_days, transit_day, ecosw, esinw;
};

// Nominal Table 2 summaries; not necessarily a coherent posterior draw.
// Agol et al. 2021, PSJ 2:1, doi:10.3847/PSJ/abd022, Table 2.
inline void nominal_jacobi_parameters(JacobiPlanet *p)
{
    const JacobiPlanet data[7] = {
        {4.596e-5,  1.510826, 7257.55044, -0.00215,  0.00217},
        {4.374e-5,  2.421937, 7258.58728,  0.00055,  0.00001},
        {1.297e-5,  4.049219, 7257.06768, -0.00496,  0.00267},
        {2.313e-5,  6.101013, 7257.82771,  0.00433, -0.00461},
        {3.475e-5,  9.207540, 7257.07426, -0.00840, -0.00051},
        {4.418e-5, 12.352446, 7257.71462,  0.00380,  0.00128},
        {1.088e-5, 18.772866, 7249.60676, -0.00365, -0.00002}
    };
    for (int i = 0; i < 7; ++i) p[i] = data[i];
}

// Common epoch BJD_TDB - 2450000. Fixed coplanar xy reference plane.
// Keeps Kemal's transit convention (true longitude pi/2 at t0).
// Exact comparison with authors' initializer is still required.
inline int jacobi_initial_state(const JacobiPlanet *p, double star_mass,
                                double epoch, double *x, double *v, double *m)
{
    const double pi = 3.14159265358979323846;
    const double days_per_year = 365.25;
    double q[trappist_n*nd] = {}, u[trappist_n*nd] = {};
    if (!(star_mass > 0 && star_mass < 1e100 && std::fabs(epoch) < 1e100)) return 1;
    m[0] = star_mass;
    double interior = star_mass;
    for (int i = 1; i < trappist_n; ++i)
    {
        const JacobiPlanet &b = p[i-1];
        const double e = ::hypot(b.ecosw, b.esinw);
        if (!(b.mass_ratio > 0 && b.mass_ratio < 1e100 &&
              b.period_days > 0 && b.period_days < 1e100 &&
              std::fabs(b.transit_day) < 1e100 && e >= 0 && e < 1)) return 1;
        m[i] = star_mass*b.mass_ratio;
        const double P = b.period_days/days_per_year;
        const double a = ::cbrt(gg*(interior+m[i])*P*P/(4*pi*pi));
        const double omega = std::atan2(b.esinw, b.ecosw);
        const double nu = pi/2 - omega;
        const double E = 2*std::atan2(std::sqrt(1-e)*std::sin(nu/2),
                                     std::sqrt(1+e)*std::cos(nu/2));
        const double M0 = E-e*std::sin(E) + 2*pi*(epoch-b.transit_day)/b.period_days;
        double out[6];
        if (kepler_to_state(interior, m[i], a, e, 0, 0, omega, M0, out)) return 1;
        for (int k = 0; k < nd; ++k)
        {
            q[nd*i+k] = out[k];
            u[nd*i+k] = out[3+k];
        }
        interior += m[i];
    }
    return jacobi_to_barycentric(q, u, m, x, v);
}

inline int nominal_jacobi_state(double *x, double *v, double *m)
{
    JacobiPlanet p[7];
    nominal_jacobi_parameters(p);
    return jacobi_initial_state(p, 0.0898, 7257.93115525, x, v, m);
}

#endif
