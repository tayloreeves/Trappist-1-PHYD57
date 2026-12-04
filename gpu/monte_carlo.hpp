#ifndef MONTE_CARLO_HPP
#define MONTE_CARLO_HPP
#include <cmath>
#include <cstdlib>
#include "jacobi_ic.hpp"

// Agol et al. (2021), Table 2, doi:10.3847/PSJ/abd022.
// Standard deviations: mass ratio, P (days), t0 (days), e cos w, e sin w.
inline void gaussian_sigmas(JacobiPlanet *s)
{
    const JacobiPlanet data[7] = {
        {0.198e-5, 0.000006, 0.00015, 0.00332, 0.00244},
        {0.151e-5, 0.000018, 0.00027, 0.00232, 0.00171},
        {0.025e-5, 0.000026, 0.00067, 0.00186, 0.00112},
        {0.043e-5, 0.000035, 0.00041, 0.00149, 0.00087},
        {0.052e-5, 0.000032, 0.00085, 0.00130, 0.00087},
        {0.057e-5, 0.000054, 0.00103, 0.00112, 0.00070},
        {0.062e-5, 0.000214, 0.00272, 0.00077, 0.00044}
    };
    for (int i=0; i<7; ++i) s[i]=data[i];
}

// Box-Muller: two independent uniform draws produce one standard normal.
// Seed rand() once in main; do not reset it for each system.
inline double standard_normal()
{
    const double u1 = (std::rand()+1.0)/(RAND_MAX+2.0);
    const double u2 = (std::rand()+1.0)/(RAND_MAX+2.0);
    return std::sqrt(-2.0*std::log(u1))*std::cos(6.283185307179586*u2);
}

inline void sample_gaussian(JacobiPlanet *p)
{
    JacobiPlanet mean[7], sigma[7];
    nominal_jacobi_parameters(mean);
    gaussian_sigmas(sigma);
    for (int i=0; i<7; ++i)
    {
        p[i].mass_ratio  = mean[i].mass_ratio  + sigma[i].mass_ratio *standard_normal();
        p[i].period_days = mean[i].period_days + sigma[i].period_days*standard_normal();
        p[i].transit_day = mean[i].transit_day + sigma[i].transit_day*standard_normal();
        p[i].ecosw       = mean[i].ecosw       + sigma[i].ecosw      *standard_normal();
        p[i].esinw       = mean[i].esinw       + sigma[i].esinw      *standard_normal();
    }
}
#endif
