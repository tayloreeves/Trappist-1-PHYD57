#ifndef kepler_ic_hpp
#define kepler_ic_hpp

//keplerian elements -> cartesian state vectors, c++ version
//units: au, yr, msun  -> g = 4 pi^2 (same gg as integrator.hpp), angles in radians
//frame: reference plane = x-y, reference direction = +x
//nd must be the same as for integrator.cpp (nd = 2 planar, -Dnd=3 for 3d)

#include "integrator.hpp"

//number of bodies in the trappist-1 system: star (index 0) + planets b-h (1-7)
constexpr int trappist_n=8;

//one planet: elements -> out = {x, y, z, vx, vy, vz}, relative to the star
//m_star, m_planet in msun, a in au, e in [0,1), inc/Omega/omega/M0 in rad
//M0 = mean anomaly (the time dependence is M = M0 + n*t)
//returns 0 if ok, 1 for invalid input (a<=0, e<0 or e>=1, masses<0)
int kepler_to_state(double m_star,double m_planet,double a,double e,
                    double inc,double Omega,double omega,double M0,
                    double out[6]);

//mean motion sqrt(G (m_star+m_planet) / a^3) in rad/yr
double kepler_mean_motion(double m_star,double m_planet,double a);

//trappist-1 initial conditions (agol et al. 2021, epoch bjd 2457257.93115525)
//fills x, v (length nd*trappist_n) and m (length trappist_n), barycentric frame:
//centre of mass at the origin, total momentum zero. body 0 = star, 1-7 = b-h
//orbits are coplanar and face-on (i = Omega = 0), so z is dropped for nd = 2
//t = time after the epoch in years
//returns 0 if ok, 1 on invalid input
int trappist1_state(double t,double *x,double *v,double *m);

//semi-major axis [au] of planet k (0 = b ... 6 = h) from kepler's 3rd law, for checks
double trappist1_a(int k);

#endif
