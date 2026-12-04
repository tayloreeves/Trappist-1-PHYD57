TRAPPIST-1 f–g directional finite-time Lyapunov diagnostic
Input: fg_grid_64.csv, fg_map_1yr.csv, fg_lyapunov_1yr.csv.
Reproduce: python lyapunov_results/plot_lyapunov.py . lyapunov_results
Requires numpy, pandas, matplotlib (3.7+), scipy.
64 × 64 grid; one year; dt=1e-5 yr; renormalization every 1000 steps; perturbation 1e-8 in dimensionless phase-space norm (L0=0.04 AU, V0=10 AU/yr); initial displacement along planet g Cartesian x. All 4096 reference and shadow trajectories complete with no terminal code, no recorded reference flags. The circle depicts the 95% independent Gaussian control region, not the joint astronomical posterior. The 5th–95th percentile contrast map clips colours only (no interpolation or alteration of data).
One-year directional FTLE estimates are not asymptotic maximal Lyapunov exponents; regular orbital shear may yield positive finite-time values. Do not label all positive pixels chaotic. Correlations describe this deterministic grid, not a posterior distribution or causal relation. Longer integrations and regular controls are needed for a chaos classification.
