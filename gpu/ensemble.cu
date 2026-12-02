
#include <iostream>
#include <cmath>
#include <cstdlib>
#ifndef ENSEMBLE_CPU_ONLY
#include <cuda_runtime.h>
#endif
#include "../cpp/integrator.hpp"
#include "../cpp/kepler_ic.hpp"
#include "../analysis/stability_updated.hpp"

using namespace std;

const int N = trappist_n;
const int D = 3;
const int K = 32;

#if nd != 3
#error Integrator must be compiled in 3D
#endif


// Simulation output
struct RunResult
{
    StabResult event;
    int stop_step;
};


#ifndef ENSEMBLE_CPU_ONLY
// Check CUDA errors
void check(cudaError_t error)
{
    if (error != cudaSuccess)
    {
        cout << cudaGetErrorString(error) << endl;
        exit(1);
    }
}


#endif

// Simulate one independent system
HD RunResult run_system(
    double* x, double* v,
    const double* m, const double* R,
    int steps, double dt)
{
    double w[N*D];

    StabLimits L = stab_setup(x, v, m, R, D, gg);

    RunResult result;

    unsigned int hill_history = 0u;

    for (int t = 0; t <= steps; t++)
    {
        // Check stability
        StabResult res = stab_check(x, m, L);

        // Accumulate Hill encounter flags
        hill_history |= res.hill_flags;

        res.hill_flags = hill_history;

        result.event = res;

        // Terminate unstable system
        if (res.code != STABLE)
        {
            result.stop_step = t;
            return result;
        }

        // Advance one timestep
        if (t < steps)
        {
            fr4_step(N, x, v, m, dt, w);
        }
    }

    // Completed without termination
    result.stop_step = -1;

    return result;
}


#ifndef ENSEMBLE_CPU_ONLY
// GPU simulation
__global__ void simulate(
    double* x, double* v,
    const double* m, const double* R,
    RunResult* results,
    int count, int steps, double dt)
{
    int s = blockIdx.x * blockDim.x + threadIdx.x;

    if (s >= count) return;

    results[s] = run_system(
        &x[s*N*D],
        &v[s*N*D],
        m, R, steps, dt);
}


#endif

int main()
{
    const int steps = 100;
    const double dt = 0.00001;

    double x[K*N*D] = {};
    double v[K*N*D] = {};

    double m[N];
    double R[N];


    // Physical radii in AU, from analysis/test_stability.cpp.
    const double RE[7] = {1.116, 1.097, 0.788, 0.920, 1.045, 1.129, 0.755};
    R[0] = 0.1192 * 0.00465047;
    for (int j = 1; j < N; j++)
        R[j] = RE[j-1] * 4.26352e-5;

    // Nominal epoch state from Kemal's initializer (CPU).
    // Repeat identical initial conditions for the integration smoke test.
    // This is not yet a perturbation ensemble or an exact Jacobi fit.
    if (trappist1_state(0.0, x, v, m) != 0)
    {
        cerr << "TRAPPIST-1 initialization failed" << endl;
        return 1;
    }
    for (int s = 1; s < K; s++)
    {
        for (int i = 0; i < N*D; i++)
        {
            x[s*N*D+i] = x[i];
            v[s*N*D+i] = v[i];
        }
    }

    // Deliberately overlap planets b and c in the last system.
    // It must terminate before any force evaluation.
    for (int k = 0; k < D; k++)
        x[(K-1)*N*D + 2*D+k] = x[(K-1)*N*D + D+k];


    // CPU reference arrays
    double xCPU[K*N*D];
    double vCPU[K*N*D];

    RunResult resultsCPU[K];
#ifndef ENSEMBLE_CPU_ONLY
    RunResult resultsGPU[K];
#endif

    for (int i = 0; i < K*N*D; i++)
    {
        xCPU[i] = x[i];
        vCPU[i] = v[i];
    }


    // CPU reference simulation
    for (int s = 0; s < K; s++)
    {
        resultsCPU[s] = run_system(
            &xCPU[s*N*D],
            &vCPU[s*N*D],
            m, R, steps, dt);
    }


#ifdef ENSEMBLE_CPU_ONLY
    bool passed = true;
    for (int s = 0; s < K; s++)
    {
        RunResult b = resultsCPU[s];
        cout << "System " << s << " | " << stab_name(b.event.code)
             << " | Step: " << b.stop_step << " | Bodies: "
             << b.event.i << ", " << b.event.j
             << " | Hill flags: " << b.event.hill_flags << endl;
        if (s < K-1)
        {
            if (b.event.code != STABLE || b.stop_step != -1) passed = false;
        }
        else if (b.event.code != COLLISION || b.stop_step != 0 ||
                 b.event.i != 1 || b.event.j != 2) passed = false;
    }
    for (int i = 0; i < K*N*D; i++)
    {
        if (!(fabs(xCPU[i]) <= 1e300 && fabs(vCPU[i]) <= 1e300))
            passed = false;
    }
    cout << "CPU-only smoke test passed: " << passed << endl;
    return passed ? 0 : 1;
#else
    // GPU pointers
    double *dx, *dv, *dm, *dR;

    RunResult* dResults;


    // Allocate GPU memory
    check(cudaMalloc(&dx, sizeof(x)));
    check(cudaMalloc(&dv, sizeof(v)));
    check(cudaMalloc(&dm, sizeof(m)));
    check(cudaMalloc(&dR, sizeof(R)));

    check(cudaMalloc(&dResults, sizeof(resultsGPU)));


    // Transfer initial conditions to GPU
    check(cudaMemcpy(dx, x, sizeof(x), cudaMemcpyHostToDevice));
    check(cudaMemcpy(dv, v, sizeof(v), cudaMemcpyHostToDevice));
    check(cudaMemcpy(dm, m, sizeof(m), cudaMemcpyHostToDevice));
    check(cudaMemcpy(dR, R, sizeof(R), cudaMemcpyHostToDevice));


    // Configure GPU threads
    int threads = 32;
    int blocks = (K + threads - 1)/threads;


    // Launch GPU simulation
    simulate<<<blocks, threads>>>(
        dx, dv, dm, dR,
        dResults, K, steps, dt);

    check(cudaGetLastError());
    check(cudaDeviceSynchronize());


    // Transfer results back to CPU
    check(cudaMemcpy(x, dx, sizeof(x), cudaMemcpyDeviceToHost));
    check(cudaMemcpy(v, dv, sizeof(v), cudaMemcpyDeviceToHost));

    check(cudaMemcpy(
        resultsGPU, dResults,
        sizeof(resultsGPU),
        cudaMemcpyDeviceToHost));


    // Compare numerical results
    double maxX = 0.0;
    double maxV = 0.0;

    bool passed = true;

    for (int i = 0; i < K*N*D; i++)
    {
        double errX = fabs(x[i] - xCPU[i]);
        double errV = fabs(v[i] - vCPU[i]);

        if (errX > maxX) maxX = errX;
        if (errV > maxV) maxV = errV;

        if (!(errX <= 1e-10 && errV <= 1e-10))
        {
            passed = false;
        }
    }


    // Compare stability results
    for (int s = 0; s < K; s++)
    {
        RunResult a = resultsCPU[s];
        RunResult b = resultsGPU[s];

        if (a.event.code != b.event.code ||
            a.event.i != b.event.i ||
            a.event.j != b.event.j ||
            a.event.hill_flags != b.event.hill_flags ||
            a.stop_step != b.stop_step)
        {
            passed = false;
        }

        cout << "System " << s
             << " | " << stab_name(b.event.code)
             << " | Step: " << b.stop_step
             << " | Bodies: " << b.event.i
             << ", " << b.event.j
             << " | Hill flags: " << b.event.hill_flags
             << endl;
    }


    // Verify expected outcomes
    for (int s = 0; s < K-1; s++)
    {
        if (resultsGPU[s].event.code != STABLE || resultsGPU[s].stop_step != -1)
        {
            passed = false;
        }
    }

    if (resultsGPU[K-1].event.code != COLLISION ||
        resultsGPU[K-1].stop_step != 0 ||
        resultsGPU[K-1].event.i != 1 || resultsGPU[K-1].event.j != 2)
    {
        passed = false;
    }


    cout << endl;

    cout << "Maximum position difference: " << maxX << endl;
    cout << "Maximum velocity difference: " << maxV << endl;
    cout << "Passed: " << passed << endl;


    // Release GPU memory
    check(cudaFree(dx));
    check(cudaFree(dv));
    check(cudaFree(dm));
    check(cudaFree(dR));
    check(cudaFree(dResults));

    return passed ? 0 : 1;
#endif
}
