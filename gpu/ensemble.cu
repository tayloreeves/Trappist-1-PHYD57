
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <cuda_runtime.h>
#include "../src/integrator.h"
#include "../analysis/stability.hpp"

using namespace std;

const int N = 8;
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


// Check CUDA errors
void check(cudaError_t error)
{
    if (error != cudaSuccess)
    {
        cout << cudaGetErrorString(error) << endl;
        exit(1);
    }
}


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


int main()
{
    const int steps = 100;
    const double dt = 0.00001;

    double x[K*N*D] = {};
    double v[K*N*D] = {};

    double m[N];
    double R[N];


    // Temporary masses and physical radii
    m[0] = 0.09;
    R[0] = 0.0005;

    for (int j = 1; j < N; j++)
    {
        m[j] = 0.000003;
        R[j] = 0.00004;
    }


    // Temporary initial conditions
    for (int s = 0; s < K; s++)
    {
        for (int j = 1; j < N; j++)
        {
            double r = 0.04 + 0.01*j + 0.00001*s;

            x[s*N*D + j*D] = r;

            v[s*N*D + j*D + 1] =
                sqrt(gg*(m[0] + m[j])/r);
        }
    }


    // Deliberately create a collision in system 31
    x[31*N*D + 2*D] =
        x[31*N*D + 1*D] + 0.00001;


    // CPU reference arrays
    double xCPU[K*N*D];
    double vCPU[K*N*D];

    RunResult resultsCPU[K];
    RunResult resultsGPU[K];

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
        if (resultsGPU[s].event.code != STABLE)
        {
            passed = false;
        }
    }

    if (resultsGPU[31].event.code != COLLISION ||
        resultsGPU[31].stop_step != 0)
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

    return 0;
}
