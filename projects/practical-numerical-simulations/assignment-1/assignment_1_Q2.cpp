// MAU34601 Assignment 1, Q2: RK4 for a fourth-order ODE
//   10 y'''' + 50 y'' + x y^3 = 0,  y(0)=1, y'(0)=y''(0)=y'''(0)=0
// Reduce to a first-order system Y = (y, y', y'', y''') and integrate to x = 30.

#include <array>
#include <cmath>
#include <cstdio>

using State = std::array<double, 4>;

// Right-hand side: Y' = F(x, Y)
State f(double x, const State& Y) {
    return { Y[1],                              
             Y[2],                               
             Y[3],                               
             -5.0 * Y[2] - 0.1 * x * Y[0] * Y[0] * Y[0] }; 
}

// Y + c*K, component wise
State axpy(const State& Y, double c, const State& K) {
    State R;
    for (int i = 0; i < 4; ++i) R[i] = Y[i] + c * K[i];
    return R;
}

// One classical RK4 step
State rk4_step(double x, const State& Y, double h) {
    State k1 = f(x, Y);
    State k2 = f(x + 0.5 * h, axpy(Y, 0.5 * h, k1));
    State k3 = f(x + 0.5 * h, axpy(Y, 0.5 * h, k2));
    State k4 = f(x + h,       axpy(Y, h,       k3));
    State R;
    for (int i = 0; i < 4; ++i)
        R[i] = Y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    return R;
}

// Integrate from x=0 to x=X with N equal steps; return y(X)
double solve(double X, long N) {
    double h = X / N;
    State Y = {1.0, 0.0, 0.0, 0.0};
    for (long n = 0; n < N; ++n) Y = rk4_step(n * h, Y, h);  // x_n = n*h avoids drift
    return Y[0];
}

int main() {
    const double X = 30.0;
    double prev = NAN;
    std::printf("%10s %14s %22s %14s %10s\n", "N", "h", "y(30)", "|change|", "ratio");
    double prevDiff = NAN;
    for (long N = 100; N <= 30000; N *= 2) {
        double y = solve(X, N);
        double diff = std::fabs(y - prev);
        std::printf("%10ld %14.6e %22.15f %14.6e %10.3f\n",
                    N, X / N, y, diff, prevDiff / diff);
        prevDiff = diff;
        prev = y;
    }
    return 0;
}


