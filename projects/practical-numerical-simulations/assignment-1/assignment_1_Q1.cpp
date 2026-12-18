// Assignment 1  - Question 1
// 2nd- and 4th-order Runge-Kutta for
//   dx/dt = (t-1)^2 (x+1),   x(0) = 0,   t in [0, 2.25]
// Analytic solution: x(t) = exp( ((t-1)^3 + 1)/3 ) - 1

// Output: solution_h0.25.png  (t, RK2, RK4, exact)
//         convergence.png     (h, N, |err RK2|, |err RK4|)
// plus a summary, including the step size for 7 s.f.

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

using Rhs = std::function<double(double, double)>;

double f(double t, double x) { return (t - 1.0) * (t - 1.0) * (x + 1.0); }

double exact(double t) { return std::exp((std::pow(t - 1.0, 3) + 1.0) / 3.0) - 1.0; }

// One step of 2nd-order RK (midpoint method)
double rk2_step(const Rhs& F, double t, double x, double h) {
    double k1 = h * F(t, x);
    double k2 = h * F(t + 0.5 * h, x + 0.5 * k1);
    return x + k2;
}

// One step of classical 4th-order RK
double rk4_step(const Rhs& F, double t, double x, double h) {
    double k1 = h * F(t, x);
    double k2 = h * F(t + 0.5 * h, x + 0.5 * k1);
    double k3 = h * F(t + 0.5 * h, x + 0.5 * k2);
    double k4 = h * F(t + h, x + k3);
    return x + (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
}

// Integrate from t0 to t1 in N equal steps, returning x(t1)
template <typename Step>
double integrate(Step step, double t0, double x0, double t1, long N) {
    double h = (t1 - t0) / N, x = x0;
    for (long i = 0; i < N; ++i) x = step(f, t0 + i * h, x, h);  // t from index: no drift
    return x;
}

// Do two numbers agree when both are rounded to `sf` significant figures?
bool same_sig_figs(double a, double b, int sf) {
    char sa[64], sb[64];
    std::snprintf(sa, sizeof sa, "%.*e", sf - 1, a);
    std::snprintf(sb, sizeof sb, "%.*e", sf - 1, b);
    return std::string(sa) == std::string(sb);
}

// Making the graphs
void make_plots() {
#ifdef _WIN32
    FILE* gp = _popen("gnuplot", "w");
#else
    FILE* gp = popen("gnuplot", "w");
#endif
    if (!gp) {
        std::printf("\ngnuplot not found -- skipping plots (data files are still written).\n");
        return;
    }
    // Figure 1: solution with h = 0.25
    std::fprintf(gp,
        "set terminal pngcairo size 1000,650 font 'Helvetica,12'\n"
        "set output 'solution_h0.25.png'\n"
        "set title 'Equation: dx/dt = (t-1)^2 (x+1),  x(0) = 0,  Step h = 0.25'\n"
        "set xlabel 't'; set ylabel 'x(t)'\n"
        "set grid lc rgb '#e4e3de'\n"
        "set key top left\n"
        "set xrange [0:2.25]\n"
        "exact(t) = exp(((t-1)**3 + 1)/3) - 1\n"
        "plot exact(x) w l lw 2 lc rgb '#1f1f1e' t 'Exact', \\\n"
        "     'solution_h0.25.dat' u 1:2 w lp pt 7 ps 1.3 lw 2 dt 2 lc rgb '#2a78d6' t 'RK2 (midpoint)', \\\n"
        "     'solution_h0.25.dat' u 1:3 w lp pt 5 ps 1.3 lw 2 dt 3 lc rgb '#eb6834' t 'RK4'\n");

    // Figure 2: error at t = 2.25 versus h on log-log axes, with reference slopes
    std::fprintf(gp,
        "reset\n"
        "set terminal pngcairo size 1000,700 font 'Helvetica,12'\n"
        "set output 'convergence.png'\n"
        "set title 'Global error at t = 2.25'\n"
        "set logscale xy\n"
        "set format x '10^{%%L}'; set format y '10^{%%L}'\n"
        "set xlabel 'step size h'; set ylabel '|x_{num}(2.25) - x(2.25)|'\n"
        "set grid lc rgb '#e4e3de'\n"
        "set key top left\n"
        "set xrange [1e-5:0.4]\n"
        "set arrow from 1e-5,5e-7 to 0.4,5e-7 nohead dt 3 lc rgb '#1f1f1e'\n"
        "set label '7 s.f. threshold (5x10^{-7})' at 1.3e-5,1.2e-6\n"
        "plot 'convergence.dat' u 1:3 w lp pt 7 ps 1.3 lw 2 lc rgb '#2a78d6' t 'RK2 error', \\\n"
        "     'convergence.dat' u 1:4 w lp pt 5 ps 1.3 lw 2 lc rgb '#eb6834' t 'RK4 error', \\\n"
        "     x < 0.4 ? 5.2*x**2 : 1/0 w l dt 2 lc rgb '#6b6a64' t 'Slope 2', \\\n"
        "     x > 1e-3 ? 0.0073*x**4 : 1/0 w l dt 4 lc rgb '#6b6a64' t 'Slope 4'\n");
    std::fflush(gp);
#ifdef _WIN32
    _pclose(gp);
#else
    pclose(gp);
#endif
    std::printf("\nPlots written: solution_h0.25.png, convergence.png\n");
}

int main() {
    const double t0 = 0.0, x0 = 0.0, T = 2.25;
    const double xT = exact(T);

    // Part 1: solution on the grid with h = 0.25
    {
        const double h = 0.25;
        const long N = std::lround((T - t0) / h);
        FILE* out = std::fopen("solution_h0.25.dat", "w");
        std::fprintf(out, "# t  RK2  RK4  exact\n");
        double x2 = x0, x4 = x0;
        std::printf("Solution with h = %.2f\n", h);
        std::printf("%6s %14s %14s %14s\n", "t", "RK2", "RK4", "exact");
        for (long i = 0; i <= N; ++i) {
            double t = t0 + i * h;
            std::fprintf(out, "%.4f %.12f %.12f %.12f\n", t, x2, x4, exact(t));
            std::printf("%6.2f %14.9f %14.9f %14.9f\n", t, x2, x4, exact(t));
            x2 = rk2_step(f, t, x2, h);
            x4 = rk4_step(f, t, x4, h);
        }
        std::fclose(out);
    }

    // Part 2: error at t = 2.25 versus h
    {
        FILE* out = std::fopen("convergence.dat", "w");
        std::fprintf(out, "# h  N  |errRK2|  |errRK4|\n");
        std::printf("\nExact x(2.25) = %.15f\n", xT);
        std::printf("%12s %8s %14s %8s %14s %8s\n", "h", "N", "|err RK2|", "ratio",
                    "|err RK4|", "ratio");
        double prev2 = 0, prev4 = 0;
        for (int k = 0; k <= 14; ++k) {
            long N = 9L << k;  // h = 0.25 / 2^k
            double h = (T - t0) / N;
            double e2 = std::fabs(integrate(rk2_step, t0, x0, T, N) - xT);
            double e4 = std::fabs(integrate(rk4_step, t0, x0, T, N) - xT);
            std::fprintf(out, "%.10e %ld %.10e %.10e\n", h, N, e2, e4);
            if (k == 0)
                std::printf("%12.6e %8ld %14.6e %8s %14.6e %8s\n", h, N, e2, "-", e4, "-");
            else
                std::printf("%12.6e %8ld %14.6e %8.3f %14.6e %8.3f\n", h, N, e2, prev2 / e2, e4,
                            prev4 / e4);
            prev2 = e2;
            prev4 = e4;
        }
        std::fclose(out);
    }

    // Part 3: largest h (h = 2.25/N) giving 7 significant figures
    {
        const double tol = 0.5e-6;
        auto first_ok_N = [&](auto step, long Nmax, bool byRounding) {
            long lastBad = 0;
            for (long N = 1; N <= Nmax; ++N) {
                double v = integrate(step, t0, x0, T, N);
                bool ok = byRounding ? same_sig_figs(v, xT, 7) : std::fabs(v - xT) < tol;
                if (!ok) lastBad = N;
            }
            return lastBad + 1;
        };
        std::printf("\nexact x(2.25) to 7 s.f. = %.6f\n", xT);
        const char* label[2] = {"(a) |err| < 5e-7", "(b) same 7 s.f. rounding"};
        for (int c = 0; c < 2; ++c) {
            long N2 = first_ok_N(rk2_step, 20000, c == 1);
            long N4 = first_ok_N(rk4_step, 2000, c == 1);
            double v2 = integrate(rk2_step, t0, x0, T, N2);
            double v4 = integrate(rk4_step, t0, x0, T, N4);
            std::printf("%s:\n", label[c]);
            std::printf("  RK2: N = %5ld, h = %.4e, x = %.10f, err = %.3e\n", N2, T / N2, v2,
                        std::fabs(v2 - xT));
            std::printf("  RK4: N = %5ld, h = %.4e, x = %.10f, err = %.3e\n", N4, T / N4, v4,
                        std::fabs(v4 - xT));
        }
    }

    // Part 4: plots, drawn by gnuplot driven from this program
    make_plots();
    return 0;
}