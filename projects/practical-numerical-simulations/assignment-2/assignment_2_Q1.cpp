// MAU34601 Assignment 2, Question 1 -- the shooting method
// Output: the LaTeX code of the two tables; shooting_function.dat, roots.dat, solutions.dat,
//         and shooting_function.png, solutions.png

#include <array>      // std::array for the state vector
#include <cmath>      // std::fabs, std::sqrt, std::lround
#include <cstdio>     // std::printf, std::fprintf, std::fopen, popen
#include <cstdlib>    // std::atoi
#include <limits>     // std::numeric_limits for machine epsilon
#include <string>     // std::string for building LaTeX text
#include <vector>     // std::vector for brackets and roots

using State = std::array<double, 2>;  // the state Y = (x, x')

const double T0 = 0.0;   // left boundary, t = 0
const double T1 = 15.0;  // right boundary, t = 15
const double XA = 1.0;   // left boundary value, x(0) = 1
const double XB = 1.0;   // right boundary value, x(15) = 1

// Right-hand side of the ODE, x'' = f(t, x)
double force(double t, double x) {  // the acceleration f(t, x)
    return -t * x * (t + 3.0) / (2.0 + t * t * x * x);  // -t x (t+3) / (2 + t^2 x^2)
}  // end of force

// The first-order system Y' = rhs(t, Y) for Y = (x, x')
State rhs(double t, const State& Y) {  // t = time, Y = (x, x')
    return { Y[1],                     // (x)'  = x'
             force(t, Y[0]) };         // (x')' = f(t, x)
}  // end of rhs

// Y + c*K, component by component (from Assignment 1 Q2)
State axpy(const State& Y, double c, const State& K) {  // returns a new vector
    State R;                                              // the result
    for (int i = 0; i < 2; ++i) R[i] = Y[i] + c * K[i];   // add c*K to each component
    return R;                                             // Y + c K
}  // end of axpy

// One classical RK4 step (from Assignment 1 Q2)
State rk4_step(double t, const State& Y, double h) {  // advance Y from t to t + h
    const State k1 = rhs(t, Y);                               // slope at the start
    const State k2 = rhs(t + 0.5 * h, axpy(Y, 0.5 * h, k1));  // slope at the midpoint, using k1
    const State k3 = rhs(t + 0.5 * h, axpy(Y, 0.5 * h, k2));  // slope at the midpoint, using k2
    const State k4 = rhs(t + h, axpy(Y, h, k3));              // slope at the end, using k3
    State R;                                                  // the new state
    for (int i = 0; i < 2; ++i)                               // for each component
        R[i] = Y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);  // weighted average
    return R;                                                 // Y_{n+1}
}  // end of rk4_step

// One shot: x(0) = 1, x'(0) = s, N RK4 steps to t = 15. Returns F(s) = x(15; s) - 1.
// If `out` is given, (t, x, x') is written every `stride` steps for plotting.
double shoot(double s, long N, FILE* out = nullptr, long stride = 1) {  // one IVP solve
    const double h = (T1 - T0) / N;                       // N equal steps land exactly on t = 15
    State Y = {XA, s};                                    // x(0) = 1, x'(0) = s
    for (long n = 0; n < N; ++n) {                        // march N steps
        if (out && n % stride == 0)                       // every stride-th step
            std::fprintf(out, "%.6f %.12f %.12f\n", T0 + n * h, Y[0], Y[1]);  // write t, x, x'
        Y = rk4_step(T0 + n * h, Y, h);                   // t_n = n h from the index: no drift in t
    }  // end of the time-stepping loop
    if (out) std::fprintf(out, "%.6f %.12f %.12f\n", T1, Y[0], Y[1]);  // the last point, t = 15
    return Y[0] - XB;                                     // the miss at the right boundary
}  // end of shoot

// Newton's method inside a bracket [a, b] where F changes sign, with the slope from the
// difference quotient [F(s + ds) - F(s)] / ds, ds = sqrt(eps)|s|. Bisection is the fallback.
double refine(double a, double b, long N) {  // returns the root
    const double SQRT_EPS = std::sqrt(std::numeric_limits<double>::epsilon());  // sqrt(eps) = 1.5e-8
    double lo = a, hi = b;                                // the bracket
    const bool loNeg = shoot(lo, N) < 0;                  // which end of the bracket is negative
    double s = 0.5 * (lo + hi);                           // start in the middle of the bracket
    for (int it = 0; it < 60; ++it) {                     // cap the iterations as a safety net
        const double F = shoot(s, N);                     // miss at the current guess
        if (F == 0.0) return s;                           // landed exactly on the root
        if ((F < 0) == loNeg) lo = s; else hi = s;        // shrink the bracket, keeping the sign change
        const double ds = SQRT_EPS * std::fmax(std::fabs(s), 1e-3);  // ds ~ sqrt(eps)|s|
        const double dF = (shoot(s + ds, N) - F) / ds;    // difference quotient: slope of F at s
        double sNew = s - F / dF;                         // Newton step
        if (!(sNew > lo && sNew < hi)) sNew = 0.5 * (lo + hi);  // outside the bracket: bisect instead
        if (std::fabs(sNew - s) < 1e-13 * (1.0 + std::fabs(s))) return sNew;  // converged
        s = sNew;                                         // next iterate
    }  // end of the Newton loop
    return s;                                             // best estimate after the cap
}  // end of refine

// A number in scientific notation for LaTeX, e.g. sci(2.041e-7, 3) -> "$2.04\times10^{-7}$"
std::string sci(double x, int sig) {  // sig = significant figures
    char buf[64];                                         // printf buffer
    std::snprintf(buf, sizeof buf, "%.*e", sig - 1, x);   // e.g. "2.04e-07"
    const std::string str(buf);                           // as a string
    const size_t e = str.find('e');                       // where the exponent starts
    return "$" + str.substr(0, e) + "\\times10^{" + std::to_string(std::atoi(str.c_str() + e + 1)) + "}$";  // mantissa x 10^exp
}  // end of sci

// Draw the shooting function and every solution with gnuplot (as in Assignment 1 Q1)
void make_plots(const std::vector<double>& roots) {  // roots for the panel titles
    const int nroots = (int)roots.size();  // number of solutions to draw
#ifdef _WIN32  // compiling on Windows?
    FILE* gp = _popen("gnuplot", "w");     // Windows: open a pipe to gnuplot
#else  // otherwise (Linux/macOS)
    FILE* gp = popen("gnuplot", "w");      // Linux/macOS: open a pipe to gnuplot
#endif  // end of the platform switch
    if (!gp) return;                       // no gnuplot: skip the plots (the .dat files are written)
    std::fprintf(gp,  // figure 1: the shooting function, full range and zoom
        "set terminal pngcairo size 1100,900 font 'Helvetica,12'\n"  // PNG output
        "set output 'shooting_function.png'\n"                       // file name
        "set multiplot layout 2,1\n"                                 // two panels
        "set grid lc rgb '#e4e3de'\n"                                // light grey grid
        "set xzeroaxis lt 1 lc rgb '#6b6a64' dt 2\n"                 // dashed line at F = 0
        "unset key\n"                                                // one curve: no legend
        "set title 'Shooting function F(s) = x(15; s) - 1'\n"        // top title
        "set xlabel 's = dx/dt(0)'; set ylabel 'F(s)'\n"             // axis labels
        "set xrange [-22:22]\n"                                      // the whole scanned interval
        "plot 'shooting_function.dat' u 1:2 w l lw 2 lc rgb '#2a78d6'\n"  // F(s)
        "set title 'Zoom on the roots'\n"                            // bottom title
        "set xrange [-3.3:3.1]; set yrange [-3:3]\n"                 // where the roots lie
        "plot 'shooting_function.dat' u 1:2 w l lw 2 lc rgb '#2a78d6', \\\n"  // F(s) again
        "     'roots.dat' u 2:(0) w p pt 7 ps 1.4 lc rgb '#1f1f1e'\n"  // the roots as dots
        "unset multiplot\n");                                        // finish figure 1
    const int cols = 3, rows = (nroots + cols - 1) / cols;           // panel grid for figure 2
    std::fprintf(gp,  // figure 2: every solution, one panel each, shared axes
        "reset\n"                                                    // clear figure-1 settings
        "set terminal pngcairo size 1500,%d font 'Helvetica,11'\n"   // PNG, height grows with rows
        "set output 'solutions.png'\n"                               // file name
        "set multiplot layout %d,%d\n"                               // the grid of panels
        "set grid lc rgb '#e4e3de'\n"                                // light grey grid
        "unset key\n"                                                // one curve per panel
        "set xrange [0:15]; set yrange [-8:8.5]\n"                   // shared axes
        "set xlabel 't'; set ylabel 'x(t)'\n"                        // axis labels
        "set arrow 1 from 0,1 to 15,1 nohead dt 2 lc rgb '#6b6a64'\n",  // dashed guide at x = 1
        330 * rows, rows, cols);                                     // values for the %d slots
    for (int r = 0; r < nroots; ++r) {                 // one panel per solution
        std::fprintf(gp, "set title \"x'(0) = %#.8g\"\n", roots[r]);  // title with x'(0) to 8 s.f.
        std::fprintf(gp, "plot 'solutions.dat' index %d u 1:2 w l lw 2 lc rgb '#2a78d6'\n", r);  // x(t)
    }  // end of the panel loop
    std::fprintf(gp, "unset multiplot\n");             // finish figure 2
#ifdef _WIN32  // compiling on Windows
    _pclose(gp);                                       // Windows: close the pipe
#else  // otherwise (Linux/macOS)
    pclose(gp);                                        // Linux/macOS: close the pipe
#endif  // end of the platform switch
}  // end of make_plots

int main() {  // program entry point
    // ---------- Step 1: scan F(s) for sign changes ----------
    // |x''| <= (t+3)/(2 sqrt 2), so |F(s) - 15 s| <= 318.2 and every root has |s| <= 21.2.
    const double SMAX = 22.0, DS = 1e-3;               // scan s in [-22, 22] in steps of 0.001
    const long NSCAN = 1500;                           // RK4 steps per shot in the scan (h = 0.01)
    const long M = std::lround(2.0 * SMAX / DS);       // number of scan intervals
    FILE* scan = std::fopen("shooting_function.dat", "w");  // F(s), for the plot
    std::vector<std::array<double, 2>> brackets;       // intervals where F changes sign
    double Fprev = 0.0;                                // F at the previous grid point
    for (long i = 0; i <= M; ++i) {                    // walk across the grid
        const double s = -SMAX + i * DS;               // grid value of s
        const double F = shoot(s, NSCAN);              // miss for this s
        std::fprintf(scan, "%.6f %.10e\n", s, F);      // save it
        if (i > 0 && (F > 0) != (Fprev > 0)) brackets.push_back({s - DS, s});  // sign change: a root
        Fprev = F;                                     // remember for the next point
    }  // end of the scan
    std::fclose(scan);                                 // done with the scan file
    const int nroots = (int)brackets.size();           // number of roots found

    // ---------- Step 2: refine every root, halving h each time ----------
    const int K = 7;                                   // step sizes h = 0.02 / 2^k, k = 0..6
    const long N0 = 750;                               // N = 750 * 2^k steps
    std::vector<std::vector<double>> sk(nroots, std::vector<double>(K));  // sk[r][k] = root r at N0*2^k
    for (int r = 0; r < nroots; ++r)                   // for each bracket...
        for (int k = 0; k < K; ++k)                    // ...and each step size...
            sk[r][k] = refine(brackets[r][0], brackets[r][1], N0 << k);  // ...find the root

    // ---------- Table 1: change in each root when h is halved ----------
    std::printf("\\begin{table}[htbp]\n  \\centering\n  \\small\n");  // open the table
    std::printf("  \\caption{Change in each root when $h$ is halved, $|s(N) - s(N/2)|$.}\n");  // caption
    std::printf("  \\label{tab:change}\n  \\begin{tabular}{r");          // label and first column
    for (int k = 1; k < K; ++k) std::printf("c");                      // one column per N
    std::printf("}\n    \\toprule\n    \\#");                           // header row starts
    for (int k = 1; k < K; ++k) std::printf(" & $N=%ld$", N0 << k);    // N for each column
    std::printf(" \\\\\n    \\midrule\n");                              // end of header
    for (int r = 0; r < nroots; ++r) {                 // one row per root
        std::printf("    %d", r + 1);                  // root number
        for (int k = 1; k < K; ++k)                    // for each halving...
            std::printf(" & %s", sci(std::fabs(sk[r][k] - sk[r][k - 1]), 3).c_str());  // ...the change
        std::printf(" \\\\\n");                        // end of row
    }  // end of the rows
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n\n");  // close the table

    // ---------- Table 2: the roots ----------
    std::printf("\\begin{table}[htbp]\n  \\centering\n");               // open the table
    std::printf("  \\caption{The %d values of $\\dot x(0)$, computed with $h = %g$.}\n", nroots, (T1 - T0) / (N0 << (K - 1)));  // caption
    std::printf("  \\label{tab:roots}\n  \\begin{tabular}{rrl}\n    \\toprule\n");  // label and columns
    std::printf("    \\# & $\\dot x(0)$ & $\\dot x(0)$ to 8 s.f. \\\\\n    \\midrule\n");  // header
    FILE* rf = std::fopen("roots.dat", "w");           // the roots, for the plot
    for (int r = 0; r < nroots; ++r) {                 // one row per root
        const double s = sk[r][K - 1];                 // value at the finest step size
        std::printf("    %d & $%.12f$ & $%#.8g$ \\\\\n", r + 1, s, s);  // number, value, 8 s.f.
        std::fprintf(rf, "%d %.12f\n", r + 1, s);      // save it
    }  // end of the rows
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n");  // close the table
    std::fclose(rf);                                   // done with the roots file

    // ---------- Step 3: the solutions, for the plot ----------
    FILE* sf = std::fopen("solutions.dat", "w");       // one block per solution
    std::vector<double> roots(nroots);                 // the final roots
    for (int r = 0; r < nroots; ++r) {                 // for each root
        roots[r] = sk[r][K - 1];                       // final value
        shoot(roots[r], 3000, sf, 2);                  // write x(t) with h = 0.005
        std::fprintf(sf, "\n\n");                      // two blank lines: next gnuplot 'index'
    }  // end of the loop over solutions
    std::fclose(sf);                                   // done with the trajectories
    make_plots(roots);                                 // draw both figures
    return 0;                                          // success
}  // end of main