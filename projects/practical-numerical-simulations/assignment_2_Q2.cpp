// MAU34601 Assignment 2, Question 2 -- leap-frog integration of four planets
// Output: the LaTeX code of the two tables and orbit.png

#include <array>      // std::array for vectors and per-planet arrays
#include <cmath>      // std::sqrt, std::fabs, std::hypot
#include <cstdio>     // std::printf
#include <cstdlib>    // std::atoi
#include <string>     // std::string for building LaTeX text
#include <vector>     // std::vector for the results at every step size

const int NP = 4;                                 // number of planets
using Vec2 = std::array<double, 2>;               // a vector in the plane
using Config = std::array<Vec2, NP>;              // one vector per planet

const double G = 1.0;                             // Newton's constant (G = 1)
const double T_END = 4.5;                         // the time we want the positions at
const std::array<double, NP> MASS = {0.8, 2.2, 0.9, 0.4};  // masses, from the table
const Config X_INIT = {{{-0.60, -0.20}, {-0.50, 0.10}, {0.50, 0.10}, {0.50, 0.40}}};   // initial positions
const Config V_INIT = {{{1.86, 0.70}, {-0.84, 0.65}, {-0.44, -1.50}, {1.15, -1.60}}};  // initial velocities

// Accelerations of all planets; each pair is visited once and Newton's third law gives both pulls
Config accelerations(const Config& X) {  // a_i for every planet
    Config A{};                                           // start every acceleration at zero
    for (int i = 0; i < NP; ++i)                          // every planet i...
        for (int j = i + 1; j < NP; ++j) {                // ...with every later planet j
            const double dx = X[j][0] - X[i][0];          // separation r_j - r_i, component 0
            const double dy = X[j][1] - X[i][1];          // separation r_j - r_i, component 1
            const double r2 = dx * dx + dy * dy;          // r_ij^2
            const double s = G / (r2 * std::sqrt(r2));    // G / r_ij^3
            A[i][0] += s * MASS[j] * dx;                  // i pulled towards j: G m_j (r_j - r_i) / r^3
            A[i][1] += s * MASS[j] * dy;                  // ...second component
            A[j][0] -= s * MASS[i] * dx;                  // j pulled towards i
            A[j][1] -= s * MASS[i] * dy;                  // ...second component
        }  // end of the loop over pairs
    return A;                                             // all four accelerations
}  // end of accelerations

// Total energy, kinetic + potential (the notes: does the integrator respect energy conservation?)
double energy(const Config& X, const Config& V) {  // E = sum m v^2 / 2 - sum G m_i m_j / r_ij
    double E = 0.0;                                       // running total
    for (int i = 0; i < NP; ++i) {                        // for each planet
        E += 0.5 * MASS[i] * (V[i][0] * V[i][0] + V[i][1] * V[i][1]);  // kinetic energy
        for (int j = i + 1; j < NP; ++j)                  // each pair once
            E -= G * MASS[i] * MASS[j] / std::hypot(X[j][0] - X[i][0], X[j][1] - X[i][1]);  // potential energy
    }  // end of the loop over planets
    return E;                                             // the total
}  // end of energy

// One leap-frog step Phi^A: half drift, full kick (force at the half-step positions), half drift
void leapfrog_step(Config& X, Config& V, double h) {  // advance (X, V) by h
    for (int i = 0; i < NP; ++i)                          // for each planet...
        for (int d = 0; d < 2; ++d) X[i][d] += 0.5 * h * V[i][d];  // ...half drift
    const Config A = accelerations(X);                    // forces at the half-step positions
    for (int i = 0; i < NP; ++i)                          // for each planet...
        for (int d = 0; d < 2; ++d) V[i][d] += h * A[i][d];        // ...full kick
    for (int i = 0; i < NP; ++i)                          // for each planet...
        for (int d = 0; d < 2; ++d) X[i][d] += 0.5 * h * V[i][d];  // ...half drift
}  // end of leapfrog_step

// Integrate to t = 4.5 in N steps; returns the final positions and the worst relative energy error
Config integrate(long N, double& dEmax) {  // one complete run
    const double h = T_END / N;                           // N steps land exactly on t = 4.5
    Config X = X_INIT, V = V_INIT;                        // initial data
    const double E0 = energy(X, V);                       // energy at t = 0
    dEmax = 0.0;                                          // worst energy error so far
    for (long n = 0; n < N; ++n) {                        // N steps
        leapfrog_step(X, V, h);                           // one step
        dEmax = std::fmax(dEmax, std::fabs(energy(X, V) - E0) / std::fabs(E0));  // energy error now
    }  // end of the time-stepping loop
    return X;                                             // positions at t = 4.5
}  // end of integrate

// A number in scientific notation for LaTeX, e.g. sci(2.524e-4, 3) -> "$2.52\times10^{-4}$"
std::string sci(double x, int sig) {  // sig = significant figures
    char buf[64];                                         // printf buffer
    std::snprintf(buf, sizeof buf, "%.*e", sig - 1, x);   // e.g. "2.52e-04"
    const std::string str(buf);                           // as a string
    const size_t e = str.find('e');                       // where the exponent starts
    return "$" + str.substr(0, e) + "\\times10^{" + std::to_string(std::atoi(str.c_str() + e + 1)) + "}$";  // mantissa x 10^exp
}  // end of sci

// Plot the orbits from t = 0 to t = 4.5 with gnuplot: writes orbits.dat and orbits.png
void plot_orbits(long N) {  // N = number of leap-frog steps for the plot
    const double h = T_END / N;                           // step size
    Config X = X_INIT, V = V_INIT;                        // initial data
    FILE* f = std::fopen("orbits.dat", "w");              // file for the positions
    for (long n = 0; n <= N; ++n) {                       // every step, including t = 4.5
        if (n % 8 == 0 || n == N) {                       // write every 8th step and the last one
            std::fprintf(f, "%.6f", n * h);               // the time
            for (int i = 0; i < NP; ++i) std::fprintf(f, " %.8f %.8f", X[i][0], X[i][1]);  // each position
            std::fprintf(f, "\n");                        // end of the row
        }  // end of the output
        if (n < N) leapfrog_step(X, V, h);                // advance one step
    }  // end of the time-stepping loop
    std::fclose(f);                                       // done with the data
#ifdef _WIN32  // compiling on Windows
    FILE* gp = _popen("gnuplot", "w");                    // Windows: open a pipe to gnuplot
#else  // otherwise (Linux/macOS)
    FILE* gp = popen("gnuplot", "w");                     // Linux/macOS: open a pipe to gnuplot
#endif  // end of the platform switch
    if (!gp) return;                                      // no gnuplot: skip the plot
    std::fprintf(gp,  // the gnuplot commands
        "set terminal pngcairo size 1000,900 font 'Helvetica,12'\n"  // PNG output
        "set output 'orbits.png'\n"                                  // file name
        "set title 'Orbits from t = 0 (open circles) to t = 4.5 (dots)'\n"  // title
        "set size ratio -1\n"                                        // equal scales on both axes
        "set grid lc rgb '#e4e3de'\n"                                // light grey grid
        "set xlabel 'x_0'; set ylabel 'x_1'\n"                       // axis labels
        "set key outside right top\n"                                // legend beside the plot
        "c0 = '#2a78d6'; c1 = '#eb6834'; c2 = '#1baf7a'; c3 = '#eda100'\n"  // one colour per planet
        "plot 'orbits.dat' u 2:3 w l lw 2 lc rgb c0 t 'Planet 0', \\\n"     // planet 0 path
        "     'orbits.dat' u 4:5 w l lw 2 lc rgb c1 t 'Planet 1', \\\n"     // planet 1 path
        "     'orbits.dat' u 6:7 w l lw 2 lc rgb c2 t 'Planet 2', \\\n"     // planet 2 path
        "     'orbits.dat' u 8:9 w l lw 2 lc rgb c3 t 'Planet 3', \\\n"     // planet 3 path
        "     for [i=0:3] 'orbits.dat' every ::0::0 u 2+2*i:3+2*i w p pt 6 ps 2 lc rgb '#1f1f1e' notitle, \\\n"  // start points
        "     for [i=0:3] 'orbits.dat' u 2+2*i:3+2*i every ::%ld::%ld w p pt 7 ps 1.6 lc rgb '#1f1f1e' notitle\n",  // end points
        N / 8 + (N % 8 ? 1 : 0), N / 8 + (N % 8 ? 1 : 0));  // row index of t = 4.5 in orbits.dat
    std::fflush(gp);                                      // push the commands to gnuplot
#ifdef _WIN32  // compiling on Windows?
    _pclose(gp);                                          // Windows: close the pipe
#else  // otherwise (Linux/macOS)
    pclose(gp);                                           // Linux/macOS: close the pipe
#endif  // end of the platform switch
}  // end of plot_orbits

int main() {  // program entry point
    const int K = 12;                                  // step sizes h = 0.01 / 2^k, k = 0..11
    const long N0 = 450;                               // N = 450 * 2^k steps
    std::vector<Config> Xk(K);                         // positions at t = 4.5 for every h

    // ---------- Table 3: convergence as h is halved ----------
    std::printf("\\begin{table}[htbp]\n  \\centering\n  \\small\n");  // open the table
    std::printf("  \\caption{Leap-frog at $t = 4.5$: largest change in any coordinate when $h$ is halved, "  // caption, first part
                "the ratio of successive changes, and the largest relative energy error during the run.}\n");  // caption
    std::printf("  \\label{tab:lfconv}\n  \\begin{tabular}{rcccc}\n    \\toprule\n");  // label and columns
    std::printf("    $N$ & $h$ & Change & Ratio & $\\max_t |E(t)-E(0)|/|E(0)|$ \\\\\n    \\midrule\n");  // header
    double prev = 0.0;                                 // change at the previous h
    for (int k = 0; k < K; ++k) {                      // for each step size
        const long N = N0 << k;                        // number of steps
        double dE;                                     // worst energy error of this run
        Xk[k] = integrate(N, dE);                      // run to t = 4.5
        double change = 0.0;                           // largest change from the previous h
        for (int i = 0; i < NP && k > 0; ++i)          // every planet...
            for (int d = 0; d < 2; ++d)                // ...and component
                change = std::fmax(change, std::fabs(Xk[k][i][d] - Xk[k - 1][i][d]));  // biggest difference
        char ratio[16] = "--";                         // ratio, once two changes exist
        if (k >= 2) std::snprintf(ratio, sizeof ratio, "%.2f", prev / change);  // previous / current
        std::printf("    %ld & %s & %s & %s & %s \\\\\n", N, sci(T_END / N, 4).c_str(),  // N and h,
                    k == 0 ? "--" : sci(change, 3).c_str(), ratio, sci(dE, 3).c_str());  // change, ratio, energy
        prev = change;                                 // remember for the next ratio
    }  // end of the step-size loop
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n\n");  // close the table

    // ---------- Table 4: positions at t = 4.5 ----------
    const Config& XF = Xk[K - 1];                      // finest run
    std::printf("\\begin{table}[htbp]\n  \\centering\n");               // open the table
    std::string hf = sci(T_END / (N0 << (K - 1)), 3);  // the finest h in LaTeX...
    hf = hf.substr(1, hf.size() - 2);                  // ...without its $ signs
    std::printf("  \\caption{Positions of the planets at $t = 4.5$, computed with $h = %s$, and to 4 "  // caption, first part
                "significant figures.}\n", hf.c_str());  // caption
    std::printf("  \\label{tab:positions}\n  \\begin{tabular}{crrcc}\n    \\toprule\n");  // label and columns
    std::printf("    Planet & $x_0$ & $x_1$ & $x_0$ (4 s.f.) & $x_1$ (4 s.f.) \\\\\n    \\midrule\n");  // header
    for (int i = 0; i < NP; ++i)                       // one row per planet
        std::printf("    %d & $%.8f$ & $%.8f$ & $%#.4g$ & $%#.4g$ \\\\\n", i, XF[i][0], XF[i][1], XF[i][0], XF[i][1]);  // values
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n");  // close the table
    plot_orbits(N0 << 7);                              // plot the orbits with h = 7.8e-5
    return 0;                                          // success
}  // end of main