// MAU34601 -- Laplace equation, Question 2: Neumann boundary conditions on the left and lower edges
// Question 1's code (laplace_dirichlet.cpp), modified. Solve  d^2phi/dx^2 + d^2phi/dy^2 = 0  inside the
// unit square, with
//     dphi/dx = 0 on the left edge (x = 0),  dphi/dy = 0 on the lower edge (y = 0),
//     phi = x^2 on the upper edge,  phi = y^2 on the right edge,
//     phi = 1 on the boundary of box A = [0.2, 0.6] x [0.7, 0.9],
//     phi = -1 on line B, from (0.6, 0.5) to (0.8, 0.5) and from (0.8, 0.5) down to (0.8, 0.1),
// and find dphi/dx at (3/10, 1/2) to 3 significant figures.
//
// Build:  g++ -O2 -std=c++17 -o neumann assignment_3_Q2.cpp
// Run:    ./neumann            (about five minutes; the N = 1280 solve takes most of it)

#include <algorithm>  // std::max
#include <cmath>      // std::fabs, std::sin, std::asin
#include <cstdio>     // std::printf, std::snprintf
#include <cstdlib>    // std::atoi
#include <string>     // std::string, to build LaTeX text
#include <vector>     // std::vector, for the grid and the results

const double PI = 3.14159265358979323846;  // pi
const double EPS = 1e-12;                  // SOR stopping tolerance on max |d(k)| (justified by Table 5)
const long MAX_SWEEPS = 10000000;          // safety cap on the number of sweeps

// The grid: phi at every point (i, j), with x = i h and y = j h, and a flag for points with fixed values
struct Grid {                                                  // one grid and the field on it
    int N;                                                     // intervals per side, h = 1/N
    double h;                                                  // grid spacing
    std::vector<double> phi;                                   // phi(i, j), stored at j*(N+1) + i
    std::vector<char> fixed;                                   // 1 where phi is boundary data, 0 where SOR updates it
    int idx(int i, int j) const { return j * (N + 1) + i; }    // position of point (i, j) in the arrays
};  // end of Grid

// Build the grid for N (a multiple of 10): boundary data on the upper and right edges, A and B, and phi = 0
// elsewhere. The left and lower edges are not fixed: SOR updates them with the Neumann condition.
Grid make_grid(int N) {                                        // returns the starting grid
    Grid g;                                                    // the new grid
    g.N = N;                                                   // intervals per side
    g.h = 1.0 / N;                                             // spacing
    g.phi.assign((N + 1) * (N + 1), 0.0);                      // starting guess phi = 0 everywhere
    g.fixed.assign((N + 1) * (N + 1), 0);                      // nothing fixed yet
    const int m = N / 10;                                      // grid points per 0.1, so 0.3 -> i = 3m
    for (int k = 0; k <= N; ++k) {                             // walk along the two Dirichlet edges at once
        const double s = k * g.h;                              // the coordinate along the edge
        g.phi[g.idx(k, N)] = s * s;    g.fixed[g.idx(k, N)] = 1;  // upper edge: phi = x^2
        g.phi[g.idx(N, k)] = s * s;    g.fixed[g.idx(N, k)] = 1;  // right edge: phi = y^2
    }  // end of the edges (they agree at (1,1))
    for (int j = 7 * m; j <= 9 * m; ++j)                       // box A, y from 0.7 to 0.9...
        for (int i = 2 * m; i <= 6 * m; ++i) {                 // ...and x from 0.2 to 0.6
            g.phi[g.idx(i, j)] = 1.0;                          // phi = 1 on A (its inside is not in the domain,
            g.fixed[g.idx(i, j)] = 1;                          // so fixing it too changes nothing outside)
        }  // end of box A
    for (int i = 6 * m; i <= 8 * m; ++i) {                     // line B, horizontal part: y = 0.5, x from 0.6 to 0.8
        g.phi[g.idx(i, 5 * m)] = -1.0;                         // phi = -1
        g.fixed[g.idx(i, 5 * m)] = 1;                          // fixed
    }  // end of the horizontal part of B
    for (int j = m; j <= 5 * m; ++j) {                         // line B, vertical part: x = 0.8, y from 0.1 to 0.5
        g.phi[g.idx(8 * m, j)] = -1.0;                         // phi = -1
        g.fixed[g.idx(8 * m, j)] = 1;                          // fixed
    }  // end of the vertical part of B
    return g;                                                  // ready for SOR
}  // end of make_grid

// One SOR sweep over the free points in lexicographic order (x fastest), overwriting phi in place.
// On the left edge (i = 0) the ghost value phi(-1,j) = phi(1,j) is used, and on the lower edge (j = 0)
// phi(i,-1) = phi(i,1). Returns the largest change, max |d(k)|.
double sweep(Grid& g, double omega) {                          // omega = relaxation parameter
    const int N = g.N, W = N + 1;                              // W = row length, so k +- W is up/down
    double dmax = 0.0;                                         // largest change so far
    for (int j = 0; j < N; ++j)                                // rows, bottom to top, now from the lower edge
        for (int i = 0; i < N; ++i) {                          // points in the row, now from the left edge
            const int k = j * W + i;                           // array position of (i, j)
            if (g.fixed[k]) continue;                          // boundary data: never changed
            const double left = (i == 0) ? g.phi[k + 1] : g.phi[k - 1];   // phi(i-1,j), or the ghost phi(1,j) on x = 0
            const double below = (j == 0) ? g.phi[k + W] : g.phi[k - W];  // phi(i,j-1), or the ghost phi(i,1) on y = 0
            const double avg = 0.25 * (left + g.phi[k + 1] + below + g.phi[k + W]);  // Gauss-Seidel value
            const double d = omega * (avg - g.phi[k]);         // (1 - omega) phi + omega avg, minus the old phi
            g.phi[k] += d;                                     // overwrite in place
            dmax = std::max(dmax, std::fabs(d));               // track the largest change
        }  // end of the sweep
    return dmax;                                               // max |d(k)|
}  // end of sweep

// SOR from the current phi until max |d(k)| < eps. Returns the number of sweeps taken.
long solve(Grid& g, double omega, double eps) {                // continues from whatever phi holds
    for (long it = 1; it <= MAX_SWEEPS; ++it)                  // one sweep per iteration
        if (sweep(g, omega) < eps) return it;                  // converged: report the sweeps used
    return MAX_SWEEPS;                                         // cap reached (never happens for 0 < omega < 2)
}  // end of solve

// dphi/dx at (0.3, 0.5) by the central difference [phi(i+1,j) - phi(i-1,j)] / (2h)
double dphidx(const Grid& g) {                                 // uses the current phi
    const int i = 3 * g.N / 10, j = g.N / 2;                   // the grid point (0.3, 0.5)
    return (g.phi[g.idx(i + 1, j)] - g.phi[g.idx(i - 1, j)]) / (2.0 * g.h);  // O(h^2) for smooth phi
}  // end of dphidx

// Sweeps needed on a fresh N grid with relaxation parameter omega
long sweeps(int N, double omega) {                             // one full solve from phi = 0
    Grid g = make_grid(N);                                     // fresh starting grid
    return solve(g, omega, EPS);                               // sweeps to reach the tolerance
}  // end of sweeps

// Scan omega for the fewest sweeps: steps of 0.05 on [1, 1.95], then 0.01 and 0.001 around the best
double best_omega(int N, long& itsBest) {                      // returns omega and sets its sweep count
    double wBest = 1.0;                                        // start from Gauss-Seidel
    itsBest = sweeps(N, 1.0);                                  // its sweep count
    auto attempt = [&](double w) {                             // try one omega
        if (w <= 1.0 || w >= 2.0) return;                      // keep 1 < omega < 2 (omega = 1 is counted above; SOR diverges for omega >= 2)
        const long its = sweeps(N, w);                         // sweeps for this omega
        if (its < itsBest) { itsBest = its; wBest = w; }       // keep the best so far
    };  // end of attempt
    for (int k = 1; k <= 19; ++k) attempt(1.0 + 0.05 * k);     // coarse: 1.05, 1.10, ..., 1.95
    const double w1 = wBest;                                   // best coarse value
    for (int k = -5; k <= 5; ++k) attempt(w1 + 0.01 * k);      // finer: +-0.05 in steps of 0.01
    const double w2 = wBest;                                   // best so far
    for (int k = -10; k <= 10; ++k) attempt(w2 + 0.001 * k);   // finest: +-0.01 in steps of 0.001
    return wBest;                                              // the best omega found
}  // end of best_omega

// A number in scientific notation for LaTeX, e.g. sci(2.04e-7, 3) -> "$2.04\times10^{-7}$"
std::string sci(double x, int sig) {                           // sig = significant figures
    char buf[64];                                              // printf buffer
    std::snprintf(buf, sizeof buf, "%.*e", sig - 1, x);        // e.g. "2.04e-07"
    const std::string s(buf);                                  // as a string
    const size_t e = s.find('e');                              // where the exponent starts
    return "$" + s.substr(0, e) + "\\times10^{" + std::to_string(std::atoi(s.c_str() + e + 1)) + "}$";  // mantissa x 10^exp
}  // end of sci

// A plain number for LaTeX in math mode, e.g. fmt(-0.31, "%.4f") -> "$-0.3100$"
std::string fmt(double x, const char* f) {                     // f = printf format for one double
    char buf[64];                                              // printf buffer
    std::snprintf(buf, sizeof buf, f, x);                      // format the number
    return std::string("$") + buf + "$";                       // wrap it in $...$
}  // end of fmt

// Opening lines of a booktabs table: float, caption, label, column spec and header row
void table_begin(const char* label, const std::string& caption, const char* cols, const char* header) {  // print the top
    std::printf("\\begin{table}[htbp]\n  \\centering\n  \\small\n");                 // float, centred, small font
    std::printf("  \\caption{%s}\n  \\label{%s}\n", caption.c_str(), label);         // caption and label
    std::printf("  \\begin{tabular}{%s}\n    \\toprule\n    %s \\\\\n    \\midrule\n", cols, header);  // columns and header
}  // end of table_begin

// Closing lines of a booktabs table
void table_end() {                                                                   // print the bottom
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n\n");               // close everything, blank line after
}  // end of table_end

int main() {                                                   // program entry point
    // ---------- Table 4: the relaxation parameter ----------
    const int NS[4] = {20, 40, 80, 160};                       // grids for the omega scan
    double c = 0.0;                                            // omega = 2/(1 + sin(c pi h)); set from N = 160
    table_begin("tab:omega2",                                  // Table 4
        "Neumann problem: sweeps of SOR from $\\phi = 0$ until $\\max|d^{(k)}| < 10^{-12}$. The notes' value for "  // caption...
        "the empty square $[-1,1]^2$ is $\\omega_{\\rm sq} = 2/(1+\\sin\\frac12\\pi h)$; $\\omega^*$ is the best value "  // ...caption continued
        "found by scanning, and $c$ is defined by $\\omega^* = 2/(1+\\sin c\\pi h)$.",  // ...caption continued
        "rcrcrc",                                              // columns
        "$N$ & $\\omega_{\\rm sq}$ & Sweeps & $\\omega^*$ & Sweeps & $c$");  // header
    for (int N : NS) {                                         // one row per grid
        const double h = 1.0 / N;                              // spacing
        const double wSq = 2.0 / (1.0 + std::sin(0.5 * PI * h));  // notes' optimum for the square [-1, 1]^2
        long itsBest;                                          // sweeps at the best omega
        const double wBest = best_omega(N, itsBest);           // scan for the best omega
        c = std::asin(2.0 / wBest - 1.0) / (PI * h);           // the c this omega corresponds to
        std::printf("    %d & %s & %ld & %s & %ld & %s \\\\\n", N,  // N,
                    fmt(wSq, "%.4f").c_str(), sweeps(N, wSq),  // the notes' omega and its sweeps,
                    fmt(wBest, "%.3f").c_str(), itsBest, fmt(c, "%.3f").c_str());  // the best omega, its sweeps, c
    }  // end of the scan rows (c keeps the N = 160 value)
    table_end();                                               // close Table 4

    // ---------- Solve on N = 10, 20, ..., 1280 ----------
    const int K = 8;                                           // number of grids
    const int NMAX = 10 << (K - 1);                            // finest grid, N = 1280
    std::vector<double> D(K), w(K);                            // derivative and omega on each grid
    std::vector<double> tolEps, tolD;                          // Table 5: tolerance and derivative
    std::vector<long> tolIts;                                  // Table 5: sweeps
    for (int k = 0; k < K; ++k) {                              // coarse to fine
        const int N = 10 << k;                                 // N = 10 * 2^k
        w[k] = 2.0 / (1.0 + std::sin(c * PI / N));             // the good omega from Table 4
        Grid g = make_grid(N);                                 // fresh grid, phi = 0
        if (N == NMAX) {                                       // finest grid: record Table 5 on the way
            long total = 0;                                    // sweeps so far
            for (double e = 1e-2; e > 0.5 * EPS; e *= 1e-2) {  // eps = 1e-2, 1e-4, ..., 1e-12
                total += solve(g, w[k], e);                    // continue SOR until max |d| < e
                tolEps.push_back(e);                           // this tolerance
                tolIts.push_back(total);                       // sweeps needed for it
                tolD.push_back(dphidx(g));                     // derivative at this point
            }  // end of the tolerances
        } else {                                               // other grids
            solve(g, w[k], EPS);                               // SOR to EPS
        }  // end of the finest-grid branch
        D[k] = dphidx(g);                                      // dphi/dx at (0.3, 0.5)
    }  // end of the grids

    // ---------- Table 5: the stopping tolerance ----------
    table_begin("tab:tol2",                                    // Table 5
        "Neumann problem: $\\partial\\phi/\\partial x(\\frac{3}{10},\\frac12)$ on the finest grid, $N = " + std::to_string(NMAX) +  // caption...
        "$ ($\\omega = " + fmt(w[K - 1], "%.4f").substr(1) + "), when SOR is stopped at $\\max|d^{(k)}| < \\varepsilon$.",  // ...N and omega filled in
        "ccc", "$\\varepsilon$ & Sweeps & $\\partial\\phi/\\partial x$");  // columns and header
    for (size_t r = 0; r < tolEps.size(); ++r)                 // one row per tolerance
        std::printf("    %s & %ld & %s \\\\\n", sci(tolEps[r], 1).c_str(), tolIts[r], fmt(tolD[r], "%.9f").c_str());  // eps, sweeps, D
    table_end();                                               // close Table 5

    // ---------- Table 6: halving h, with Richardson extrapolation ----------
    table_begin("tab:h2",                                      // Table 6
        "Neumann problem: $D(h) = \\partial\\phi/\\partial x(\\frac{3}{10},\\frac12)$ on grids with $h = 1/N$, each solved to "  // caption...
        "$\\max|d^{(k)}| < 10^{-12}$. $\\Delta D(h) = D(h) - D(2h)$; ratio $= \\Delta D(2h)/\\Delta D(h)$; "  // ...caption continued
        "$D_R(h) = 2D(h) - D(2h)$ is Richardson extrapolation for an $O(h)$ error, and $\\Delta D_R(h) = D_R(h) - D_R(2h)$.",  // ...caption continued
        "rcccccc", "$N$ & $\\omega$ & $D(h)$ & $\\Delta D(h)$ & Ratio & $D_R(h)$ & $\\Delta D_R(h)$");  // header
    for (int k = 0; k < K; ++k) {                              // one row per grid
        std::string dD = "", ratio = "", DR = "", dDR = "";    // entries that need coarser grids
        if (k >= 1) dD = sci(D[k] - D[k - 1], 3);              // change since the coarser grid
        if (k >= 2) ratio = fmt((D[k - 1] - D[k - 2]) / (D[k] - D[k - 1]), "%.3f");  // ratio of successive changes
        if (k >= 1) DR = fmt(2.0 * D[k] - D[k - 1], "%.6f");   // Richardson value
        if (k >= 2) dDR = sci((2.0 * D[k] - D[k - 1]) - (2.0 * D[k - 1] - D[k - 2]), 2);  // its change
        std::printf("    %d & %s & %s & %s & %s & %s & %s \\\\\n", 10 << k, fmt(w[k], "%.4f").c_str(),  // N, omega,
                    fmt(D[k], "%.7f").c_str(), dD.c_str(), ratio.c_str(), DR.c_str(), dDR.c_str());  // D and the rest
    }  // end of the rows
    table_end();                                               // close Table 6
    return 0;                                                  // success
}  // end of main