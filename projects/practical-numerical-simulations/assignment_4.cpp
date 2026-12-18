// MAU34601 -- Monte Carlo: the q-state Potts model in two dimensions
// Spins sigma(x,y) in {1, ..., q} on an L x L grid (L = 32) with periodic boundary conditions, action
//     S(sigma) = 1/2 sum_{x,y} sum_{(x',y') in n(x,y)} (1 - delta(sigma(x,y), sigma(x',y'))),
// i.e. the number of frustrated bonds (nearest neighbours holding different spins), and fractional magnetisation
//     M(sigma) = (q f(sigma) - 1) / (q - 1),   f(sigma) = (number of sites holding the commonest spin) / L^2.
// Estimate <M> and <M^2>, with uncertainties, for 50 values of beta in [0.5, 1.5] and q = 3, 5.
//
// Build:  g++ -O2 -std=c++17 -o potts assignment_4.cpp
// Run:    ./potts                 (about 10 minutes)
// Output: Tables 1 and 2 as LaTeX in the terminal, to copy into the write-up; the gnuplot script potts_plots.gp, which the
//         program then runs to draw potts_magnetisation.png and potts_thermalisation.png.
//         To redraw the figures without rerunning the simulation:  gnuplot potts_plots.gp

#include <algorithm>  // std::max_element, std::max
#include <cmath>      // std::exp, std::log, std::sqrt, std::floor, std::log10, std::pow, std::lround
#include <cstdint>    // std::uint64_t, for the seeds
#include <cstdio>     // std::printf, std::fprintf, std::fopen, for the tables and the gnuplot script
#include <cstdlib>    // std::system, to run gnuplot
#include <random>     // std::mt19937_64 (or std::ranlux48), std::uniform_real_distribution
#include <string>     // std::string, to build LaTeX text
#include <vector>     // std::vector, for the field and the time series

const int L = 32;                      // grid is L x L
const int NBETA = 50;                  // number of beta values
const double BETA_MIN = 0.5;           // smallest beta
const double BETA_MAX = 1.5;           // largest beta
const long N_THERM = 50000;            // thermalisation sweeps, discarded (>= 25 x the largest tau_int; in Table 1 caption)
const long N_START = 20000;            // first length of the measurement run, doubled...
const double MIN_TAUS = 500.0;         // ...until N_meas >= MIN_TAUS * tau_int (for both M and M^2)
const int N_HIST = 20000;              // sweeps from the start of each run kept for the thermalisation figure
const int HIST_BLOCK = 20;             // ...stored as averages over blocks of this many sweeps
const double C_WIN = 6.0;              // automatic windowing: stop at the first W >= C_WIN * tau_int(W)
const int NQ = 2;                      // number of values of q
const int QS[NQ] = {3, 5};             // the values of q

// ----------------------------------------------------------------------------------------------------
// A two-dimensional grid holding a value of type T at every site, as in the past-paper Field<T> class
template <typename T>
class Field {                                                      // nx x ny grid of T
  private:
    std::vector<T> data_;                                          // the values, row by row
    int nx_, ny_;                                                  // grid extents
  public:
    Field(int nx, int ny) : data_(nx * ny), nx_(nx), ny_(ny) {}    // constructor: allocate nx * ny values
    T& operator()(int x, int y) { return data_[y * nx_ + x]; }     // read/write access to site (x, y)
    int nx() const { return nx_; }                                 // extent in x
    int ny() const { return ny_; }                                 // extent in y
};  // end of Field

// The pseudo-random number generator (PRNG): the Mersenne twister. The notes' RANLUX (std::ranlux48) also
// works here but is ~35 times slower.
using Engine = std::mt19937_64;                                    // the PRNG

// One generator per run, giving uniform numbers r in [0, 1)
struct Rng {                                                       // one generator per run
    Engine engine;                                                 // the generator
    std::uniform_real_distribution<double> uniform{0.0, 1.0};      // uniform on [0, 1)
    explicit Rng(std::uint64_t seed) : engine(seed) {}             // seed it
    double operator()() { return uniform(engine); }                // next uniform number
};  // end of Rng

// ----------------------------------------------------------------------------------------------------
// One Metropolis sweep of the q-state Potts field at inverse temperature beta. Fixed point:
// mu(sigma) = exp(-beta S(sigma)) / Z. count[k] = number of sites holding spin k, kept up to date.
void update_potts(double beta, int q, Field<int>& sigma, std::vector<long>& count, Rng& rng) {
    const int nx = sigma.nx(), ny = sigma.ny();                    // grid extents
    double accept[5];                                              // exp(-beta dS) for dS = 0, ..., 4
    for (int dS = 0; dS <= 4; ++dS) accept[dS] = std::exp(-beta * dS);  // tabulate once per sweep
    for (int y = 0; y < ny; ++y) {                                 // rows
        const int yp = (y + 1 == ny) ? 0 : y + 1;                  // neighbour above, wrapped periodically
        const int ym = (y == 0) ? ny - 1 : y - 1;                  // neighbour below, wrapped periodically
        for (int x = 0; x < nx; ++x) {                             // sites in the row
            const int xp = (x + 1 == nx) ? 0 : x + 1;              // neighbour to the right, wrapped
            const int xm = (x == 0) ? nx - 1 : x - 1;              // neighbour to the left, wrapped
            const int old_s = sigma(x, y);                         // current spin
            const int new_s = 1 + static_cast<int>(rng() * q);     // proposal: a randomly chosen value in {1, ..., q}
            const int nb[4] = {sigma(xp, y), sigma(xm, y), sigma(x, yp), sigma(x, ym)};  // the four neighbours
            int dS = 0;                                            // dS = S(proposal) - S(current), from the 4 bonds:
            for (int n = 0; n < 4; ++n)                            // each bond to a neighbour...
                dS += (nb[n] == old_s) - (nb[n] == new_s);         // ...+1 if it becomes frustrated, -1 if it stops being
            if (dS <= 0 || rng() < accept[dS]) {                   // Metropolis: accept with p_acc = min{1, exp(-beta dS)}
                sigma(x, y) = new_s;                               // accept: change the spin
                --count[old_s];                                    // one fewer site with the old spin
                ++count[new_s];                                    // one more with the new spin
            }  // otherwise reject: the next entry in the chain is the current configuration again
        }  // end of the row
    }  // end of the sweep
}  // end of update_potts

// Fractional magnetisation M = (q f - 1)/(q - 1), with f the fraction of sites holding the commonest spin
double magnetisation(int q, const std::vector<long>& count, int volume) {
    const long most = *std::max_element(count.begin() + 1, count.end());  // count of the commonest spin (count[1..q])
    const double f = static_cast<double>(most) / volume;           // fraction f(sigma)
    return (q * f - 1.0) / (q - 1.0);                              // M(sigma)
}  // end of magnetisation

// ----------------------------------------------------------------------------------------------------
// Mean, integrated autocorrelation time and error of the mean of a correlated time series
struct Estimate {                                                  // result of the analysis
    double mean;                                                   // sample mean
    double error;                                                  // sqrt(2 tau_int Gamma(0) / N)
    double tau;                                                    // integrated autocorrelation time, in sweeps
};  // end of Estimate

Estimate analyse(const std::vector<double>& a) {                   // a = measurements, one per sweep
    const long N = static_cast<long>(a.size());                    // number of measurements
    double mean = 0.0;                                             // sample mean...
    for (double v : a) mean += v;                                  // ...sum...
    mean /= N;                                                     // ...divided by N
    std::vector<double> d(N);                                      // deviations from the mean
    for (long i = 0; i < N; ++i) d[i] = a[i] - mean;               // fill them in
    auto Gamma = [&](long t) {                                     // autocorrelation function Gamma(t)
        double s = 0.0;                                            // sum of d_i d_{i+t}
        for (long i = 0; i + t < N; ++i) s += d[i] * d[i + t];     // over all pairs t apart
        return s / (N - t);                                        // average over the N - t pairs
    };  // end of Gamma
    const double G0 = Gamma(0);                                    // Gamma(0) = variance of the series
    double tau = 0.5;                                              // tau_int(W) = 1/2 + sum_{t=1}^{W} rho(t)
    for (long W = 1; W < N / 2; ++W) {                             // grow the window one step at a time
        tau += Gamma(W) / G0;                                      // add rho(W)
        if (W >= C_WIN * tau) break;                               // automatic windowing: window long enough
    }  // end of the window loop
    return {mean, std::sqrt(2.0 * tau * G0 / N), tau};             // mean, error, tau_int
}  // end of analyse

// ----------------------------------------------------------------------------------------------------
// Everything recorded by one run (one q, one beta, one start)
struct Run {                                                       // results of a run
    Estimate M, M2;                                                // <M> and <M^2>
    long N;                                                        // number of measurements, N_meas
    std::vector<double> history;                                   // M over the first N_HIST sweeps, block averages
};  // end of Run

// Thermalise for N_THERM sweeps, then measure M after every sweep until N_meas >= MIN_TAUS * tau_int
Run simulate(int q, double beta, bool cold, std::uint64_t seed) {
    Rng rng(seed);                                                 // independent random numbers for this run
    Field<int> sigma(L, L);                                        // the spin field
    std::vector<long> count(q + 1, 0);                             // count[k] for spins k = 1..q (count[0] unused)
    for (int y = 0; y < L; ++y)                                    // initial configuration:
        for (int x = 0; x < L; ++x) {                              // every site
            sigma(x, y) = cold ? 1 : 1 + static_cast<int>(rng() * q);  // cold: all spins 1; hot: random spins
            ++count[sigma(x, y)];                                  // count it
        }  // end of the start
    Run r;                                                         // what this run records
    r.history.reserve(N_HIST);                                     // room for the start of the chain
    for (long t = 0; t < N_THERM; ++t) {                           // thermalisation, one sweep per step
        update_potts(beta, q, sigma, count, rng);                  // one Metropolis sweep
        const double M = magnetisation(q, count, L * L);           // measure M (for the figure only)
        if (t < N_HIST && t % HIST_BLOCK == 0) r.history.push_back(0.0);  // start a new block of the history
        if (t < N_HIST) r.history.back() += M / HIST_BLOCK;        // add M to the block average
    }  // end of thermalisation
    std::vector<double> series, M2;                                // M and M^2 after each measurement sweep
    long target = N_START;                                         // length to measure up to
    do {                                                           // measure, then double the length...
        while (static_cast<long>(series.size()) < target) {        // up to the target length
            update_potts(beta, q, sigma, count, rng);              // one Metropolis sweep
            const double M = magnetisation(q, count, L * L);       // measure M on the new configuration
            series.push_back(M);                                   // a measurement of M
            M2.push_back(M * M);                                   // and of M^2
        }  // end of this stretch
        r.M = analyse(series);                                     // <M>, its error and tau_int so far
        r.M2 = analyse(M2);                                        // <M^2>, its error and tau_int so far
        target *= 2;                                               // next length, if needed
    } while (series.size() < MIN_TAUS * std::max(r.M.tau, r.M2.tau));  // ...until N_meas >= MIN_TAUS * tau_int
    r.N = static_cast<long>(series.size());                        // N_meas for this run
    return r;                                                      // done
}  // end of simulate

// ----------------------------------------------------------------------------------------------------
// value(error) notation for LaTeX, error to two significant figures, e.g. vwe(0.61234, 0.00123) -> "0.6123(12)"
std::string vwe(double v, double e) {                              // value and its error
    int dp = 1 - static_cast<int>(std::floor(std::log10(e)));      // decimal places so that e has 2 digits
    if (std::lround(e * std::pow(10.0, dp)) >= 100) --dp;          // e.g. 0.00996 would round to "100"
    dp = std::max(dp, 0);                                          // never negative
    char buf[64];                                                  // printf buffer
    std::snprintf(buf, sizeof buf, "%.*f(%ld)", dp, v, std::lround(e * std::pow(10.0, dp)));  // e.g. 0.6123(12)
    return buf;                                                    // as a string
}  // end of vwe

// Hot and cold runs at one beta, combined
struct Row { double beta, M, dM, M2, dM2, tauM, pullM, pullM2; long N; };  // one beta, one q

// Draw the two figures with gnuplot. rows[iq * NBETA + ib] are the results; hot[iq], cold[iq] are the first
// N_HIST sweeps (block averages) of the two runs at the beta nearest beta_c, ibc[iq].
void make_plots(const std::vector<Row>& rows, const std::vector<double> hot[NQ],
                const std::vector<double> cold[NQ], const int ibc[NQ]) {
    FILE* gp = std::fopen("potts_plots.gp", "w");                  // the gnuplot script, kept as a file
    if (!gp) {                                                     // could not create the file
        std::fprintf(stderr, "cannot write potts_plots.gp -- skipping plots\n");
        return;
    }

    const char* colour[NQ] = {"#2a78d6", "#eb6834"};               // q = 3 blue, q = 5 orange
    const int point[NQ] = {7, 5};                                  // q = 3 circles, q = 5 squares
    for (int iq = 0; iq < NQ; ++iq) {                              // the data, as named datablocks $Q3, $Q5
        std::fprintf(gp, "$Q%d << EOD\n", QS[iq]);                 // start of the block
        for (int ib = 0; ib < NBETA; ++ib) {                       // beta, <M>, error, <M^2>, error
            const Row& r = rows[iq * NBETA + ib];                  // this beta
            std::fprintf(gp, "%.6f %.8f %.8f %.8f %.8f\n", r.beta, r.M, r.dM, r.M2, r.dM2);
        }  // end of the betas
        std::fprintf(gp, "EOD\n");                                 // end of the block
        std::fprintf(gp, "$H%d << EOD\n", QS[iq]);                 // the start of the hot and cold runs
        for (size_t k = 0; k < hot[iq].size(); ++k)                // one line per block of HIST_BLOCK sweeps
            std::fprintf(gp, "%ld %.5f %.5f\n", static_cast<long>((k + 1) * HIST_BLOCK), hot[iq][k], cold[iq][k]);
        std::fprintf(gp, "EOD\n");                                 // end of the block
    }  // end of the data

    // Figure: <M> and <M^2> against beta, with beta_c = ln(1 + sqrt q) as dashed lines
    std::fprintf(gp, "set encoding utf8\n"
                     "set terminal pngcairo size 1200,500 font 'Helvetica,12'\n"
                     "set output 'potts_magnetisation.png'\n"
                     "set multiplot layout 1,2\n"
                     "set grid lc rgb '#e4e3de'\n"
                     "set key top left\n"
                     "set xlabel 'β'\n"
                     "set xrange [0.45:1.55]\n"
                     "set yrange [0:1.02]\n");
    for (int iq = 0; iq < NQ; ++iq) {                              // beta_c for each q
        const double bc = std::log(1.0 + std::sqrt(static_cast<double>(QS[iq])));  // ln(1 + sqrt q)
        std::fprintf(gp, "set arrow from first %.4f, graph 0 to first %.4f, graph 1 nohead dt 2 lc rgb '%s'\n",
                     bc, bc, colour[iq]);                          // dashed vertical line
    }  // end of beta_c
    for (int col = 2; col <= 4; col += 2) {                        // column 2: <M>, column 4: <M^2>
        std::fprintf(gp, "set ylabel '%s'\n", col == 2 ? "⟨M⟩" : "⟨M^2⟩");  // axis label
        std::fprintf(gp, "plot $Q3 u 1:%d:%d w yerrorbars pt %d ps 0.8 lc rgb '%s' t 'q = 3', "
                         "$Q5 u 1:%d:%d w yerrorbars pt %d ps 0.8 lc rgb '%s' t 'q = 5'\n",
                     col, col + 1, point[0], colour[0], col, col + 1, point[1], colour[1]);  // both q
    }  // end of the two panels
    std::fprintf(gp, "unset multiplot\n");                         // Figure done

    // Figure: thermalisation from hot and cold starts at the beta nearest beta_c
    std::fprintf(gp, "reset\n"
                     "set terminal pngcairo size 1200,500 font 'Helvetica,12'\n"
                     "set output 'potts_thermalisation.png'\n"
                     "set multiplot layout 1,2\n"
                     "set grid lc rgb '#e4e3de'\n"
                     "set key bottom right\n"
                     "set xlabel 'sweep'\n"
                     "set ylabel 'M (average over %d sweeps)'\n"
                     "set yrange [0:1.02]\n", HIST_BLOCK);
    for (int iq = 0; iq < NQ; ++iq) {                              // one panel per q
        const Row& r = rows[iq * NBETA + ibc[iq]];                 // results at that beta
        std::fprintf(gp, "set title 'q = %d,  β = %.4f'\n", QS[iq], r.beta);  // panel title
        std::fprintf(gp, "plot $H%d u 1:2 w l lw 1.5 lc rgb '#eb6834' t 'hot start', "
                         "$H%d u 1:3 w l lw 1.5 lc rgb '#2a78d6' t 'cold start', "
                         "%.6f w l dt 2 lw 2 lc rgb '#6b6a64' t 'final ⟨M⟩'\n", QS[iq], QS[iq], r.M);
    }  // end of the panels
    std::fprintf(gp, "unset multiplot\n");                         // Figure done
    std::fclose(gp);                                               // script complete
    if (std::system("gnuplot potts_plots.gp") != 0)                // run it; non-zero = gnuplot missing or failed
        std::fprintf(stderr, "gnuplot failed -- run 'gnuplot potts_plots.gp' to see why\n");
    else                                                           // success
        std::fprintf(stderr, "wrote potts_magnetisation.png and potts_thermalisation.png\n");
}  // end of make_plots

int main() {                                                       // program entry point
    // ---------- all runs: 2 values of q x 50 values of beta x 2 starts ----------
    const int NRUN = NQ * NBETA * 2;                               // 200 runs
    std::vector<Run> runs(NRUN);                                   // results, indexed by (iq, ib, start)
    auto beta_of = [](int ib) { return BETA_MIN + ib * (BETA_MAX - BETA_MIN) / (NBETA - 1); };  // 0.5, ..., 1.5
    auto index = [](int iq, int ib, int cold) { return (iq * NBETA + ib) * 2 + cold; };        // position in runs
    for (int n = 0; n < NRUN; ++n) {                               // every run
        const int cold = n % 2, ib = (n / 2) % NBETA, iq = n / (2 * NBETA);  // which run this is
        const std::uint64_t seed = 1000003ULL * (n + 1) + 12345ULL;  // a different, reproducible seed for every run
        runs[n] = simulate(QS[iq], beta_of(ib), cold == 1, seed);  // do it
    }  // end of the runs

    // ---------- combine hot and cold runs ----------
    std::vector<Row> rows(NQ * NBETA);                             // all the combined results
    for (int iq = 0; iq < NQ; ++iq)                                // for each q
        for (int ib = 0; ib < NBETA; ++ib) {                       // for each beta
            const Run& h = runs[index(iq, ib, 0)];                 // hot start
            const Run& c = runs[index(iq, ib, 1)];                 // cold start
            Row& r = rows[iq * NBETA + ib];                        // the combined row
            r.beta = beta_of(ib);                                  // beta
            r.N = h.N + c.N;                                       // measurements in the two runs together
            const double wh = double(h.N) / r.N, wc = double(c.N) / r.N;  // weights: share of the measurements
            r.M = wh * h.M.mean + wc * c.M.mean;                   // average of the two runs
            r.dM = std::sqrt(wh * wh * h.M.error * h.M.error + wc * wc * c.M.error * c.M.error);  // its error
            r.M2 = wh * h.M2.mean + wc * c.M2.mean;                // same for <M^2>
            r.dM2 = std::sqrt(wh * wh * h.M2.error * h.M2.error + wc * wc * c.M2.error * c.M2.error);  // its error
            r.tauM = 0.5 * (h.M.tau + c.M.tau);                    // tau_int(M), averaged over the two runs
            r.pullM = (h.M.mean - c.M.mean) / std::sqrt(h.M.error * h.M.error + c.M.error * c.M.error);  // hot - cold, in errors
            r.pullM2 = (h.M2.mean - c.M2.mean) / std::sqrt(h.M2.error * h.M2.error + c.M2.error * c.M2.error);  // same, M^2
        }  // end of the betas and values of q

    // ---------- Table 1: <M> and <M^2> ----------
    std::printf("\\begin{table}[p]\n  \\centering\n  \\footnotesize\n");   // full-page float, small font
    std::printf("  \\caption{$\\langle M\\rangle$ and $\\langle M^2\\rangle$ on the $%d\\times%d$ grid. Each value "
                "averages a hot-start and a cold-start run; each run discards $5\\times10^{4}$ thermalisation sweeps and then "
                "measures until $N_{\\rm meas} \\ge %.0f\\,\\tau_{\\rm int}$. The error in brackets applies to the "
                "last digits. $\\tau_{\\rm int}$ is the integrated autocorrelation time of $M$, in sweeps, and "
                "$N_{\\rm meas}$ is the number of measurement sweeps in the two runs together.}\n", L, L,
                MIN_TAUS);                                         // caption
    std::printf("  \\label{tab:results}\n");                       // label
    std::printf("  \\begin{tabular}{c llrr llrr}\n    \\toprule\n"); // columns
    std::printf("    & \\multicolumn{4}{c}{$q = 3$} & \\multicolumn{4}{c}{$q = 5$} \\\\\n");  // group headers
    std::printf("    \\cmidrule(lr){2-5} \\cmidrule(lr){6-9}\n");  // rules under the group headers
    std::printf("    $\\beta$ & $\\langle M\\rangle$ & $\\langle M^2\\rangle$ & $\\tau_{\\rm int}$ & $N_{\\rm meas}$ & "
                "$\\langle M\\rangle$ & $\\langle M^2\\rangle$ & $\\tau_{\\rm int}$ & $N_{\\rm meas}$ \\\\\n"
                "    \\midrule\n");                               // header
    for (int ib = 0; ib < NBETA; ++ib) {                           // one row per beta
        const Row& a = rows[ib];                                   // q = 3
        const Row& b = rows[NBETA + ib];                           // q = 5
        std::printf("    %.4f & %s & %s & %.1f & %ld & %s & %s & %.1f & %ld \\\\\n", a.beta, vwe(a.M, a.dM).c_str(),
                    vwe(a.M2, a.dM2).c_str(), a.tauM, a.N, vwe(b.M, b.dM).c_str(), vwe(b.M2, b.dM2).c_str(), b.tauM, b.N);
    }  // end of the rows
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n\n");  // close Table 1

    // ---------- Table 2: is the statistics large enough? ----------
    std::printf("\\begin{table}[htbp]\n  \\centering\n  \\small\n"); // float, centred
    std::printf("  \\caption{Size of the statistics. $\\tau_{\\rm max}$ is the largest integrated autocorrelation "
                "time over all runs and both observables, at $\\beta_{\\rm max}$, and $N_{\\rm meas}$ is the length of that run. $\\chi^2/50$ compares the hot- "
                "and cold-start runs: $\\chi^2 = \\sum_\\beta z_\\beta^2$ with $z_\\beta$ the difference of the two "
                "estimates divided by its error, expected to be $1 \\pm 0.2$.}\n");  // caption
    std::printf("  \\label{tab:stats}\n");                         // label
    std::printf("  \\begin{tabular}{ccccccc}\n    \\toprule\n");   // columns
    std::printf("    $q$ & $\\tau_{\\rm max}$ & $\\beta_{\\rm max}$ & $N_{\\rm therm}/\\tau_{\\rm max}$ & "
                "$N_{\\rm meas}/\\tau_{\\rm max}$ & $\\chi^2/50$, $M$ & $\\chi^2/50$, $M^2$ \\\\\n    \\midrule\n");  // header
    for (int iq = 0; iq < NQ; ++iq) {                              // one row per q
        double tmax = 0.0, bmax = 0.0, nmax = 0.0, chiM = 0.0, chiM2 = 0.0;  // largest tau, where, its N_meas, chi^2
        for (int ib = 0; ib < NBETA; ++ib) {                       // over all betas
            const Row& r = rows[iq * NBETA + ib];                  // this beta
            for (int c = 0; c <= 1; ++c) {                         // both runs
                const Run& run = runs[index(iq, ib, c)];           // this run
                const double t = std::max(run.M.tau, run.M2.tau);  // its larger tau_int
                if (t > tmax) { tmax = t; bmax = r.beta; nmax = run.N; }  // the largest so far
            }  // end of the runs
            chiM += r.pullM * r.pullM;                             // add z^2 for M
            chiM2 += r.pullM2 * r.pullM2;                          // add z^2 for M^2
        }  // end of the betas
        std::printf("    %d & %.0f & %.4f & %.0f & %.0f & %.2f & %.2f \\\\\n", QS[iq], tmax, bmax,
                    N_THERM / tmax, nmax / tmax, chiM / NBETA, chiM2 / NBETA);  // the row
    }  // end of the values of q
    std::printf("    \\bottomrule\n  \\end{tabular}\n\\end{table}\n");  // close Table 2
    std::fflush(stdout);                                           // tables out before plotting

    // ---------- the figures ----------
    std::vector<double> hot[NQ], cold[NQ];                         // start of the runs at the beta nearest beta_c
    int ibc[NQ];                                                   // index of that beta
    for (int iq = 0; iq < NQ; ++iq) {                              // for each q
        const double bc = std::log(1.0 + std::sqrt(static_cast<double>(QS[iq])));  // beta_c = ln(1 + sqrt q)
        ibc[iq] = static_cast<int>(std::lround((bc - BETA_MIN) / (BETA_MAX - BETA_MIN) * (NBETA - 1)));  // nearest
        hot[iq] = runs[index(iq, ibc[iq], 0)].history;             // hot start
        cold[iq] = runs[index(iq, ibc[iq], 1)].history;            // cold start
    }  // end of the values of q
    make_plots(rows, hot, cold, ibc);                              // draw them
    return 0;                                                      // success
}  // end of main
