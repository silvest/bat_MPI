// Mode-jump ("darting") moves between the modes of a library.
//
// The likelihood is a mixture of three well separated Gaussians in three parameters,
//   L(x) = sum_k w_k N(x; m_k, L_k L_k^T),   w = (0.6, 0.3, 0.1),
// with flat priors wide enough for every mode. At temperature T the replicas sample
// L^(1/T), whose mode masses are proportional to w_k^(1/T) |det L_k|^(1 - 1/T). With
// the exact library (the true centers and Cholesky factors), a jump from mode i to j
// keeps the whitened coordinate z, and the tempered ratio times the Jacobian is the
// same for every z: (w_j/w_i)^(1/T) (|det L_j|/|det L_i|)^(1 - 1/T). The acceptance rate
// of every ordered pair therefore equals min(1, that ratio), which checks detailed
// balance pair by pair, not only the stationary masses.
//
// The modes lie at least ten standard deviations apart, and factorized local moves
// change one coordinate at a time, which never leads from one mode to another: plain
// Metropolis never leaves the starting mode; every chain starts in mode 0.
//
// Scenarios: config (validation, library files, classification, SetPrecision, "off
// means unchanged"), plain (no jumps: stuck), jump (exact library: masses and pair
// acceptance), rough (a poor library: shifted and scaled modes, a mode without mass, a
// dart overlapping another and a dart beyond the limits; the masses must still be
// exact), nearest (the rough library with nearest-dart regions: no state is left in
// "several"), pt (exact library at temperatures 1, 2 and 4, staged warmup, CSV output),
// gap (a parameter with a disjoint flat prior, described in its gap-free coordinate; see
// GapModel).
#include <BAT/BCModel.h>
#include <BAT/BCDisjointFlatPrior.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

typedef BCEngineMCMC::ModeJump Mode;

static void check(bool ok, const std::string& message)
{ if (!ok) throw std::runtime_error(message); }

template <class E = std::invalid_argument, class F> static bool throws(F f)
{
    try { f(); } catch (const E&) { return true; }
    return false;
}

static const unsigned D = 3, K = 3;
static const double weights[K] = {0.6, 0.3, 0.1};
static const std::vector<std::vector<double> > centers = {{-5., -5., 0.}, {5., 0., 3.}, {0., 5., -4.}};
static const std::vector<std::vector<double> > factors = { // row-major lower-triangular Cholesky factors
    {0.5, 0., 0., 0.2, 0.3, 0., -0.1, 0.1, 0.4},
    {0.8, 0., 0., -0.3, 0.5, 0., 0.2, 0.2, 0.6},
    {0.3, 0., 0., 0.1, 0.25, 0., 0.05, -0.1, 0.2}};

static double logDet(const std::vector<double>& L)
{ return std::log(L[0]) + std::log(L[4]) + std::log(L[8]); }

static std::vector<Mode> exactModes()
{
    std::vector<Mode> modes;
    for (unsigned k = 0; k < K; ++k) modes.push_back(Mode{"mode" + std::to_string(k), centers[k], factors[k]});
    return modes;
}

static const std::vector<std::string> names = {"x0", "x1", "x2"};

class MixtureModel : public BCModel {
public:
    std::vector<std::vector<double> > visits; // per cold chain and mode
    unsigned long long samples = 0, callbacks = 0;

    MixtureModel() : BCModel("mode_jump_test") {
        for (unsigned i = 0; i < D; ++i) AddParameter(names[i], -10., 10.);
        SetPriorConstantAll();
    }
    static double logGauss(const std::vector<double>& x, unsigned k) {
        const std::vector<double>& L = factors[k];
        double z[D], norm2 = 0.;
        for (unsigned i = 0; i < D; ++i) {
            double v = x[i] - centers[k][i];
            for (unsigned l = 0; l < i; ++l) v -= L[i * D + l] * z[l];
            z[i] = v / L[i * D + i];
            norm2 += z[i] * z[i];
        }
        return -0.5 * D * std::log(2. * M_PI) - logDet(L) - 0.5 * norm2;
    }
    double LogLikelihood(const std::vector<double>& x) override {
        double terms[K], top = -INFINITY;
        for (unsigned k = 0; k < K; ++k) top = std::max(top, terms[k] = std::log(weights[k]) + logGauss(x, k));
        double sum = 0.;
        for (unsigned k = 0; k < K; ++k) sum += std::exp(terms[k] - top);
        return top + std::log(sum);
    }
    static unsigned nearest(const std::vector<double>& x) {
        unsigned best = 0;
        double dmin = INFINITY;
        for (unsigned k = 0; k < K; ++k) {
            double d = 0.;
            for (unsigned i = 0; i < D; ++i) d += std::pow(x[i] - centers[k][i], 2);
            if (d < dmin) { dmin = d; best = k; }
        }
        return best;
    }
    void MCMCUserIterationInterface() override {
        const unsigned n = GetNColdChains();
        if (visits.empty()) visits.assign(n, std::vector<double>(K, 0.));
        for (unsigned c = 0; c < n; ++c) visits[c][nearest(fMCMCStates[c].parameters)] += 1.;
        ++samples;
    }
    void MCMCCurrentPointInterface(const std::vector<double>&, int, bool) override {
        if (GetPhase() == kMainRun) ++callbacks;
    }
    double fraction(unsigned k) const {
        double n = 0.;
        for (const auto& chain : visits) n += chain[k];
        return n / (visits.size() * samples);
    }
};

// Exact mode masses at temperature T.
static std::vector<double> masses(double T)
{
    std::vector<double> m(K);
    double z = 0.;
    for (unsigned k = 0; k < K; ++k) z += m[k] = std::pow(weights[k], 1. / T) * std::exp((1. - 1. / T) * logDet(factors[k]));
    for (double& v : m) v /= z;
    return m;
}

static double exactLogRatio(unsigned i, unsigned j, double T)
{
    return std::log(weights[j] / weights[i]) / T + (1. - 1. / T) * (logDet(factors[j]) - logDet(factors[i]));
}

static double exactAcceptance(unsigned i, unsigned j, double T)
{
    return std::min(1., std::exp(exactLogRatio(i, j, T)));
}

// Gap scenario. s has the prior flat on [-3, -1] u [1, 3], y flat on [-10, 10]. Mode A
// (weight 0.7) is a Gaussian in y around -4 that does not depend on s, so s is uniform
// over both intervals; mode B (0.3) is a Gaussian in y around +4 times a Gaussian in s
// around 2 (sd 0.4), normalized over [1, 3]. The posterior masses are the weights.
// In the gap-free coordinate u of s (u = s + 3 below the gap, s + 1 above it), mode A is
// uniform on [0, 4] and mode B is a Gaussian around 3; the library describes both in u,
// so jumps from B to A land on either side of the gap, and some land beyond [0, 4].
// In s itself, mode A has its center inside the gap and no Gaussian fits it.
static const BCEngineMCMC::ModeJumpIntervals gapIntervals = {{-3., -1.}, {1., 3.}};
static const double gapWeights[2] = {0.7, 0.3}, gapSd = 0.4;
static const std::vector<std::string> gapNames = {"s", "y"};

static double logNormal(double x, double mean, double sd)
{ return -0.5 * std::log(2. * M_PI) - std::log(sd) - 0.5 * std::pow((x - mean) / sd, 2); }

class GapModel : public BCModel {
public:
    unsigned long long samples = 0, inA = 0, negativeA = 0, inB = 0;
    double sumSB = 0.;

    GapModel() : BCModel("mode_jump_gap_test") {
        AddParameter("s", -3., 3.);
        GetParameter(0).SetPrior(std::make_shared<BCDisjointFlatPrior>(gapIntervals));
        AddParameter("y", -10., 10.);
        GetParameter(1).SetPriorConstant();
    }
    double LogLikelihood(const std::vector<double>& x) override {
        const double norm = std::erf(1. / gapSd / std::sqrt(2.)); // N(s; 2, sd) over [1, 3]
        const double a = std::log(gapWeights[0]) + logNormal(x[1], -4., 0.5);
        const double b = std::log(gapWeights[1]) + logNormal(x[1], 4., 0.5) + std::log(4.) + logNormal(x[0], 2., gapSd)
                         - std::log(norm);
        const double top = std::max(a, b);
        return top + std::log(std::exp(a - top) + std::exp(b - top));
    }
    void MCMCUserIterationInterface() override {
        for (unsigned c = 0; c < GetNColdChains(); ++c) {
            const std::vector<double>& x = fMCMCStates[c].parameters;
            if (x[1] < 0.) { ++inA; negativeA += x[0] < 0.; }
            else { ++inB; sumSB += x[0]; }
        }
        ++samples;
    }
};

static void configure(BCModel& m, unsigned chains, unsigned seed);

static std::vector<Mode> gapModes()
{
    return {Mode{"A", {2., -4.}, {4. / std::sqrt(12.), 0., 0., 0.5}}, Mode{"B", {3., 4.}, {gapSd, 0., 0., 0.5}}};
}

static void runGap()
{
    const std::vector<Mode> modes = gapModes();
    const std::vector<BCEngineMCMC::ModeJumpIntervals> intervals = {gapIntervals, {}};
    {
        GapModel m;
        // The intervals must be those of the parameter's own disjoint prior.
        check(throws([&] { m.SetModeJumps(gapNames, modes, 3.5, 0.3, {gapIntervals}); }), "intervals for one of two parameters were accepted");
        check(throws([&] { m.SetModeJumps(gapNames, modes, 3.5, 0.3, {{{-3., -1.}, {1., 2.5}}, {}}); }),
              "intervals unlike those of the prior were accepted");
        check(throws([&] { m.SetModeJumps(gapNames, modes, 3.5, 0.3, {gapIntervals, gapIntervals}); }),
              "intervals for a parameter without a disjoint prior were accepted");
        check(throws([&] { m.SetModeJumps(gapNames, modes, 3.5, 0.3, {{{-3., 3.}}, {}}); }), "a single interval was accepted");
        check(throws([&] { m.SetModeJumps(gapNames, modes, 3.5, 0.3, {{{1., 3.}, {-3., -1.}}, {}}); }),
              "decreasing intervals were accepted");
        m.SetModeJumps(gapNames, modes, 3.5, 0.3, intervals);
        check(m.GetModeJumpIntervals() == intervals, "intervals not stored");
        // Classification in the gap-free coordinate: s = -2 and s = 2 are u = 1 and u = 3.
        std::vector<double> z;
        check(m.ClassifyModeJumpPoint({-2., -4.}, &z) == 0 && std::abs(z[0] + 1. / (4. / std::sqrt(12.))) < 1e-12,
              "s = -2 has the wrong gap-free coordinate");
        check(m.ClassifyModeJumpPoint({2., 4.}, &z) == 1 && std::abs(z[0]) < 1e-12, "s = 2 has the wrong gap-free coordinate");
        check(m.ClassifyModeJumpPoint({0., -4.}) == 2, "a point inside the gap was classified");
        // Library files: version 2 round trip; reading it without intervals fails.
        const std::string file = "mode_jump_gap_library.txt";
        BCEngineMCMC::WriteModeJumpLibrary(file, gapNames, modes, 3.5, intervals);
        std::vector<std::string> n;
        std::vector<Mode> read;
        std::vector<BCEngineMCMC::ModeJumpIntervals> iv;
        double r = 0.;
        BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r, &iv);
        check(n == gapNames && r == 3.5 && iv == intervals && read.size() == 2 && read[0].mean == modes[0].mean
              && read[0].cholesky == modes[0].cholesky && read[1].cholesky == modes[1].cholesky, "version 2 round trip failed");
        {
            std::ifstream in(file.c_str());
            std::string first;
            check(std::getline(in, first) && first == "BAT_MODE_JUMPS 2", "a library with intervals was not written as version 2");
        }
        check(throws([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }), "version 2 read without intervals");
        GapModel f;
        f.SetModeJumps(file, 0.3);
        check(f.GetModeJumpIntervals() == intervals, "SetModeJumps(file) lost the intervals");
        std::remove(file.c_str());
    }
    GapModel m;
    configure(m, 4, 13579);
    m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), {-2., -4.}));
    m.SetModeJumps(gapNames, modes, 3.5, 0.3, intervals);
    const unsigned run = 40000;
    m.SetNIterationsRun(run);
    m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const double total = double(m.inA + m.inB);
    const double massB = m.inB / total, negative = double(m.negativeA) / m.inA, meanSB = m.sumSB / m.inB;
    const std::vector<BCEngineMCMC::ModeJumpCounts> stats = m.GetModeJumpStatistics("production");
    check(stats.size() == 4, "wrong statistics layout");
    const BCEngineMCMC::ModeJumpCounts& ab = stats[1];
    const BCEngineMCMC::ModeJumpCounts& ba = stats[2];
    std::ostringstream report;
    report.precision(4);
    report << "P(B) " << massB << " (exact " << gapWeights[1] << "), P(s < 0 | A) " << negative << ", <s | B> " << meanSB
           << "; A->B " << ab.accepted << '/' << ab.attempts << " (invalid " << ab.invalid << "), B->A " << ba.accepted
           << '/' << ba.attempts << " (invalid " << ba.invalid << ')';
    std::cout << "gap: " << report.str() << std::endl;
    check(std::abs(massB - gapWeights[1]) < 0.025, "mode masses differ from the exact posterior");
    check(std::abs(negative - 0.5) < 0.03, "s is not uniform over both intervals in mode A");
    check(std::abs(meanSB - 2.) < 0.03, "s has the wrong mean in mode B");
    check(ab.accepted > 500 && ba.accepted > 500, "too few accepted jumps");
    check(ab.invalid == 0, "a jump from A left the gap-free range");
    check(ba.invalid > 0, "no jump from B left [0, 4]: the scenario does not test that path");
}

static void stopWorkers(int size)
{
    if (size < 2) return;
    std::vector<double> stop((D + 1) * size, 0.), dummy(D + 1);
    for (int p = 1; p < size; ++p) stop[(D + 1) * p] = -1.;
    MPI_Scatter(stop.data(), D + 1, MPI_DOUBLE, dummy.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

static void configure(BCModel& m, unsigned chains, unsigned seed)
{
    m.SetNChains(chains);
    m.SetRandomSeed(seed);
    m.SetProposeMultivariate(false);
    m.SetProposalFunctionDof(0.);
    m.SetNIterationsPreRunMin(2000);
    m.SetNIterationsPreRunMax(4000);
    m.SetNIterationsPreRunCheck(500);
    m.SetNIterationsPreRunFactorized(0);
    m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), centers[0]));
}

static void runConfig()
{
    const std::vector<Mode> exact = exactModes();
    {
        MixtureModel m;
        check(!m.GetModeJumps(), "mode jumps on by default");
        check(throws([&] { m.SetModeJumps(names, exact, 4., 0.); }), "probability 0 was accepted");
        check(throws([&] { m.SetModeJumps(names, exact, 4., 1.); }), "probability 1 was accepted");
        check(throws([&] { m.SetModeJumps(names, exact, 4., NAN); }), "NaN probability was accepted");
        check(throws([&] { m.SetModeJumps(names, exact, 0.); }), "radius 0 was accepted");
        check(throws([&] { m.SetModeJumps(names, std::vector<Mode>(exact.begin(), exact.begin() + 1), 4.); }),
              "a single mode was accepted");
        std::vector<Mode> bad = exact;
        bad[1].label = bad[0].label;
        check(throws([&] { m.SetModeJumps(names, bad, 4.); }), "duplicate labels were accepted");
        bad = exact; bad[1].cholesky[1] = 0.1;
        check(throws([&] { m.SetModeJumps(names, bad, 4.); }), "an upper-triangular entry was accepted");
        bad = exact; bad[2].cholesky[4] = -0.1;
        check(throws([&] { m.SetModeJumps(names, bad, 4.); }), "a negative diagonal was accepted");
        bad = exact; bad[0].mean.pop_back();
        check(throws([&] { m.SetModeJumps(names, bad, 4.); }), "a short center was accepted");
        check(throws([&] { m.SetModeJumps({"x0", "x1", "x0"}, exact, 4.); }), "duplicate parameters were accepted");
        check(throws([&] { m.SetModeJumps({"x0", "x1", "y"}, exact, 4.); }), "an unknown parameter was accepted");
        check(!m.GetModeJumps(), "a rejected configuration enabled the move");
        m.SetModeJumps(names, exact, 4., 0.3);
        check(m.GetModeJumps() && m.GetModeJumpProbability() == 0.3 && m.GetModeJumpRadius() == 4.
              && m.GetModeJumpParameters() == std::vector<unsigned>({0, 1, 2}), "configuration not stored");
        // Classification: centers, far points, overlapping darts.
        for (unsigned k = 0; k < K; ++k) {
            std::vector<double> z;
            check(m.ClassifyModeJumpPoint(centers[k], &z) == k && z.size() == D && std::abs(z[0]) < 1e-15,
                  "a center was not classified in its own dart");
        }
        check(m.ClassifyModeJumpPoint({0., 0., 0.}) == K, "a point far from every mode was classified");
        std::vector<Mode> overlapping = exact;
        overlapping.push_back(Mode{"near0", {-4.8, -5., 0.}, factors[0]});
        m.SetModeJumps(names, overlapping, 4.);
        check(m.ClassifyModeJumpPoint(centers[0]) == overlapping.size() + 1, "overlapping darts were not detected");
        check(m.ClassifyModeJumpPoint(centers[1]) == 1, "a mode outside the overlap was not classified");
        // Nearest regions: the overlap goes to the closer center, in each mode's own metric.
        check(m.GetModeJumpRegions() == BCEngineMCMC::kModeJumpExclusive, "exclusive regions are not the default");
        m.SetModeJumpRegions(BCEngineMCMC::kModeJumpNearest);
        check(m.ClassifyModeJumpPoint(centers[0]) == 0, "nearest regions: a center went to another mode");
        check(m.ClassifyModeJumpPoint({-4.8, -5., 0.}) == 3, "nearest regions: the center of near0 went to another mode");
        check(m.ClassifyModeJumpPoint({0., 0., 0.}) == overlapping.size(), "nearest regions: a point in no dart was classified");
        m.SetModeJumpRegions(BCEngineMCMC::kModeJumpExclusive);
        m.DisableModeJumps();
        check(!m.GetModeJumps() && m.GetModeJumpParameters().empty(), "DisableModeJumps kept the library");
    }
    {
        // Library files: round trip, quoting, malformed input.
        std::vector<Mode> modes = exactModes();
        modes[0].label = "say \"zero\", +-";
        modes[1].mean[0] = 0.1 + 1e-17;
        const std::string file = "mode_jump_test_library.txt";
        BCEngineMCMC::WriteModeJumpLibrary(file, names, modes, 4.25);
        std::vector<std::string> n;
        std::vector<Mode> read;
        double r = 0.;
        BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r);
        check(n == names && r == 4.25 && read.size() == modes.size(), "library round trip changed the layout");
        for (unsigned k = 0; k < modes.size(); ++k)
            check(read[k].label == modes[k].label && read[k].mean == modes[k].mean && read[k].cholesky == modes[k].cholesky,
                  "library round trip changed a mode");
        MixtureModel m;
        m.SetModeJumps(file, 0.2);
        check(m.GetModeJumpModes().size() == K && m.GetModeJumpModes()[0].label == modes[0].label, "SetModeJumps(file) failed");
        std::string text;
        {
            std::ifstream in(file.c_str());
            std::stringstream ss; ss << in.rdbuf(); text = ss.str();
        }
        auto broken = [&](const std::string& from, const std::string& to) {
            std::string t = text;
            const size_t at = t.find(from);
            check(at != std::string::npos, "test setup: " + from);
            t.replace(at, from.size(), to);
            std::ofstream out(file.c_str(), std::ios::trunc); out << t;
        };
        broken("BAT_MODE_JUMPS 1", "BAT_MODE_JUMPS 3");
        check(throws([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }), "a wrong version was accepted");
        broken("MODES 3", "MODES 4");
        check(throws([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }), "a missing mode was accepted");
        broken("END", "");
        check(throws([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }), "a missing END was accepted");
        broken("RADIUS 4.25", "RADIUS -1");
        check(throws([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }), "a negative radius was accepted");
        std::remove(file.c_str());
        check(throws<std::runtime_error>([&] { BCEngineMCMC::ReadModeJumpLibrary(file, n, read, r); }),
              "a missing file did not throw");
    }
    {
        // A parameter fixed after configuration is refused at initialization.
        MixtureModel m;
        configure(m, 2, 7);
        m.SetModeJumps(names, exact, 4.);
        m.GetParameter(1).Fix(0.);
        m.SetNIterationsRun(10);
        check(throws([&] { m.MarginalizeAll(BCIntegrate::kMargMetropolis); }), "a fixed parameter was accepted at initialization");
    }
    {
        // SetPrecision copies the library and finds its parameters in the destination;
        // once sampling has started, the library cannot change.
        MixtureModel source, destination;
        source.SetModeJumps(names, exact, 4., 0.4);
        source.SetModeJumpRegions(BCEngineMCMC::kModeJumpNearest);
        destination.SetPrecision(source);
        check(destination.GetModeJumps() && destination.GetModeJumpProbability() == 0.4
              && destination.GetModeJumpParameters() == std::vector<unsigned>({0, 1, 2})
              && destination.GetModeJumpRegions() == BCEngineMCMC::kModeJumpNearest, "SetPrecision did not copy the library");
        configure(destination, 2, 5);
        destination.SetNIterationsRun(100);
        destination.MarginalizeAll(BCIntegrate::kMargMetropolis);
        MixtureModel other;
        std::vector<Mode> changed = exact;
        changed[0].mean[0] += 0.1;
        other.SetModeJumps(names, changed, 4., 0.4);
        check(throws<std::logic_error>([&] { destination.SetPrecision(other); }), "SetPrecision changed a running library");
        destination.SetPrecision(source); // the same library: accepted
        check(throws<std::logic_error>([&] { destination.SetModeJumps(names, exact, 4.); }), "reconfigured after initialization");
    }
    {
        // Off by default, and switching it off again restores the original chain exactly.
        std::vector<std::vector<double> > visits[2];
        for (unsigned run = 0; run < 2; ++run) {
            MixtureModel m;
            if (run) { m.SetModeJumps(names, exactModes(), 4., 0.5); m.DisableModeJumps(); }
            configure(m, 2, 99);
            m.SetNIterationsRun(500);
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);
            check(m.GetModeJumpStatistics("production").empty(), "statistics kept while disabled");
            visits[run] = m.visits;
        }
        check(visits[0] == visits[1], "a disabled mode-jump move changed the chain");
    }
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        const std::string scenario = argc > 1 ? argv[1] : "jump";
        check(scenario == "config" || scenario == "plain" || scenario == "jump" || scenario == "rough" || scenario == "pt"
              || scenario == "gap" || scenario == "nearest", "unknown scenario");
        BCLog::SetLogLevelScreen(BCLog::nothing);
        if (scenario == "config" || scenario == "gap") {
            check(size == 1, "the config and gap scenarios run on one rank");
            if (scenario == "config") runConfig();
            else runGap();
            std::cout << "PASS " << scenario << std::endl;
            MPI_Finalize();
            return 0;
        }
        MixtureModel m;
        if (rank) {
            std::vector<double> recv(D + 1);
            while (true) {
                MPI_Scatter(nullptr, D + 1, MPI_DOUBLE, recv.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                double value = recv[0] == 1. ? m.LogEval(std::vector<double>(recv.begin() + 1, recv.end())) : -INFINITY;
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
            MPI_Finalize();
            return 0;
        }

        const unsigned ladders = 4;
        configure(m, ladders, argc > 2 ? std::stoul(argv[2]) : 24680);
        const std::vector<double> temperatures = {1., 2., 4.};
        const std::string prefix = "mode_jump_test_";
        std::vector<Mode> library = exactModes();
        const bool rough = scenario == "rough" || scenario == "nearest";
        if (rough) {
            // Shifted and widened, rotated and widened beyond the limits, exact, a mode
            // without mass, and a dart that overlaps the tail of mode 0.
            library[0].mean = {-4.8, -5.1, 0.15};
            for (double& v : library[0].cholesky) v *= 1.3;
            library[1].cholesky = {1.6, 0., 0., 0.4, 1.0, 0., 0.6, -0.2, 1.1};
            library.push_back(Mode{"empty", {0., 0., 0.}, {0.4, 0., 0., 0., 0.4, 0., 0., 0., 0.4}});
            std::vector<double> near0 = centers[0];
            for (unsigned i = 0; i < D; ++i) near0[i] += 6. * factors[0][i * D]; // six widths along the first column
            library.push_back(Mode{"near0", near0, factors[0]});
        }
        if (scenario == "pt") {
            m.SetParallelTempering(temperatures, ladders, 1);
            m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), centers[0]));
            m.SetNIterationsPreRunFactorized(1000);
            m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 1000);
            m.SetPTDiagnosticsOutput(prefix, 1000, 0);
        }
        if (scenario != "plain")
            m.SetModeJumps(names, library, 4., scenario == "pt" ? 0.3 : 0.5);
        if (scenario == "nearest")
            m.SetModeJumpRegions(BCEngineMCMC::kModeJumpNearest);
        const unsigned run = 40000;
        m.SetNIterationsRun(run);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(m.samples == run, "wrong number of samples");

        std::ostringstream report;
        report.precision(4);
        const std::vector<double> exact = masses(1.);
        if (scenario == "plain") {
            report << "P(mode 1) " << m.fraction(1) << ", P(mode 2) " << m.fraction(2) << " (exact: " << exact[1] << ", " << exact[2] << ")";
            std::cout << scenario << ": " << report.str() << std::endl;
            check(m.fraction(0) == 1., "plain Metropolis left the starting mode: the toy does not test the move");
        } else {
            double worst = 0., worstChain = 0.;
            for (unsigned k = 0; k < K; ++k) {
                worst = std::max(worst, std::abs(m.fraction(k) - exact[k]));
                for (unsigned c = 0; c < ladders; ++c) // every cold chain, not only the pool
                    worstChain = std::max(worstChain, std::abs(m.visits[c][k] / m.samples - exact[k]));
            }
            const unsigned L = library.size();
            const unsigned slots = scenario == "pt" ? temperatures.size() : 1;
            const std::vector<BCEngineMCMC::ModeJumpCounts> stats = m.GetModeJumpStatistics("production");
            const std::vector<BCEngineMCMC::ModeOccupancyCounts> occupancy = m.GetModeOccupancy("production");
            check(stats.size() == slots * L * L && occupancy.size() == slots * (L + 2), "wrong statistics layout");
            unsigned long long attempts = 0, invalid = 0;
            for (const auto& n : stats) { attempts += n.attempts; invalid += n.invalid; }
            for (unsigned t = 0; t < slots; ++t) {
                unsigned long long total = 0;
                for (unsigned k = 0; k < L + 2; ++k) total += occupancy[t * (L + 2) + k].replica_sweeps;
                check(total == (unsigned long long)run * ladders, "occupancy does not count every replica and sweep");
            }
            double worstA = 0., worstLogRatio = 0.;
            if (!rough) {
                for (unsigned t = 0; t < slots; ++t)
                    for (unsigned i = 0; i < K; ++i)
                        for (unsigned j = 0; j < K; ++j) {
                            if (i == j) continue;
                            const BCEngineMCMC::ModeJumpCounts& n = stats[(t * K + i) * K + j];
                            check(n.attempts > 500 && !n.invalid && !n.nonfinite, "unexpected jump counts");
                            const double rate = double(n.accepted) / n.attempts;
                            worstA = std::max(worstA, std::abs(rate - exactAcceptance(i, j, temperatures[t])));
                            // The exact library makes the log ratio nearly constant: the other modes
                            // add little inside a dart.
                            const double expected = exactLogRatio(i, j, temperatures[t]);
                            worstLogRatio = std::max(worstLogRatio, std::abs(n.sum_log_ratio / n.attempts - expected));
                            check(n.max_log_ratio >= n.sum_log_ratio / n.attempts - 1e-9 && n.max_log_ratio < expected + 0.1,
                                  "maximum log ratio inconsistent with its mean");
                        }
            } else {
                check(invalid > 0, "no proposal left the limits: the rough library does not test that path");
                if (scenario == "rough")
                    check(occupancy[L + 1].replica_sweeps > 0, "no state lay in overlapping darts");
                else
                    check(occupancy[L + 1].replica_sweeps == 0, "nearest regions left a state in several darts");
                const unsigned empty = 3;
                check(occupancy[empty].replica_sweeps == 0 && occupancy[empty].accepted == 0, "a state entered the empty mode");
            }
            report << "worst |P(mode) - exact| " << worst << " (single chain: " << worstChain << ")";
            if (!rough) report << ", worst |acceptance - exact| " << worstA << ", worst |mean log ratio - exact| " << worstLogRatio;
            else {
                report << ", invalid proposals " << invalid << " of " << attempts << " (to mode:";
                for (unsigned j = 0; j < L; ++j) {
                    unsigned long long a = 0, v = 0;
                    for (unsigned i = 0; i < L; ++i) { a += stats[i * L + j].attempts; v += stats[i * L + j].invalid; }
                    report << ' ' << library[j].label << ' ' << v << '/' << a;
                }
                report << ')';
            }
            std::cout << scenario << ": " << report.str() << std::endl;
            check(worstChain < 0.05, "a cold chain has the wrong mode masses");
            check(worst < 0.025, "mode masses differ from the exact posterior");
            check(worstA < 0.04, "jump acceptance rates differ from the detailed-balance prediction");
            check(worstLogRatio < 0.05, "mean log ratios differ from the exact library value");
            // One callback per local proposal (factorized: one per parameter, replica and
            // sweep) and one per jump with a proposal.
            check(m.callbacks == (unsigned long long)run * m.GetNChains() * D + attempts,
                  "MCMCCurrentPointInterface() was not called for every mode jump");
            check(!m.GetModeJumpStatistics("prerun").empty(), "no prerun statistics");
            if (scenario == "pt") {
                check(!m.GetModeJumpStatistics("warmup").empty(), "no settling statistics");
                std::ifstream in((prefix + "pt_mode_jumps.csv").c_str()), occ((prefix + "pt_mode_occupancy.csv").c_str());
                std::string line;
                check(std::getline(in, line) && line.rfind("phase,sweeps,temperature_index,temperature,from_mode", 0) == 0
                      && line.find(",log_jacobian,mean_log_ratio,max_log_ratio") != std::string::npos,
                      "missing mode-jump CSV header");
                unsigned rows = 0;
                while (std::getline(in, line)) ++rows;
                check(rows == 3 * slots * K * (K - 1), "mode-jump CSV should list prerun, warmup and production");
                check(std::getline(occ, line) && line.rfind("phase,sweeps,temperature_index,temperature,mode,label", 0) == 0,
                      "missing occupancy CSV header");
                rows = 0;
                while (std::getline(occ, line)) ++rows;
                check(rows == 3 * slots * (K + 2), "occupancy CSV should list prerun, warmup and production");
            }
        }
        stopWorkers(size);
        std::cout << "PASS " << scenario << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return 0;
}
