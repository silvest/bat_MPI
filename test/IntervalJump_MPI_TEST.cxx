// Interval-jump ("sign-flip") moves for disjoint flat priors.
//
// Every parameter c_i has the prior [-1.5,-0.5] U [0.5,1.5] and the likelihood
//   L_i(c) = w_i(sign c) * exp(-(|c| - mu)^2 / (2 s^2)),
// a Gaussian in |c| mirrored between the two sectors with unequal weights. The sector
// integrals differ only by the weights, so P(c_i > 0) = w+ / (w+ + w-) exactly, and
// the mirror jump c -> -c is accepted with probability min(1, w_new / w_old). At
// stationarity its acceptance rate is therefore 2 min(w+, w-) / (w+ + w-); at
// temperature T the same holds with w -> w^(1/T). Comparing both the sector weights
// and the acceptance rates with these numbers checks detailed balance, not only
// stationarity of the sector occupancy.
//
// With mu = 1.3 and s = 0.05 the peaks lie 1.6 apart in the gap-free coordinate and a
// local move through |c| = 0.5 meets a density exp(-128) below the peak. A joint
// (multivariate) step crosses only if one coordinate hops 32 widths while all the
// others stay in their peaks, so plain Metropolis never leaves the starting sector;
// every chain starts with all signs negative.
//
// Scenarios: config (validation and "off means unchanged"), plain (no jumps: stuck),
// jump (single jumps), pt (jumps at every temperature, staged warmup, CSV output),
// block (two parameters coupled so that only a joint flip can change their signs;
// translate map), three (three equal-width intervals and an interval outside the limits),
// lag (one symmetric parameter, every jump accepted, thinned with an even lag: both
// signs must survive). config also covers SetPrecision() between initialized models,
// the round trip of the maps for widths that differ within the tolerance, and jump
// probability 1 (rejected); jump and pt check that every jump reaches
// MCMCCurrentPointInterface().
#include <BAT/BCModel.h>
#include <BAT/BCDisjointFlatPrior.h>
#include <BAT/BCConstantPrior.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

typedef std::vector<std::pair<double, double> > Intervals;

static void check(bool ok, const std::string& message)
{ if (!ok) throw std::runtime_error(message); }

template <class F> static bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

static const Intervals signGap = {{-1.5, -0.5}, {0.5, 1.5}};

// Weight ratios w+/w- per parameter (unequal, both directions).
static const double ratios[] = {3., 0.25, 1., 6., 0.5, 2.};

class SectorModel : public BCModel {
public:
    std::string scenario;
    unsigned D;
    double mu, sigma, kappa;
    std::vector<std::vector<double> > positive; // per slot and parameter (cold slots only)
    std::vector<double> sum;                     // per parameter, all cold samples
    std::vector<std::vector<double> > region;    // "three": per parameter and interval
    std::vector<double> pair;                    // "block": occupancy of (s0, s1) sectors
    std::vector<double> lo, hi;                  // per parameter, range of the cold samples
    unsigned long long samples = 0;
    unsigned long long callbacks = 0;            // MCMCCurrentPointInterface() calls in the main run

    explicit SectorModel(const std::string& s) : BCModel("interval_jump_test"), scenario(s), D(6), mu(1.3), sigma(0.05), kappa(0.) {
        if (scenario == "block") { D = 3; mu = 1.1; sigma = 0.15; kappa = 10.; }
        if (scenario == "three") D = 3;
        if (scenario == "lag") { D = 1; sigma = 0.01; }
        for (unsigned i = 0; i < D; ++i) {
            if (scenario == "three" && i < 2) {
                AddParameter("c" + std::to_string(i), -3., 3.);
                GetParameter(i).SetPrior(std::make_shared<BCDisjointFlatPrior>(Intervals{{-3., -2.}, {0., 1.}, {2., 3.}}));
            } else if (scenario == "three") {
                // The third interval lies outside the limits and has another width:
                // it is never a target, and it does not make the layout unsupported.
                AddParameter("c" + std::to_string(i), -1.5, 2.);
                GetParameter(i).SetPrior(std::make_shared<BCDisjointFlatPrior>(Intervals{{-1.5, -0.5}, {0.5, 1.5}, {3.5, 5.}}));
            } else {
                AddParameter("c" + std::to_string(i), -1.5, 1.5);
                GetParameter(i).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
            }
        }
    }
    double weight(unsigned i, bool plus) const {
        if (scenario == "block") {
            const double w[3][2] = {{1., 2.}, {1., 1.}, {4., 1.}}; // {w-, w+}
            return w[i][plus];
        }
        if (scenario == "lag") return 1.;
        return plus ? ratios[i % 6] : 1.;
    }
    // "three": peaks at the interval centers with weights 1:2:3.
    static unsigned interval3(double x) { return x < -1. ? 0 : (x < 1.5 ? 1 : 2); }
    double LogLikelihood(const std::vector<double>& p) override {
        double l = 0.;
        for (unsigned i = 0; i < D; ++i) {
            if (scenario == "three" && i < 2) {
                const unsigned k = interval3(p[i]);
                const double centers[] = {-2.5, 0.5, 2.5};
                l += std::log(k + 1.) - 0.5 * std::pow((p[i] - centers[k]) / 0.05, 2);
                continue;
            }
            check(std::abs(p[i]) >= 0.5 && std::abs(p[i]) <= 1.5, "likelihood evaluated outside the support");
            l += std::log(weight(i, p[i] > 0.)) - 0.5 * std::pow((std::abs(p[i]) - mu) / sigma, 2);
        }
        if (kappa && (p[0] > 0.) != (p[1] > 0.)) l -= kappa;
        return l;
    }
    void MCMCUserIterationInterface() override {
        const unsigned n = GetNColdChains();
        if (positive.empty()) {
            positive.assign(n, std::vector<double>(D, 0.));
            sum.assign(D, 0.);
            region.assign(D, std::vector<double>(3, 0.));
            pair.assign(4, 0.);
            lo.assign(D, INFINITY);
            hi.assign(D, -INFINITY);
        }
        for (unsigned c = 0; c < n; ++c) {
            const std::vector<double>& x = fMCMCStates[c].parameters;
            for (unsigned i = 0; i < D; ++i) {
                positive[c][i] += x[i] > 0.;
                sum[i] += x[i];
                lo[i] = std::min(lo[i], x[i]);
                hi[i] = std::max(hi[i], x[i]);
                if (scenario == "three") {
                    check(x[i] <= GetParameter(i).GetUpperLimit(), "sample outside the limits");
                    region[i][i < 2 ? interval3(x[i]) : (x[i] > 0.)] += 1.;
                }
            }
            if (scenario == "block") pair[2 * (x[0] > 0.) + (x[1] > 0.)] += 1.;
        }
        ++samples;
    }
    void MCMCCurrentPointInterface(const std::vector<double>&, int, bool) override {
        if (GetPhase() == kMainRun) ++callbacks;
    }
    double positiveFraction(unsigned i) const {
        double p = 0.;
        for (const auto& chain : positive) p += chain[i];
        return p / (positive.size() * samples);
    }
};

static double mirrorAcceptance(double ratio, double T)
{
    const double a = std::pow(ratio, 1. / T), b = 1.;
    return 2. * std::min(a, b) / (a + b);
}

static void stopWorkers(int size, unsigned D)
{
    if (size < 2) return;
    std::vector<double> stop((D + 1) * size, 0.), dummy(D + 1);
    for (int p = 1; p < size; ++p) stop[(D + 1) * p] = -1.;
    MPI_Scatter(stop.data(), D + 1, MPI_DOUBLE, dummy.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

static void configure(SectorModel& m, unsigned chains, unsigned seed)
{
    m.SetNChains(chains);
    m.SetRandomSeed(seed);
    m.SetProposeMultivariate(false);
    m.SetProposalFunctionDof(0.);
    m.SetNIterationsPreRunMin(2000);
    m.SetNIterationsPreRunMax(4000);
    m.SetNIterationsPreRunCheck(500);
    m.SetNIterationsPreRunFactorized(0);
}

static void startNegative(SectorModel& m)
{
    std::vector<double> x0(m.D, -1.);
    for (unsigned i = 0; i < m.D; ++i) x0[i] = -m.mu;
    if (m.scenario == "three") x0[0] = x0[1] = -2.5;
    m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), x0));
}

static void runConfig()
{
    // Unsupported layouts and arguments are rejected when the move is configured.
    {
        SectorModel m("plain");
        m.GetParameter(2).SetPrior(std::make_shared<BCDisjointFlatPrior>(Intervals{{-1., -0.5}, {0.5, 1.5}}));
        check(throws([&] { m.SetIntervalJumps(true); }), "unequal widths were accepted");
        check(!m.GetIntervalJumps(), "a rejected configuration enabled the move");
        m.SetIntervalJumps(false); // disabling never needs a supported layout
    }
    {
        SectorModel m("plain");
        check(throws([&] { m.SetIntervalJumps(true, 0.); }), "probability 0 was accepted");
        check(throws([&] { m.SetIntervalJumps(true, 1.5); }), "probability > 1 was accepted");
        // Probability 1 would make the sector alternate deterministically where every
        // jump is accepted, which an even lag would alias; see the lag scenario.
        check(throws([&] { m.SetIntervalJumps(true, 1.); }), "probability 1 was accepted");
        check(throws([&] { m.SetIntervalJumps(true, NAN); }), "NaN probability was accepted");
        check(throws([&] { m.SetIntervalJumps(true, 0.1, 0); }), "empty blocks were accepted");
        m.SetIntervalJumps(true, 0.9, 3, BCEngineMCMC::kIntervalJumpTranslate);
        check(m.GetIntervalJumps() && m.GetIntervalJumpProbability() == 0.9 && m.GetIntervalJumpMaxBlock() == 3
              && m.GetIntervalJumpMap() == BCEngineMCMC::kIntervalJumpTranslate, "configuration not stored");
    }
    {
        // No eligible parameter: plain flat priors, a fixed parameter, one interval within the limits.
        SectorModel m("plain");
        for (unsigned i = 0; i < m.D; ++i) m.GetParameter(i).SetPrior(std::make_shared<BCConstantPrior>());
        m.GetParameter(0).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
        m.GetParameter(0).Fix(1.);
        m.GetParameter(1).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
        m.GetParameter(1).SetLimits(0., 1.5);
        check(throws([&] { m.SetIntervalJumps(true); }), "a model without eligible parameters was accepted");
    }
    {
        // A prior changed after configuration is checked again at initialization.
        SectorModel m("plain");
        configure(m, 2, 7);
        m.SetIntervalJumps(true);
        m.GetParameter(3).SetPrior(std::make_shared<BCDisjointFlatPrior>(Intervals{{-1.5, -0.5}, {0.5, 1.}}));
        m.SetNIterationsRun(10);
        check(throws([&] { m.MarginalizeAll(BCIntegrate::kMargMetropolis); }), "unsupported prior accepted at initialization");
    }
    {
        // Eligibility: the interval outside the limits (another width) is ignored.
        SectorModel m("three");
        m.SetIntervalJumps(true);
        configure(m, 2, 7);
        m.SetNIterationsRun(10);
        startNegative(m);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(m.GetIntervalJumpParameters() == std::vector<unsigned>({0, 1, 2}), "wrong eligible parameters");
    }
    {
        // Widths that differ just inside the tolerance: both directions map over the
        // common width, so a jump followed by the reverse jump returns to the start.
        // (Mapping by each interval's own end would shift interior points by the width
        // difference: 0.25 -> 2.75 -> 0.2500000005.)
        const std::pair<double, double> A(0., 1.), B(2., 3.0000000005);
        for (BCEngineMCMC::IntervalJumpMap map : {BCEngineMCMC::kIntervalJumpMirror, BCEngineMCMC::kIntervalJumpTranslate})
            for (unsigned s = 0; s <= 1000; ++s) {
                const double x = s / 1000.;
                const double y = BCEngineMCMC::IntervalJumpTarget(x, A, B, 1., map);
                check(std::isfinite(y) && y >= 2. && y <= 3., "jump target outside the common width");
                const double back = BCEngineMCMC::IntervalJumpTarget(y, B, A, 1., map);
                check(std::isfinite(back) && std::abs(back - x) <= 1e-15, "a jump and its reverse do not return to the start");
            }
        check(std::abs(BCEngineMCMC::IntervalJumpTarget(0.25, A, B, 1., BCEngineMCMC::kIntervalJumpMirror) - 2.75) <= 1e-15
              && std::abs(BCEngineMCMC::IntervalJumpTarget(2.75, B, A, 1., BCEngineMCMC::kIntervalJumpMirror) - 0.25) <= 1e-15,
              "wrong mirror image");
        // Points beyond the common width have no partner and are never moved.
        check(std::isnan(BCEngineMCMC::IntervalJumpTarget(3.0000000003, B, A, 1., BCEngineMCMC::kIntervalJumpMirror))
              && std::isnan(BCEngineMCMC::IntervalJumpTarget(3.0000000003, B, A, 1., BCEngineMCMC::kIntervalJumpTranslate)),
              "a point beyond the common width was moved");
        SectorModel m("plain");
        m.GetParameter(0).SetLimits(0., 3.0000000005);
        m.GetParameter(0).SetPrior(std::make_shared<BCDisjointFlatPrior>(Intervals{A, B}));
        m.SetIntervalJumps(true); // within the tolerance: accepted
    }
    {
        // SetPrecision() copies the settings, not the source's eligible parameters: a
        // destination that keeps sampling without a new initialization must never move
        // its own fixed parameter.
        SectorModel source("plain"), destination("plain");
        source.GetParameter(0).Fix(-1.3);
        destination.GetParameter(1).Fix(-1.3);
        for (SectorModel* m : {&source, &destination}) {
            m->SetIntervalJumps(true, 0.9);
            configure(*m, 2, 11);
            m->SetNIterationsRun(200);
            startNegative(*m);
            m->MarginalizeAll(BCIntegrate::kMargMetropolis);
        }
        check(destination.lo[1] == -1.3 && destination.hi[1] == -1.3, "a fixed parameter moved");
        destination.SetPrecision(source);
        check(destination.GetIntervalJumpParameters() == std::vector<unsigned>({0, 2, 3, 4, 5}),
              "SetPrecision kept the eligible parameters of the source");
        destination.Metropolis(); // continues without MCMC initialization
        const std::vector<BCEngineMCMC::IntervalJumpCounts> stats = destination.GetIntervalJumpStatistics("production");
        check(!stats.empty() && stats[0].attempts > 0 && !stats[1].attempts, "no jumps after SetPrecision, or jumps of a fixed parameter");
        check(destination.lo[1] == -1.3 && destination.hi[1] == -1.3, "SetPrecision let interval jumps move a fixed parameter");
    }
    {
        // Off by default, and switching it off again restores the original chain exactly.
        std::vector<double> sums[2];
        for (unsigned run = 0; run < 2; ++run) {
            SectorModel m("plain");
            if (run) { m.SetIntervalJumps(true, 0.5, 2); m.SetIntervalJumps(false); }
            configure(m, 2, 99);
            m.SetNIterationsRun(500);
            startNegative(m);
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);
            check(m.GetIntervalJumpStatistics("production").empty(), "statistics kept while disabled");
            sums[run] = m.sum;
        }
        check(sums[0] == sums[1], "a disabled interval-jump move changed the chain");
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
        check(scenario == "config" || scenario == "plain" || scenario == "jump" || scenario == "pt"
              || scenario == "block" || scenario == "three" || scenario == "lag", "unknown scenario");
        BCLog::SetLogLevelScreen(BCLog::nothing);
        if (scenario == "config") {
            check(size == 1, "the config scenario runs on one rank");
            runConfig();
            std::cout << "PASS config" << std::endl;
            MPI_Finalize();
            return 0;
        }
        SectorModel m(scenario);
        if (rank) {
            std::vector<double> recv(m.D + 1);
            while (true) {
                MPI_Scatter(nullptr, m.D + 1, MPI_DOUBLE, recv.data(), m.D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                double value = recv[0] == 1. ? m.LogEval(std::vector<double>(recv.begin() + 1, recv.end())) : -INFINITY;
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
            MPI_Finalize();
            return 0;
        }

        const unsigned ladders = 4;
        // An optional second argument changes the seed (to check the tolerances).
        configure(m, ladders, argc > 2 ? std::stoul(argv[2]) : 13579);
        // plain and jump use the same joint kernel, so they differ only by the jumps. A
        // joint step crosses sectors only if every coordinate lands in a peak at once,
        // as in a real many-parameter fit; 1D steps in the gap-free coordinate can hop
        // straight from one narrow peak to the other early in the prerun.
        if (scenario != "block") m.SetProposeMultivariate(true);
        const std::vector<double> temperatures = {1., 2., 4.};
        const std::string prefix = "interval_jump_test_";
        if (scenario == "pt") {
            m.SetParallelTempering(temperatures, ladders, 1);
            m.SetProposeMultivariate(true);
            m.SetNIterationsPreRunFactorized(1000);
            m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 1000);
            m.SetPTDiagnosticsOutput(prefix, 1000, 0);
        }
        if (scenario == "jump")
            m.SetIntervalJumps(true, 0.5);
        else if (scenario == "pt")
            m.SetIntervalJumps(true, 0.2);
        else if (scenario == "block")
            m.SetIntervalJumps(true, 0.5, 2, BCEngineMCMC::kIntervalJumpTranslate);
        else if (scenario == "three")
            m.SetIntervalJumps(true, 0.3);
        else if (scenario == "lag") {
            // Nearly every sweep flips the sign, and every flip is accepted.
            m.SetIntervalJumps(true, 0.95);
            m.SetNLag(2);
        }
        const unsigned run = scenario == "block" ? 20000 : 40000;
        const unsigned lag = scenario == "lag" ? 2 : 1;
        m.SetNIterationsRun(run);
        startNegative(m);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(m.samples == run / lag, "wrong number of samples");

        std::ostringstream report;
        report.precision(4);
        if (scenario == "plain") {
            // Without jumps no chain leaves the all-negative sector.
            double most = 0.;
            for (unsigned i = 0; i < m.D; ++i) most = std::max(most, m.positiveFraction(i));
            report << "largest P(c>0) " << most << " (exact: 0.2 to 0.86)";
            std::cout << scenario << ": " << report.str() << std::endl;
            check(most < 0.001, "plain Metropolis crossed a deep gap: the toy does not test the move");
        } else if (scenario == "jump" || scenario == "pt") {
            double worstP = 0., worstA = 0., worstChain = 0.;
            for (unsigned i = 0; i < m.D; ++i) {
                const double exact = ratios[i] / (1. + ratios[i]);
                worstP = std::max(worstP, std::abs(m.positiveFraction(i) - exact));
                for (unsigned c = 0; c < ladders; ++c) // every cold chain, not only the pool
                    worstChain = std::max(worstChain, std::abs(m.positive[c][i] / m.samples - exact));
            }
            const std::vector<BCEngineMCMC::IntervalJumpCounts> stats = m.GetIntervalJumpStatistics("production");
            const unsigned slots = scenario == "pt" ? temperatures.size() : 1;
            check(stats.size() == slots * m.D, "wrong statistics layout");
            for (unsigned t = 0; t < slots; ++t)
                for (unsigned i = 0; i < m.D; ++i) {
                    const BCEngineMCMC::IntervalJumpCounts& n = stats[t * m.D + i];
                    check(n.attempts > 1000 && !n.invalid && !n.nonfinite && !n.block_attempts, "unexpected jump counts");
                    const double rate = double(n.accepted) / n.attempts;
                    worstA = std::max(worstA, std::abs(rate - mirrorAcceptance(ratios[i], temperatures[t])));
                }
            report << "worst |P(c>0) - exact| " << worstP << " (single chain: " << worstChain
                   << "), worst |acceptance - exact| " << worstA;
            std::cout << scenario << ": " << report.str() << std::endl;
            check(worstChain < 0.06, "a cold chain has the wrong sector weights");
            check(worstP < 0.03, "sector weights differ from the exact posterior");
            check(worstA < 0.04, "jump acceptance rates differ from the detailed-balance prediction");
            // One callback per local proposal (joint steps: one per replica and sweep)
            // and one per attempted jump (single-parameter jumps here).
            unsigned long long jumps = 0;
            for (const BCEngineMCMC::IntervalJumpCounts& n : stats) jumps += n.attempts;
            check(m.callbacks == (unsigned long long)run * m.GetNChains() + jumps,
                  "MCMCCurrentPointInterface() was not called for every interval jump");
            check(!m.GetIntervalJumpStatistics("prerun").empty(), "no prerun statistics");
            if (scenario == "pt") {
                check(!m.GetIntervalJumpStatistics("warmup").empty(), "no settling statistics");
                std::ifstream in((prefix + "pt_interval_jumps.csv").c_str());
                std::string line;
                check(std::getline(in, line) && line.rfind("phase,sweeps,parameter_index,parameter,temperature_index", 0) == 0,
                      "missing interval-jump CSV header");
                unsigned rows = 0;
                while (std::getline(in, line)) ++rows;
                check(rows == 3 * slots * m.D, "interval-jump CSV should list prerun, warmup and production");
            }
        } else if (scenario == "block") {
            // P(s0, s1) ~ w0(s0) w1(s1) exp(-kappa [s0 != s1]); the sector integrals are equal.
            double z = 0., exact[4];
            for (unsigned k = 0; k < 4; ++k) {
                const bool s0 = k / 2, s1 = k % 2;
                exact[k] = m.weight(0, s0) * m.weight(1, s1) * std::exp(s0 != s1 ? -m.kappa : 0.);
                z += exact[k];
            }
            double worst = 0.;
            const double total = double(m.samples) * ladders;
            for (unsigned k = 0; k < 4; ++k) worst = std::max(worst, std::abs(m.pair[k] / total - exact[k] / z));
            const double exact2 = m.weight(2, true) / (m.weight(2, true) + m.weight(2, false));
            worst = std::max(worst, std::abs(m.positiveFraction(2) - exact2));
            const std::vector<BCEngineMCMC::IntervalJumpCounts> stats = m.GetIntervalJumpStatistics("production");
            const BCEngineMCMC::IntervalJumpCounts& n0 = stats[0];
            const unsigned long long single = n0.accepted - n0.block_accepted;
            report << "worst |P(sectors) - exact| " << worst << ", c0 jumps accepted: " << n0.block_accepted
                   << " in blocks, " << single << " alone";
            std::cout << scenario << ": " << report.str() << std::endl;
            check(worst < 0.03, "coupled sector weights differ from the exact posterior");
            check(n0.block_accepted > 500 && single < 0.01 * n0.block_accepted, "joint flips did not carry the sector changes");
        } else if (scenario == "lag") {
            // Thinning with an even lag must keep both signs in equal shares.
            double worstChain = 0.;
            for (unsigned c = 0; c < ladders; ++c)
                worstChain = std::max(worstChain, std::abs(m.positive[c][0] / m.samples - 0.5));
            const std::vector<BCEngineMCMC::IntervalJumpCounts> stats = m.GetIntervalJumpStatistics("production");
            const BCEngineMCMC::IntervalJumpCounts& n = stats.at(0);
            const double rate = double(n.accepted) / n.attempts;
            report << "P(c>0) " << m.positiveFraction(0) << " (single chain off by up to " << worstChain
                   << "), jump acceptance " << rate;
            std::cout << scenario << ": " << report.str() << std::endl;
            check(rate > 0.999, "symmetric jumps should always be accepted: the toy does not test the lag");
            check(std::abs(m.positiveFraction(0) - 0.5) < 0.03 && worstChain < 0.06, "thinning kept the wrong sign shares");
        } else if (scenario == "three") {
            double worst = 0.;
            const double total = double(m.samples) * ladders;
            for (unsigned i = 0; i < 2; ++i)
                for (unsigned k = 0; k < 3; ++k) worst = std::max(worst, std::abs(m.region[i][k] / total - (k + 1.) / 6.));
            worst = std::max(worst, std::abs(m.positiveFraction(2) - ratios[2] / (1. + ratios[2])));
            report << "worst |P(interval) - exact| " << worst;
            std::cout << scenario << ": " << report.str() << std::endl;
            check(worst < 0.03, "three-interval weights differ from the exact posterior");
        }
        stopWorkers(size, m.D);
        std::cout << "PASS " << scenario << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return 0;
}
