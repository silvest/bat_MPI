// Gap filling for parallel tempering (SetPTGapFill).
//
// x has the prior [-1.5,-0.5] U [0.5,1.5], y is flat on [-5,5], and
//   log L = -(y - f(x))^2 / (2 s^2) + [x > 0] log 3,   f(x) = clamp(4x, -2, 2),  s = 0.05,
// so y sits at -2 for negative x and at +2 for positive x: the two sectors meet only
// through the gap, along the valley y = 4x. BAT proposes x in its gap-free coordinate,
// where -0.5 and +0.5 are neighbours, but there y would have to move by 4 = 80 s at the
// same time: without gap filling no replica crosses, not even at T = 30. With gap
// filling the hot replicas walk through the gap, as a coefficient that vanishes can
// let other parameters rearrange.
//
// Exact answers. The y-integral of the likelihood does not depend on x (the limits cut
// less than 1e-20 of it), so at temperature T and gap weight w the marginal of x is
// flat on each interval and on each half of the gap, with relative weights
//   1 (x < -0.5),  w (-0.5 < x < 0),  w a (0 < x < 0.5),  a (x > 0.5),   a = 3^(1/T).
// Hence P(x > 0) = a / (1 + a) and P(x in the gap) = (w/2) / (1 + w/2) at every
// temperature index, whatever the temperatures. The second number checks the exchange
// weights: without the gap factor in the swap ratio, states would carry the hot gap
// occupancy down the ladder. The cold chains must find P(x > 0) = 3/4 without ever
// entering the gap.
//
// z has the same disjoint prior and the likelihood -(|z| - 1)^2 / (2 0.2^2). It is not
// in the filled list, so it must never be inside its gap, at any temperature.
//
// Every production sweep also checks that each replica's cached log prior is
// log p(fold(x)) + n(x) log w_t, its cached likelihood is L(x), and that the engine's
// gap statistics match the replicas. On rank 0, every prior call for a folded point
// checks that the engine selected the replica the point came from (GetCurrentChain()).
//
// Scenarios: config (validation, folding, SetPrecision before and after sampling started,
// off means unchanged), plain (PT without gap filling: stuck), fill (factorized proposals,
// 3 MPI ranks), fillmv (multivariate, staged warmup, temperature adaptation, reseeding,
// 3 MPI ranks), jumps (with interval jumps), cache (a saved proposal with a hot replica
// inside a gap, loaded with and without gap filling), adapt (temperature adaptation
// estimates the exchange rejection with the gap weights).
// Optional arguments: scenario, seed, production sweeps.
#include <BAT/BCModel.h>
#include <BAT/BCDisjointFlatPrior.h>
#include <BAT/BCConstantPrior.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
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

template <class E = std::invalid_argument, class F> static bool throws(F f)
{
    try { f(); } catch (const E&) { return true; }
    return false;
}

static const Intervals signGap = {{-1.5, -0.5}, {0.5, 1.5}};
static const std::vector<double> temperatures = {1., 3., 10., 30.};
static const std::vector<double> weights = {0., 0.05, 0.3, 1.};
static const unsigned ladders = 4;
static const double s = 0.05;

static bool inGap(double v) { return std::abs(v) < 0.5; }

class GapModel : public BCModel {
public:
    std::vector<double> w;                         // gap weights used for the checks (empty: off)
    std::vector<unsigned long long> positive, gap; // per temperature index, production
    unsigned long long samples = 0, gapCalls = 0;
    bool chainCheck = false;                       // rank 0: check the replica of folded prior calls
    unsigned long long foldedCalls = 0, wrongChain = 0;
    std::vector<double> sum;                       // per parameter, all replicas: off-means-unchanged check

    GapModel() : BCModel("gap_fill_test") {
        AddParameter("x", -1.5, 1.5);
        GetParameter(0).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
        AddParameter("y", -5., 5.);
        GetParameter(1).SetPrior(std::make_shared<BCConstantPrior>());
        AddParameter("z", -1.5, 1.5);
        GetParameter(2).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
    }
    static double f(double x) { return std::max(-2., std::min(2., 4. * x)); }
    double LogLikelihood(const std::vector<double>& p) override {
        check(!inGap(p[2]), "likelihood evaluated with z inside its gap");
        return -0.5 * std::pow((p[1] - f(p[0])) / s, 2) + (p[0] > 0. ? std::log(3.) : 0.)
               - 0.5 * std::pow((std::abs(p[2]) - 1.) / 0.2, 2);
    }
    // A prior that depends on the replica must see the right one. The engine calls the
    // prior for a folded point (x moved from inside its gap to an edge) when it decides
    // whether to evaluate a proposal and when it splits the result. Neither folding nor
    // interval jumps change y, and a local move either keeps it or draws a new value:
    // a folded point whose y is that of another replica's state, but not of the
    // selected one, was built from that other replica.
    double LogAPrioriProbability(const std::vector<double>& p) override {
        if (chainCheck && std::abs(p[0]) == 0.5) {
            ++foldedCalls;
            if (GetChainState(GetCurrentChain()).parameters[1] != p[1])
                for (unsigned c = 0; c < GetNChains(); ++c)
                    if (GetChainState(c).parameters[1] == p[1]) { ++wrongChain; break; }
        }
        return BCModel::LogAPrioriProbability(p);
    }
    double LogLikelihoodForGapFill(const std::vector<double>& p) override {
        check(inGap(p[0]), "likelihood-only evaluation outside a filled gap");
        ++gapCalls;
        return BCModel::LogLikelihoodForGapFill(p);
    }
    void MCMCUserIterationInterface() override {
        const bool checking = chainCheck;
        chainCheck = false; // the checks below call the prior for every replica
        const unsigned n = GetNColdChains(), slots = GetNChains() / n;
        if (positive.empty()) {
            positive.assign(slots, 0);
            gap.assign(slots, 0);
            sum.assign(GetNParameters(), 0.);
        }
        for (unsigned c = 0; c < GetNChains(); ++c) {
            const ChainState& state = fMCMCStates[c];
            const std::vector<double>& x = state.parameters;
            const unsigned t = c / n;
            check(!inGap(x[2]), "an unfilled parameter entered its gap");
            check(t > 0 || !inGap(x[0]), "a cold replica entered the gap");
            check(!w.empty() || !inGap(x[0]), "a replica entered the gap without gap filling");
            positive[t] += x[0] > 0.;
            gap[t] += inGap(x[0]);
            for (unsigned i = 0; i < x.size(); ++i) sum[i] += x[i];
            // Cached values: prior of the folded point plus n log w, and the likelihood.
            std::vector<double> folded;
            const unsigned k = CountGapCoordinates(x, &folded);
            check(k == unsigned(inGap(x[0])), "wrong count of gap coordinates");
            const double prior = LogAPrioriProbability(folded) + (k ? k * std::log(w.at(t)) : 0.);
            check(std::abs(state.log_prior - prior) < 1e-9, "cached log prior is not log p(fold(x)) + n log w");
            check(std::abs(state.log_likelihood - LogLikelihood(x)) < 1e-9, "cached log-likelihood is stale");
            check(std::abs(state.log_probability - state.log_prior - state.log_likelihood) < 1e-9,
                  "cached posterior is not prior + likelihood");
        }
        ++samples;
        chainCheck = checking;
    }
    double fraction(const std::vector<unsigned long long>& count, unsigned t) const {
        return double(count[t]) / (samples * GetNColdChains());
    }
};

static void stopWorkers(int size)
{
    if (size < 2) return;
    const unsigned D = 3;
    std::vector<double> stop((D + 1) * size, 0.), dummy(D + 1);
    for (int p = 1; p < size; ++p) stop[(D + 1) * p] = -1.;
    MPI_Scatter(stop.data(), D + 1, MPI_DOUBLE, dummy.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

static void configure(GapModel& m, unsigned seed, bool multivariate)
{
    m.SetNChains(ladders);
    m.SetRandomSeed(seed);
    m.SetProposeMultivariate(multivariate);
    m.SetProposalFunctionDof(0.);
    m.SetNIterationsPreRunMin(2000);
    m.SetNIterationsPreRunMax(4000);
    m.SetNIterationsPreRunCheck(500);
    m.SetNIterationsPreRunFactorized(multivariate ? 1000 : 0);
    m.SetParallelTempering(temperatures, ladders, 1);
}

static void startNegative(GapModel& m)
{
    m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), {-1., -2., -1.}));
}

// x has the sign-gap prior and log L = -x^2 / (2 0.05^2), peaked inside the gap: replicas
// with gap weight > 0 stay inside it (leaving it costs L^(1/T) ~ e^-25 at T = 2), and the
// cold chains sit next to its edges.
class PeakModel : public BCModel {
public:
    PeakModel() : BCModel("gap_fill_peak_test") {
        AddParameter("x", -1.5, 1.5);
        GetParameter(0).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
    }
    double LogLikelihood(const std::vector<double>& p) override { return -0.5 * std::pow(p[0] / s, 2); }
    void MCMCUserIterationInterface() override { checkStates(); }
    // Cold replicas outside the gap, and cached priors log p(fold(x)) + n(x) log w_t.
    void checkStates() {
        const std::vector<double>& w = GetPTGapFillWeights();
        for (unsigned c = 0; c < GetNChains(); ++c) {
            const ChainState& state = GetChainState(c);
            const unsigned t = c / GetNColdChains();
            check(t > 0 || !inGap(state.parameters[0]), "a cold replica entered the gap");
            std::vector<double> folded;
            const unsigned k = CountGapCoordinates(state.parameters, &folded);
            const double prior = LogAPrioriProbability(folded) + (k ? k * std::log(w.at(t)) : 0.);
            check(std::abs(state.log_prior - prior) < 1e-9, "cached log prior is not log p(fold(x)) + n log w");
        }
    }
};

// a fixed at 0 on [-1, 1] and x with the sign-gap prior; flat likelihood.
class FlatModel : public BCModel {
public:
    FlatModel() : BCModel("gap_fill_flat_test") {
        AddParameter("a", -1., 1.);
        GetParameter(0).SetPrior(std::make_shared<BCConstantPrior>());
        GetParameter(0).Fix(0.);
        AddParameter("x", -1.5, 1.5);
        GetParameter(1).SetPrior(std::make_shared<BCDisjointFlatPrior>(signGap));
    }
    double LogLikelihood(const std::vector<double>&) override { return 0.; }
};

// FlatModel exposing its joint proposal transform.
class TransformModel : public FlatModel {
public:
    std::vector<TMatrixD> transform() const { return fMultivariateProposalFunctionCholeskyDecomposition; }
};

static bool identical(const std::vector<TMatrixD>& a, const std::vector<TMatrixD>& b)
{
    if (a.size() != b.size()) return false;
    for (unsigned c = 0; c < a.size(); ++c) {
        if (a[c].GetNrows() != b[c].GetNrows() || a[c].GetNcols() != b[c].GetNcols()) return false;
        for (int i = 0; i < a[c].GetNrows(); ++i)
            for (int j = 0; j < a[c].GetNcols(); ++j)
                if (a[c][i][j] != b[c][i][j]) return false;
    }
    return true;
}

// The adaptation counts of a saved proposal: covariance updates (header), then factorized
// and joint smooth-scale updates (ADAPTATION line, when written).
static std::vector<unsigned long long> savedUpdates(const std::string& file)
{
    std::ifstream in(file.c_str());
    std::string magic, word;
    unsigned version = 0, n = 0, d = 0, chains = 0, multivariate = 0;
    double dof = 0.;
    std::vector<unsigned long long> counts(3, 0);
    check(static_cast<bool>(in >> magic >> version >> n >> d >> chains >> multivariate >> dof >> counts[0]),
          "unreadable proposal header");
    while (in >> word)
        if (word == "ADAPTATION") { in >> counts[1] >> counts[2]; break; }
    return counts;
}

// What a refused SetPrecision must leave alone: states, cached densities, ladder, replica
// identities and settings.
static std::vector<std::vector<double> > snapshot(const BCEngineMCMC& m)
{
    std::vector<std::vector<double> > s;
    for (unsigned c = 0; c < m.GetNChains(); ++c) {
        const BCEngineMCMC::ChainState& state = m.GetChainState(c);
        std::vector<double> v = state.parameters;
        v.insert(v.end(), {state.log_prior, state.log_likelihood, state.log_probability});
        s.push_back(v);
    }
    s.push_back(m.GetTemperatures());
    s.push_back(m.GetPTGapFillWeights());
    s.push_back(std::vector<double>(m.GetReplicaIDs().begin(), m.GetReplicaIDs().end()));
    s.push_back({double(m.GetNChains()), double(m.GetNIterationsRun()), double(m.GetPTGapFillParameters().size())});
    return s;
}

// SetPrecision's refusal for a running engine: std::logic_error, not a rejected setting.
template <class F> static bool refuses(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return false; } catch (const std::logic_error&) { return true; }
    return false;
}

static void runConfig()
{
    {
        GapModel m;
        check(!m.GetPTGapFill() && m.GetPTGapFillWeights().empty(), "gap filling is on by default");
        check(throws([&] { m.SetPTGapFill({0.1, 1.}); }), "positive cold weight accepted");
        check(throws([&] { m.SetPTGapFill({0., -0.1}); }), "negative weight accepted");
        check(throws([&] { m.SetPTGapFill({0., 1.5}); }), "weight above 1 accepted");
        check(throws([&] { m.SetPTGapFill({0., NAN}); }), "NaN weight accepted");
        check(throws([&] { m.SetPTGapFill({0., 0.5, 0.2}); }), "decreasing weights accepted");
        check(throws([&] { m.SetPTGapFill({0., 0.}); }), "all-zero weights accepted");
        check(throws([&] { m.SetPTGapFill({}, {"x"}); }), "parameters without weights accepted");
        check(throws([&] { m.SetPTGapFill({0., 1.}, {"w"}); }), "unknown parameter accepted");
        check(throws([&] { m.SetPTGapFill({0., 1.}, {"x", "x"}); }), "duplicate parameter accepted");
        check(throws([&] { m.SetPTGapFill({0., 1.}, {"y"}); }), "parameter without disjoint prior accepted");
        check(!m.GetPTGapFill(), "a rejected configuration enabled gap filling");
        m.SetPTGapFill({0., 0.5, 1.});
        check(m.GetPTGapFillParameters() == std::vector<unsigned>({0, 2}), "empty list must fill every eligible parameter");
        m.SetPTGapFill({0., 0.5, 1.}, {"z"});
        check(m.GetPTGapFillParameters() == std::vector<unsigned>({2}), "wrong filled parameters");
        check(throws([&] { m.SetPTGapFill({0., 1.}, {"w"}); }) && m.GetPTGapFillParameters() == std::vector<unsigned>({2})
              && m.GetPTGapFillWeights().size() == 3, "a rejected configuration changed the previous one");
        // Counting and folding: nearest edge, ties to the lower one; only filled parameters.
        m.SetPTGapFill({0., 1.}, {"x"});
        std::vector<double> folded;
        check(m.CountGapCoordinates({0.1, 0.3, 0.2}, &folded) == 1 && folded == std::vector<double>({0.5, 0.3, 0.2}),
              "wrong fold towards the upper edge");
        check(m.CountGapCoordinates({-0.2, 0., 1.}, &folded) == 1 && folded[0] == -0.5, "wrong fold towards the lower edge");
        check(m.CountGapCoordinates({0., 0., 1.}, &folded) == 1 && folded[0] == -0.5, "a tie must fold to the lower edge");
        check(m.CountGapCoordinates({0.5, 0., 0.}) == 0 && m.CountGapCoordinates({-0.5, 0., 0.}) == 0,
              "interval edges are not inside the gap");
        m.GetParameter(2).Fix(1.);
        check(throws([&] { m.SetPTGapFill({0., 1.}, {"z"}); }), "fixed parameter accepted");
        m.SetPTGapFill({0., 1.});
        check(m.GetPTGapFillParameters() == std::vector<unsigned>({0}), "a fixed parameter was filled");
    }
    {
        // Checked again at initialization: PT, and one weight per temperature.
        GapModel m;
        m.SetNChains(2);
        m.SetPTGapFill({0., 1.});
        m.SetNIterationsRun(10);
        startNegative(m);
        check(throws([&] { m.MarginalizeAll(BCIntegrate::kMargMetropolis); }), "gap filling without PT accepted");
        GapModel n;
        configure(n, 3, false);
        n.SetPTGapFill({0., 1.});
        n.SetNIterationsRun(10);
        startNegative(n);
        check(throws([&] { n.MarginalizeAll(BCIntegrate::kMargMetropolis); }), "wrong number of weights accepted");
        GapModel p;
        configure(p, 3, false);
        p.SetPTGapFill(weights, {"z"});
        p.GetParameter(2).SetPrior(std::make_shared<BCConstantPrior>()); // changed after configuration
        p.SetNIterationsRun(10);
        startNegative(p);
        check(throws([&] { p.MarginalizeAll(BCIntegrate::kMargMetropolis); }), "unsupported prior accepted at initialization");
    }
    {
        // SetPrecision copies the weights and requested names, and finds the filled
        // parameters again among the destination's own priors.
        GapModel source, destination;
        source.SetPTGapFill(weights);
        destination.GetParameter(2).Fix(-1.);
        destination.SetPrecision(source);
        check(destination.GetPTGapFillWeights() == weights && destination.GetPTGapFillParameters() == std::vector<unsigned>({0}),
              "SetPrecision did not rebuild the filled parameters");
    }
    {
        // Once sampling has started, Metropolis() continues from the current states and
        // their cached priors: SetPrecision must not change the gap filling (a hot state
        // left inside the gap could swap into a cold chain), and must leave the engine
        // untouched when it refuses. Unchanged gap filling is copied, and the continued
        // run keeps every cold point inside the support (checked every sweep).
        GapModel destination, off, same, other;
        configure(destination, 1234, false);
        destination.SetPTGapFill(weights, {"x"});
        destination.w = weights;
        destination.SetNIterationsRun(200);
        startNegative(destination);
        destination.MarginalizeAll(BCIntegrate::kMargMetropolis);
        configure(off, 1235, false);
        off.SetNIterationsRun(300);
        configure(other, 1236, false);
        other.SetPTGapFill(weights, {"z"});
        other.SetNIterationsRun(300);
        configure(same, 1237, false);
        same.SetPTGapFill(weights, {"x"});
        same.SetNIterationsRun(300);
        const std::vector<std::vector<double> > before = snapshot(destination);
        check(refuses([&] { destination.SetPrecision(off); }),
              "SetPrecision switched gap filling off on a running engine");
        check(refuses([&] { destination.SetPrecision(other); }),
              "SetPrecision changed the filled parameters of a running engine");
        check(snapshot(destination) == before && destination.GetNIterationsRun() == 200,
              "a refused SetPrecision changed the engine");
        destination.SetPrecision(same);
        check(destination.GetNIterationsRun() == 300, "SetPrecision with unchanged gap filling was not applied");
        const unsigned long long samples = destination.samples;
        destination.Metropolis();
        check(destination.samples == samples + 300, "the continued run did not sample");
        // An engine that has not started yet takes any valid settings.
        GapModel fresh;
        configure(fresh, 1238, false);
        fresh.SetPTGapFill(weights, {"x"});
        fresh.SetPrecision(off);
        check(!fresh.GetPTGapFill(), "SetPrecision did not switch gap filling off before initialization");
    }
    {
        // Manual stepping: MCMCInitialize() fills the states but leaves the phase unset, and
        // GetNewPointMetropolis() keeps it so. With a hot replica inside the gap, SetPrecision
        // must refuse to switch gap filling off, and to change the ladder layout while the
        // weights match: a single temperature (the hot slot would become cold) or no ladder
        // at all. A refused copy leaves the sampler unchanged; a copy that only changes the
        // temperatures is applied, and stepping on keeps the cold chain exact.
        PeakModel m, off, single, unladdered, hotter;
        m.SetRandomSeed(1240);
        m.SetProposeMultivariate(false);
        m.SetParallelTempering({1., 3.}, 1, 1);
        m.SetPTGapFill({0., 1.});
        m.SetInitialPositions(std::vector<std::vector<double> >({{-1.}, {0.}}));
        off.SetParallelTempering({1., 3.}, 1, 1);
        single.SetParallelTempering({1.}, 2, 1);
        single.SetPTGapFill({0., 1.});
        unladdered.SetNChains(2);
        unladdered.SetPTGapFill({0., 1.});
        hotter.SetParallelTempering({1., 5.}, 1, 1);
        hotter.SetPTGapFill({0., 1.});
        hotter.SetProposeMultivariate(true); // the copy also switches to joint proposals
        m.MCMCInitialize();
        for (unsigned i = 0; i < 3; ++i) m.GetNewPointMetropolis();
        check(inGap(m.GetChainState(1).parameters[0]), "the hot replica left the gap: the test needs it inside");
        const std::vector<std::vector<double> > before = snapshot(m);
        check(refuses([&] { m.SetPrecision(off); }), "SetPrecision switched gap filling off during manual stepping");
        check(refuses([&] { m.SetPrecision(single); }), "SetPrecision accepted a single-temperature ladder");
        check(refuses([&] { m.SetPrecision(unladdered); }), "SetPrecision accepted a source without a ladder");
        check(snapshot(m) == before, "a refused SetPrecision changed the sampler");
        m.SetPrecision(hotter);
        check(m.GetTemperatures() == std::vector<double>({1., 5.}) && m.GetProposeMultivariate(),
              "SetPrecision did not copy the temperatures and the proposal kind");
        for (unsigned i = 0; i < 300; ++i) {
            m.GetNewPointMetropolis();
            m.checkStates();
        }
        // After ResetResults() the states are gone, and any valid settings may be copied.
        m.ResetResults();
        m.SetPrecision(off);
        check(!m.GetPTGapFill(), "SetPrecision refused new settings after ResetResults()");
    }
    {
        // Manual stepping with either proposal kind, and with a switch of kind after
        // MCMCInitialize(), which sets scale factors for one kind only: GetNewPointMetropolis()
        // sets up what the kind in use lacks (joint proposals start from the prior covariance).
        for (const std::string kind : {"joint", "factorized to joint", "joint to factorized"}) {
            GapModel m;
            m.SetNChains(2);
            m.SetRandomSeed(7);
            m.SetProposeMultivariate(kind != "factorized to joint");
            startNegative(m);
            m.MCMCInitialize();
            for (unsigned i = 0; i < 5; ++i) m.GetNewPointMetropolis();
            if (kind != "joint") m.SetProposeMultivariate(kind == "factorized to joint");
            const std::vector<double> start0 = m.GetChainState(0).parameters, start1 = m.GetChainState(1).parameters;
            // An untuned joint proposal rarely lands in the narrow y valley: take enough steps.
            for (unsigned i = 0; i < 2000; ++i) m.GetNewPointMetropolis();
            for (unsigned c = 0; c < m.GetNChains(); ++c) {
                const std::vector<double>& x = m.GetChainState(c).parameters;
                check(std::isfinite(m.GetChainState(c).log_probability) && !inGap(x[0]) && !inGap(x[2]),
                      "manual stepping (" + kind + ") left the support");
            }
            check(m.GetChainState(0).parameters != start0 || m.GetChainState(1).parameters != start1,
                  "manual stepping (" + kind + ") did not move");
            // The chain count is fixed at initialization.
            m.SetNChains(4);
            check(throws<std::runtime_error>([&] { m.GetNewPointMetropolis(); }),
                  "manual stepping accepted a chain count changed after initialization");
        }
    }
    {
        // A switch of proposal kind after initialization starts the new kind from its
        // defaults: the initial scale factors were applied to the other kind. Here they are
        // per-parameter widths, {0, 0.2}, as long as the number of chains: read as per-chain
        // joint multipliers they would freeze chain 0. Every chain must keep moving.
        FlatModel m;
        m.SetNChains(2);
        m.SetRandomSeed(1240);
        m.SetProposalFunctionDof(0.);
        m.SetInitialScaleFactors({0., 0.2});
        m.SetProposeMultivariate(false);
        m.SetInitialPositions(std::vector<std::vector<double> >(2, {0., -1.}));
        m.MCMCInitialize();
        for (unsigned i = 0; i < 10; ++i) m.GetNewPointMetropolis();
        for (const bool joint : {true, false}) {
            m.SetProposeMultivariate(joint);
            std::vector<unsigned> moves(2, 0);
            for (unsigned i = 0; i < 1000; ++i) {
                std::vector<double> before(2);
                for (unsigned c = 0; c < 2; ++c) before[c] = m.GetChainState(c).parameters[1];
                m.GetNewPointMetropolis();
                for (unsigned c = 0; c < 2; ++c) moves[c] += m.GetChainState(c).parameters[1] != before[c];
            }
            for (unsigned c = 0; c < 2; ++c)
                check(moves[c] > 100, std::string("a chain stopped moving after a switch to ") +
                      (joint ? "joint" : "factorized") + " proposals");
        }
    }
    {
        // Joint proposals after Metropolis(), without and with a factorized-first prerun and
        // with legacy and smooth scale adaptation, switched to factorized and back during
        // manual stepping. The scale factors must match the proposal in use (default
        // widths, then default multipliers: the old joint transform is dropped with the
        // multipliers), a replaced proposal has no adaptation history in its saved counts,
        // and every saved proposal must load into a fresh engine and resume adaptation
        // there. Saving right after a switch to factorized proposals, before a step, is
        // refused: the scale factors are still joint multipliers.
        const std::string file = "pt_gap_fill_test_config_switch_proposal.txt";
        const auto loads = [&file](bool joint, bool smooth, bool resume) {
            FlatModel f;
            f.SetNChains(2);
            f.SetRandomSeed(3);
            f.SetProposeMultivariate(joint);
            f.SetProposalFunctionDof(0.);
            if (smooth) f.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
            f.SetNIterationsPreRunMin(100);
            f.SetNIterationsPreRunMax(200);
            f.SetNIterationsPreRunCheck(50);
            if (resume)
                f.ResumeProposalFunction(file);
            else
                f.LoadProposalFunction(file, 10);
            f.SetNIterationsRun(10);
            try { f.MarginalizeAll(BCIntegrate::kMargMetropolis); }
            catch (const std::exception&) { return false; }
            return f.GetProposalFunctionLoaded();
        };
        const std::vector<unsigned long long> none(3, 0);
        for (const bool smooth : {false, true})
            for (const unsigned factorized : {0u, 20u}) {
                FlatModel m;
                m.SetNChains(2);
                m.SetRandomSeed(1240 + factorized + smooth);
                m.SetProposeMultivariate(true);
                m.SetProposalFunctionDof(0.);
                if (smooth) m.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
                m.SetNIterationsPreRunFactorized(factorized);
                m.SetNIterationsPreRunMin(100);
                m.SetNIterationsPreRunMax(200);
                m.SetNIterationsPreRunCheck(50);
                m.SetNIterationsRun(50);
                m.SetInitialPositions(std::vector<std::vector<double> >(2, {0., -1.}));
                m.MarginalizeAll(BCIntegrate::kMargMetropolis);
                m.SaveProposalFunction(file);
                const std::vector<unsigned long long> trained = savedUpdates(file);
                check(trained[0] > 0 && (!smooth || trained[2] > 0), "the run saved no adaptation history to discard");
                // The warmup's report: a fresh run saves exactly its updates, and switches,
                // which start proposals over, leave the report alone.
                const BCEngineMCMC::PreRunStatus report = m.GetPreRunStatus();
                check(trained[1] == report.factorized_scale_updates && trained[2] == report.joint_scale_updates,
                      "the saved smooth-scale counts differ from the warmup's updates");
                check(loads(true, smooth, false) && loads(true, smooth, true),
                      "a joint proposal saved after Metropolis() did not load or resume");
                m.SetProposeMultivariate(false);
                check(throws<std::logic_error>([&m, &file] { m.SaveProposalFunction(file); }),
                      "joint multipliers were saved as factorized widths");
                m.GetNewPointMetropolis();
                for (const std::vector<double>& scales : m.GetScaleFactors())
                    check(scales.size() == 2 && scales[0] == 0. && scales[1] > 0.,
                          "factorized widths after joint sweeps are not the defaults");
                m.SaveProposalFunction(file);
                check(savedUpdates(file) == none, "the factorized proposal kept the joint proposal's adaptation counts");
                check(loads(false, smooth, false) && loads(false, smooth, true),
                      "a factorized proposal saved after a switch did not load or resume");
                m.SetProposeMultivariate(true);
                m.GetNewPointMetropolis();
                for (const std::vector<double>& scales : m.GetScaleFactors())
                    check(scales.size() == 1 && scales[0] == 2.38 * 2.38,
                          "joint multipliers after a switch back are not the defaults");
                m.SaveProposalFunction(file);
                check(savedUpdates(file) == none, "the new joint proposal kept the old one's adaptation counts");
                check(loads(true, smooth, false) && loads(true, smooth, true),
                      "a joint proposal saved after switching back did not load or resume");
                check(m.GetPreRunStatus().factorized_scale_updates == report.factorized_scale_updates &&
                      m.GetPreRunStatus().joint_scale_updates == report.joint_scale_updates,
                      "a proposal switch changed the warmup's reported updates");
            }
        {
            // The other way: a factorized run with smooth adaptation, switched to joint
            // proposals, which start over from the defaults without its factorized counts.
            FlatModel m;
            m.SetNChains(2);
            m.SetRandomSeed(1250);
            m.SetProposeMultivariate(false);
            m.SetProposalFunctionDof(0.);
            m.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
            m.SetNIterationsPreRunMin(100);
            m.SetNIterationsPreRunMax(200);
            m.SetNIterationsPreRunCheck(50);
            m.SetNIterationsRun(50);
            m.SetInitialPositions(std::vector<std::vector<double> >(2, {0., -1.}));
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);
            m.SaveProposalFunction(file);
            const BCEngineMCMC::PreRunStatus report = m.GetPreRunStatus();
            check(savedUpdates(file)[1] > 0 && savedUpdates(file)[1] == report.factorized_scale_updates,
                  "the factorized run did not save its updates");
            m.SetProposeMultivariate(true);
            m.GetNewPointMetropolis();
            for (const std::vector<double>& scales : m.GetScaleFactors())
                check(scales.size() == 1 && scales[0] == 2.38 * 2.38,
                      "joint multipliers after a factorized run are not the defaults");
            m.SaveProposalFunction(file);
            check(savedUpdates(file) == none, "the new joint proposal kept the factorized proposal's adaptation counts");
            check(loads(true, true, false) && loads(true, true, true),
                  "a joint proposal saved after a factorized run did not load or resume");
            check(m.GetPreRunStatus().factorized_scale_updates == report.factorized_scale_updates,
                  "a proposal switch changed the warmup's reported updates");
        }
        std::remove(file.c_str());
    }
    {
        // After a completed MetropolisPreRun(), whose sweep counter restarts at -1 as if in
        // the factorized phase, a manual step uses the trained joint proposal: it keeps the
        // transform and the multipliers, and production then runs. Without and with a
        // factorized prerun phase, and with parallel tempering and gap filling.
        for (unsigned variant = 0; variant < 3; ++variant) {
            TransformModel m;
            if (variant == 2) {
                m.SetParallelTempering({1., 3.}, 2, 1);
                m.SetPTGapFill({0., 1.});
            } else
                m.SetNChains(2);
            m.SetRandomSeed(77 + variant);
            m.SetProposeMultivariate(true);
            m.SetProposalFunctionDof(0.);
            m.SetNIterationsPreRunFactorized(variant ? 20 : 0);
            m.SetNIterationsPreRunMin(100);
            m.SetNIterationsPreRunMax(200);
            m.SetNIterationsPreRunCheck(50);
            m.SetNIterationsRun(50);
            m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), {0., -1.}));
            m.MetropolisPreRun();
            const std::vector<std::vector<double> > scales = m.GetScaleFactors();
            const std::vector<TMatrixD> transform = m.transform();
            for (unsigned i = 0; i < 3; ++i) m.GetNewPointMetropolis();
            check(m.GetScaleFactors() == scales && identical(m.transform(), transform),
                  "a manual step after the prerun replaced the trained joint proposal");
            check(!throws<std::exception>([&m] { m.Metropolis(); }),
                  "production failed after manual steps following the prerun");
        }
        // A legacy prerun can stop inside the factorized phase of a joint warmup, before
        // the joint proposal is trained: saving it is still refused.
        const std::string file = "pt_gap_fill_test_config_untrained_proposal.txt";
        FlatModel m;
        m.SetNChains(2);
        m.SetRandomSeed(80);
        m.SetProposeMultivariate(true);
        m.SetNIterationsPreRunFactorized(100);
        m.SetNIterationsPreRunMin(50);
        m.SetNIterationsPreRunMax(50);
        m.SetNIterationsPreRunCheck(25);
        m.SetProposalFunctionOutput(file);
        m.SetInitialPositions(std::vector<std::vector<double> >(2, {0., -1.}));
        check(throws<std::logic_error>([&m] { m.MetropolisPreRun(); }),
              "a legacy prerun saved a joint proposal before training it");
        std::remove(file.c_str());
    }
    {
        // A fresh MCMCInitialize() after ResetResults() must not reuse the previous run's
        // joint proposal: a reset engine samples exactly as a fresh one. The first run's
        // proposal has a tiny multiplier; the second run's settings differ in it and in
        // gap filling.
        PeakModel reused, fresh;
        const std::vector<std::vector<double> > start(2, {-1.});
        reused.SetParallelTempering({1., 3.}, 1, 1);
        reused.SetProposeMultivariate(true);
        reused.SetInitialScaleFactors({1e-12});
        reused.SetRandomSeed(11);
        reused.SetInitialPositions(start);
        reused.MCMCInitialize();
        reused.GetNewPointMetropolis();
        reused.ResetResults();
        for (PeakModel* m : {&reused, &fresh}) {
            if (m == &fresh) {
                m->SetParallelTempering({1., 3.}, 1, 1);
                m->SetProposeMultivariate(true);
            }
            m->SetPTGapFill({0., 1.});
            m->SetInitialScaleFactors({1.});
            m->SetRandomSeed(21);
            m->SetInitialPositions(start);
            m->MCMCInitialize();
            for (unsigned i = 0; i < 50; ++i) m->GetNewPointMetropolis();
        }
        check(snapshot(reused) == snapshot(fresh), "a reset engine reused the previous run's proposal");
    }
    {
        // SetPrecision copies the temperatures and the swap interval, not the exchange
        // bookkeeping. The source has one ladder's bookkeeping but four slots (SetNChains()
        // does not resize it): an initialized destination with two ladders keeps its own
        // replica identities, and an uninitialized one gets bookkeeping for its own layout.
        PeakModel running, idle, source;
        for (PeakModel* m : {&running, &idle}) {
            m->SetParallelTempering({1., 3.}, 2, 1);
            m->SetProposeMultivariate(false);
        }
        source.SetParallelTempering({1., 3.}, 1, 1);
        source.SetNChains(4);
        source.SetProposeMultivariate(false);
        running.SetRandomSeed(5);
        running.SetInitialPositions(std::vector<std::vector<double> >(4, {-1.}));
        running.MCMCInitialize();
        for (unsigned i = 0; i < 20; ++i) running.GetNewPointMetropolis();
        const std::vector<unsigned> ids = running.GetReplicaIDs();
        running.SetPrecision(source);
        check(running.GetReplicaIDs() == ids, "SetPrecision replaced the replica identities of a running engine");
        for (unsigned i = 0; i < 100; ++i) running.GetNewPointMetropolis();
        std::vector<unsigned> sorted = running.GetReplicaIDs();
        std::sort(sorted.begin(), sorted.end());
        check(sorted == std::vector<unsigned>({0, 1, 2, 3}), "replica identities are not a permutation of the slots");
        idle.SetPrecision(source);
        check(idle.GetReplicaIDs() == std::vector<unsigned>({0, 1, 2, 3}),
              "SetPrecision left exchange bookkeeping sized for another ladder");
    }
    {
        // Off by default, and switching it off again restores the original chains exactly.
        std::vector<double> sums[2];
        for (unsigned run = 0; run < 2; ++run) {
            GapModel m;
            if (run) { m.SetPTGapFill(weights, {"x"}); m.SetPTGapFill({}); }
            configure(m, 99, false);
            m.SetNIterationsRun(500);
            startNegative(m);
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);
            check(m.GetPTGapFillStatistics("production").empty(), "statistics kept while disabled");
            check(m.gapCalls == 0, "likelihood-only evaluations while disabled");
            sums[run] = m.sum;
        }
        check(sums[0] == sums[1], "disabled gap filling changed the chains");
    }
}

class CacheModel : public GapModel {
public:
    // Put the hottest replica of ladder 0 inside the gap, on the valley, and save.
    void SaveWithHotGap(const std::string& file) {
        const unsigned c = (temperatures.size() - 1) * GetNColdChains();
        fMCMCStates[c].parameters[0] = 0.1;
        fMCMCStates[c].parameters[1] = 0.4;
        SaveProposalFunction(file);
    }
};

static void runAdapt(unsigned seed)
{
    const std::string file = "pt_gap_fill_test_adapt_temperatures.csv";
    const unsigned n = 2;
    // An exchange between the cold and the first hot index would move a state with a
    // coordinate inside the gap to weight 0: it is always rejected, although the
    // likelihood alone favours it (by e^25).
    PeakModel m;
    m.SetRandomSeed(seed);
    m.SetProposeMultivariate(false);
    m.SetParallelTempering({1., 2., 4.}, n, 1);
    m.SetPTGapFill({0., 0.5, 1.});
    m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 50);
    m.SetNIterationsPreRunMin(200);
    m.SetNIterationsPreRunMax(400);
    m.SetNIterationsPreRunCheck(50);
    m.SetPTTemperatureAdaptation(true, 100, 1, 0.5);
    m.SetPTTemperatureAdaptationOutput(file);
    m.SetNIterationsRun(100);
    // Cold chains outside the gap, hot ones inside it (allowed: their weight is > 0).
    std::vector<std::vector<double> > start(m.GetNChains(), {0.});
    for (unsigned c = 0; c < n; ++c) start[c] = {-1.};
    m.SetInitialPositions(start);
    m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    // Columns: update, sweep, temperature_index, old_temperature, temperature,
    // mean_rejection_to_next, ...; the first update, cold edge.
    std::ifstream in(file.c_str());
    std::string line;
    double rejection = -1.;
    check(std::getline(in, line) && line.rfind("update,sweep,temperature_index,old_temperature,temperature,"
                                               "mean_rejection_to_next,", 0) == 0, "missing temperature-adaptation CSV");
    while (std::getline(in, line)) {
        std::vector<std::string> field;
        std::stringstream row(line);
        for (std::string f; std::getline(row, f, ',');) field.push_back(f);
        if (field.size() > 5 && field[0] == "1" && field[2] == "0") rejection = std::stod(field[5]);
    }
    in.close();
    std::remove(file.c_str());
    check(rejection >= 0., "no first temperature update for the cold edge");
    std::cout << "adapt: first update, mean rejection T=1 <-> T=2 " << rejection << " (exact 1)" << std::endl;
    check(rejection == 1., "the temperature adaptation ignored the gap weights in the exchange ratio");
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        const std::string scenario = argc > 1 ? argv[1] : "fill";
        check(scenario == "config" || scenario == "plain" || scenario == "fill" || scenario == "fillmv"
              || scenario == "jumps" || scenario == "cache" || scenario == "adapt", "unknown scenario");
        BCLog::SetLogLevelScreen(BCLog::nothing);
        if (scenario == "config" || scenario == "cache" || scenario == "adapt") {
            check(size == 1, "this scenario runs on one rank");
        }
        if (scenario == "config") {
            runConfig();
            std::cout << "PASS config" << std::endl;
            MPI_Finalize();
            return 0;
        }
        if (scenario == "adapt") {
            runAdapt(argc > 2 ? std::stoul(argv[2]) : 13579);
            std::cout << "PASS adapt" << std::endl;
            MPI_Finalize();
            return 0;
        }
        if (rank) {
            GapModel m;
            std::vector<double> recv(4);
            while (true) {
                MPI_Scatter(nullptr, 4, MPI_DOUBLE, recv.data(), 4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                const std::vector<double> pars(recv.begin() + 1, recv.end());
                double value = -INFINITY;
                if (recv[0] == 1.)
                    value = m.LogEval(pars);
                else if (recv[0] == BCEngineMCMC::kGapFillEvaluation) {
                    check(inGap(pars[0]) && !inGap(pars[2]), "worker asked for the likelihood outside a filled gap");
                    value = m.LogLikelihood(pars);
                }
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
            MPI_Finalize();
            return 0;
        }

        const unsigned seed = argc > 2 ? std::stoul(argv[2]) : 24680;
        const std::string prefix = "pt_gap_fill_test_" + scenario + "_";
        if (scenario == "cache") {
            const std::string file = prefix + "proposal.txt";
            {
                CacheModel m;
                configure(m, seed, true);
                m.SetPTGapFill(weights, {"x"});
                m.w = weights;
                m.SetNIterationsRun(200);
                startNegative(m);
                m.MarginalizeAll(BCIntegrate::kMargMetropolis);
                m.SaveWithHotGap(file);
            }
            for (unsigned fill = 0; fill < 2; ++fill) {
                // Without gap filling the saved gap coordinate must start from an edge
                // (else the initial point has zero prior); with it, it is kept.
                GapModel m;
                configure(m, seed + 1 + fill, true);
                if (fill) { m.SetPTGapFill(weights, {"x"}); m.w = weights; }
                m.LoadProposalFunction(file, 100);
                m.SetNIterationsRun(500);
                m.MarginalizeAll(BCIntegrate::kMargMetropolis);
                check(m.GetProposalFunctionLoaded() && m.samples == 500, "the saved proposal did not load");
                if (fill) {
                    const std::vector<BCEngineMCMC::GapFillCounts> warmup = m.GetPTGapFillStatistics("warmup");
                    check(warmup.size() == temperatures.size() && warmup.back().sweeps_in_gap > 0 && !warmup.front().sweeps_in_gap,
                          "wrong gap occupancy after loading with gap filling");
                }
            }
            std::remove(file.c_str());
            std::cout << "PASS cache" << std::endl;
            MPI_Finalize();
            return 0;
        }

        GapModel m;
        const bool multivariate = scenario == "fillmv";
        configure(m, seed, multivariate);
        m.SetPTDiagnosticsOutput(prefix, 1000, 0);
        if (scenario != "plain") {
            m.SetPTGapFill(weights, {"x"});
            m.w = weights;
            m.chainCheck = true;
        }
        // Interval jumps on x and z: a jump of z alone evaluates a hot replica whose x
        // may lie inside the gap, through the folded prior.
        if (scenario == "jumps")
            m.SetIntervalJumps(true, 0.5, 1);
        if (multivariate) {
            m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 1000);
            m.SetNIterationsPreRunMax(8000);
            m.SetPTTemperatureAdaptation(true, 1000, 2, 0.5);
            m.SetPTPreRunReseeding(true, 1., 5);
        }
        const unsigned run = argc > 3 ? std::stoul(argv[3]) : (scenario == "jumps" ? 5000 : 40000);
        m.SetNIterationsRun(run);
        startNegative(m);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(m.samples == run, "wrong number of samples");

        const std::vector<double>& T = m.GetTemperatures();
        std::ostringstream report;
        report.precision(4);
        if (scenario == "plain") {
            for (unsigned t = 0; t < T.size(); ++t)
                check(m.positive[t] == 0, "a replica crossed without gap filling: the toy does not test the method");
            report << "no replica crossed (exact cold P(x>0) = 0.75)";
        } else {
            const std::vector<BCEngineMCMC::GapFillCounts> stats = m.GetPTGapFillStatistics("production");
            check(stats.size() == T.size(), "wrong statistics layout");
            double worstP = 0., worstG = 0.;
            for (unsigned t = 0; t < T.size(); ++t) {
                check(stats[t].replica_sweeps == (unsigned long long)run * ladders, "wrong replica-sweep count");
                check(stats[t].sweeps_in_gap == m.gap[t] && stats[t].gap_coordinates == m.gap[t],
                      "engine statistics differ from the replicas");
                const double a = std::pow(3., 1. / T[t]);
                const double p = m.fraction(m.positive, t), g = m.fraction(m.gap, t);
                const double gExact = 0.5 * weights[t] / (1. + 0.5 * weights[t]);
                report << "\n  T=" << T[t] << " w=" << weights[t] << ": P(x>0) " << p << " (exact " << a / (1. + a)
                       << "), P(gap) " << g << " (exact " << gExact << ")";
                worstP = std::max(worstP, std::abs(p - a / (1. + a)));
                worstG = std::max(worstG, std::abs(g - gExact) / std::max(gExact, 0.02));
            }
            check(m.gap[0] == 0, "cold replicas inside the gap");
            check(m.gapCalls > 0, "rank 0 never evaluated a filled gap");
            report << "\n  prior calls for folded points: " << m.foldedCalls << ", for the wrong replica: " << m.wrongChain;
            check(m.foldedCalls > 0, "no prior call for a folded point");
            check(m.wrongChain == 0, "the prior of a folded point was called with another replica selected");
            std::cout << scenario << ":" << report.str() << std::endl;
            // Single-coordinate steps follow the diagonal valley through the gap slowly,
            // so with factorized proposals the sectors mix over ~1e4 sweeps: check that
            // the cold chains crossed, and the sector weights only with joint proposals.
            // The gap occupancy decorrelates fast in both (12 seeds: worst relative
            // deviation 0.19 factorized, 0.06 joint).
            if (multivariate)
                check(worstP < 0.05, "sector weights differ from the exact target");
            else if (scenario == "fill")
                check(m.fraction(m.positive, 0) > 0.3, "the cold chains did not cross through the hot replicas");
            // The jumps scenario is short: it checks the replica selection, not the target.
            if (scenario != "jumps")
                check(worstG < (multivariate ? 0.15 : 0.3), "gap occupancy differs from the exact target: wrong gap weights");
            else {
                const std::vector<BCEngineMCMC::IntervalJumpCounts> jumps = m.GetIntervalJumpStatistics("production");
                unsigned long long hot = 0;
                for (unsigned t = 1; t < T.size(); ++t) hot += jumps.at(t * m.GetNParameters() + 2).attempts;
                check(hot > 0, "no interval jumps of z in hot replicas");
            }
            std::ifstream in((prefix + "pt_gap_fill.csv").c_str());
            std::string line;
            check(std::getline(in, line) && line == "phase,sweeps,temperature_index,temperature,weight,replica_sweeps,"
                  "sweeps_in_gap,fraction_in_gap,mean_gap_coordinates", "missing gap-filling CSV header");
            unsigned rows = 0;
            while (std::getline(in, line)) ++rows;
            check(rows == (multivariate ? 3 : 2) * T.size(), "the gap-filling CSV should list every phase");
            check(multivariate == !m.GetPTGapFillStatistics("warmup").empty(), "wrong phases");
        }
        if (scenario == "plain") std::cout << scenario << ": " << report.str() << std::endl;
        stopWorkers(size);
        std::cout << "PASS " << scenario << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return 0;
}
