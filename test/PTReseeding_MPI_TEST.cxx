// Prerun-only reseeding of PT replicas stuck in a bad basin, on a toy target with
// two basins separated by a likelihood wall that no local move can cross.
//   unit     : direct checks of the copy (state, covariance x T ratio, Cholesky) and phase guards
//   fixed    : full MPI run on a fixed ladder; control run without reseeding stays stuck
//   adaptive : the same with temperature adaptation
//   chains   : ordinary MCMC, one of four chains starts in the bad basin (chain reseeding)
//   cold     : PT with a whole ladder in the bad basin: its cold slot copies another
//              ladder's (chain reseeding), then the ladder pass repairs its hot slots
#include <BAT/BCModel.h>
#include <BAT/BCLog.h>
#include <TDecompChol.h>
#include <mpi.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

static void check(bool ok, const std::string& why) { if (!ok) throw std::runtime_error(why); }
static const unsigned D = 4;
static const double C = 35., R2 = 15.*15., B = 3000.;

class TwoBasin : public BCModel {
public:
    bool settling_seen = false;
    unsigned reseeds_at_settling = 0;
    std::vector<bool> good_at_settling;
    unsigned long long late_calls = 0;
    TwoBasin() : BCModel("reseed_test") {
        for (unsigned i = 0; i < D; ++i) AddParameter("x" + std::to_string(i), -50., 50.);
        SetPriorConstantAll();
    }
    static double distance2(const std::vector<double>& p, double c) {
        double r2 = 0.; for (unsigned i = 0; i < D; ++i) r2 += (p[i]-c)*(p[i]-c); return r2;
    }
    // Good basin around (+C,...), bad basin B lower around (-C,...), a wall elsewhere.
    double LogLikelihood(const std::vector<double>& p) override {
        const double good = distance2(p, C), bad = distance2(p, -C);
        if (good < R2) return -.5*good;
        if (bad < R2) return -B - .5*bad;
        return -1.e6;
    }
    static bool good(const std::vector<double>& p) { return distance2(p, C) < R2; }
    void MCMCCurrentPointInterface(const std::vector<double>&, int, bool) override {
        const auto& status = GetPreRunStatus();
        if (status.stage == "settling" && !settling_seen) {
            settling_seen = true;
            reseeds_at_settling = status.replica_reseeds;
            for (unsigned c = 0; c < GetNChains(); ++c) good_at_settling.push_back(good(GetChainState(c).parameters));
        }
        if (status.stage == "settling" || fMCMCPhase == kMainRun) {
            check(status.replica_reseeds == reseeds_at_settling, "a replica was reseeded after the adaptive prerun");
            ++late_calls;
        }
    }
    // --- direct access for the unit case ---
    void startUnit() {
        SetParallelTempering({1.,2.,4.,8.}, 2, 2);
        SetProposeMultivariate(true);
        SetPTPreRunReseeding(true, 10., 20);
        MCMCInitialize();
        InitializeProposalCovariances();
        for (unsigned c = 0; c < GetNChains(); ++c) {
            fMCMCStates[c].parameters.assign(D, C + c);
            fMCMCStates[c].log_likelihood = fMCMCStates[c].log_probability = -2.;
            fMCMCStates[c].log_prior = 0.;
            TMatrixDSym cov(D);
            for (unsigned i = 0; i < D; ++i) for (unsigned j = 0; j < D; ++j) cov[i][j] = (i == j ? 1. + c : .3);
            fMultivariateProposalFunctionCovariance[c] = cov;
            fMCMCProposalFunctionScaleFactor[c][0] = .3 + .1*c;
        }
        CalculateCholeskyDecompositions();
        fMCMCPhase = kPreRun; fWarmup.status.stage = "adapting";
        InitializePreRunReseeding();
    }
    void startChains(unsigned patience, unsigned cap, unsigned chains = 4) {
        SetNChains(chains); SetProposeMultivariate(true);
        SetPreRunPolicy(kPreRunStaged, 10);
        SetPreRunChainReseeding(true, 2., patience, cap);
        SetNIterationsPreRunCheck(20);
        MCMCInitialize();
        InitializeProposalCovariances();
        for (unsigned c = 0; c < GetNChains(); ++c) {
            fMCMCStates[c].parameters.assign(D, C - c);
            fMCMCStates[c].log_likelihood = fMCMCStates[c].log_probability = -2. - .1*c;
            fMCMCStates[c].log_prior = 0.;
        }
        CalculateCholeskyDecompositions();
        fMCMCPhase = kPreRun; fWarmup.status.stage = "adapting";
        InitializePreRunReseeding();
    }
    unsigned reseedChainsAt(int sweep) { fMCMCCurrentIteration = sweep; return ReseedStuckChains(); }
    void fillMoments(unsigned samples) {
        for (unsigned c = 0; c < GetNChains(); ++c) fMCMCStatistics[c].n_samples = samples + c;
        fRValueHistory.samples = 99;
    }
    unsigned samples(unsigned c) const { return fMCMCStatistics[c].n_samples; }
    ChainState& state(unsigned c) { return fMCMCStates[c]; }
    void swaps(unsigned edge, unsigned long long attempts, unsigned long long accepts) {
        fPT.ladder_attempts[edge] = attempts; fPT.ladder_accepts[edge] = accepts;
    }
    unsigned reseed() { return ReseedStuckReplicas(); }
    const TMatrixDSym& cov(unsigned c) const { return fMultivariateProposalFunctionCovariance[c]; }
    const TMatrixD& chol(unsigned c) const { return fMultivariateProposalFunctionCholeskyDecomposition[c]; }
    double scale(unsigned c) const { return fMCMCProposalFunctionScaleFactor[c][0]; }
    unsigned journey(unsigned c) const { return fPT.journey_stage[fPT.replica_ids[c]]; }
    void setPhase(Phase phase, bool fixed) { fMCMCPhase = phase; fWarmup.fixed_kernel = fixed; }
};

static void unit()
{
    TwoBasin m; m.startUnit();
    // Ladder 0: slot 4 (T=4) far below slot 2 (T=2) with no accepted swap; slot 6
    // (T=8) is also stuck but its accepted swaps were with slot 4's old state.
    m.state(4).parameters.assign(D, -C); m.state(4).log_likelihood = -B;
    m.state(6).parameters.assign(D, -C); m.state(6).log_likelihood = -B;
    m.swaps(2, 25, 0); m.swaps(4, 25, 10);
    // Ladder 1: slot 5 equally far below but too few attempts to judge.
    m.state(5).log_likelihood = -B; m.swaps(3, 3, 0);
    const TMatrixDSym cov2 = m.cov(2); const TMatrixD chol2 = m.chol(2);
    const double s4 = m.scale(4), s6 = m.scale(6);
    check(m.reseed() == 2, "expected exactly the stuck slot and its cascade to be reseeded");
    check(m.GetPreRunStatus().replica_reseeds == 2, "reseeds not counted in the warmup status");
    check(m.state(4).parameters == m.state(2).parameters && m.state(6).parameters == m.state(2).parameters &&
          m.state(4).log_likelihood == -2. && m.state(6).log_likelihood == -2., "state not copied from the colder slot");
    check(m.state(5).log_likelihood == -B, "an unmeasured pair was reseeded");
    check(m.scale(4) == s4 && m.scale(6) == s6, "reseed changed the target slot's scale factor");
    for (unsigned i = 0; i < D; ++i) for (unsigned j = 0; j < D; ++j) {
        check(std::abs(m.cov(4)[i][j] - 2.*cov2[i][j]) < 1.e-12, "covariance not scaled by T_k/T_{k-1}");
        check(std::abs(m.cov(6)[i][j] - 4.*cov2[i][j]) < 1.e-12, "cascade covariance not scaled");
        check(std::abs(m.chol(4)[i][j] - std::sqrt(2.*s4/m.scale(2))*chol2[i][j]) < 1.e-12, "Cholesky not scaled by sqrt");
    }
    TDecompChol direct(m.cov(4)*s4); check(direct.Decompose(), "reseeded covariance not positive definite");
    TMatrixD lower(D, D); lower.Transpose(direct.GetU());
    for (unsigned i = 0; i < D; ++i) for (unsigned j = 0; j < D; ++j)
        check(std::abs(lower[i][j] - m.chol(4)[i][j]) < 1.e-10, "Cholesky factor inconsistent with covariance * scale");
    check(m.journey(4) == 0 && m.journey(6) == 0, "reseeded replicas may complete a round trip without transport");
    check(m.reseed() == 0, "a healthy ladder was reseeded");
    m.state(5).log_likelihood = -B; m.swaps(3, 40, 0);
    check(m.reseed() == 1 && m.state(5).log_likelihood == -2., "second check missed an accumulated pair");
    for (auto phase : {std::make_pair(BCEngineMCMC::kMainRun, false), std::make_pair(BCEngineMCMC::kPreRun, true)}) {
        m.setPhase(phase.first, phase.second);
        bool refused = false; try { m.reseed(); } catch (const std::logic_error&) { refused = true; }
        check(refused, "reseeding allowed outside the adaptive prerun");
    }
    TwoBasin off; check(!off.GetPTPreRunReseeding() && !off.GetPreRunChainReseeding(), "reseeding must be disabled by default");
    bool late = false; try { m.SetPTPreRunReseeding(false); } catch (const std::logic_error&) { late = true; }
    check(late, "reseeding reconfigured after initialization");
    bool invalid = false; try { off.SetPTPreRunReseeding(true, -1.); } catch (const std::invalid_argument&) { invalid = true; }
    check(invalid, "negative threshold accepted");
    std::cout << "PASS unit: copy, covariance/Cholesky scaling, cascade, accumulation, phase guards, defaults" << std::endl;
}

static void unitChains()
{
    TwoBasin m; m.startChains(2, 1);
    m.state(3).parameters.assign(D, -C); m.state(3).log_likelihood = -B;
    m.fillMoments(7);
    check(m.reseedChainsAt(20) == 0, "reseeded before the patience was exhausted");
    check(m.reseedChainsAt(30) == 0, "evaluated twice within one check interval");
    check(m.samples(0) == 7 && m.GetPreRunRValueHistorySamples() == 99, "moments cleared without a reseed");
    check(m.reseedChainsAt(40) == 1, "persistently stuck chain not reseeded");
    for (unsigned c = 0; c < 4; ++c) check(m.samples(c) == 0, "cold-chain moment windows not restarted together");
    check(m.GetPreRunRValueHistorySamples() == 0, "R-value history kept across a chain reseed");
    check(m.state(3).parameters == m.state(0).parameters && m.state(3).log_likelihood == m.state(0).log_likelihood,
          "stuck chain did not copy the first healthy source");
    for (unsigned i = 0; i < D; ++i) for (unsigned j = 0; j < D; ++j)
        check(m.cov(3)[i][j] == m.cov(0)[i][j], "same-temperature covariance not copied unchanged");
    check(m.GetPreRunStatus().chain_reseeds == 1 && m.GetPreRunStatus().last_chain_reseed == 40, "chain reseed not counted");
    // Stuck again: the per-chain cap stops further copies.
    m.state(3).log_likelihood = -B;
    check(m.reseedChainsAt(60) == 0 && m.reseedChainsAt(80) == 0 && m.reseedChainsAt(100) == 0, "per-chain cap ignored");
    // A chain that is still climbing is not trapped.
    m.state(2).log_likelihood = -B; m.reseedChainsAt(120);
    m.state(2).log_likelihood = -B + 10.; m.reseedChainsAt(140);
    m.state(2).log_likelihood = -B + 20.; check(m.reseedChainsAt(160) == 0, "relaxing chain reseeded");
    check(m.reseedChainsAt(180) == 0, "patience restarted incorrectly");
    check(m.reseedChainsAt(200) == 1 && m.state(2).log_likelihood > -10., "stalled chain not reseeded");
    check(m.GetPreRunStatus().chain_reseeds == 2, "chain reseed count wrong");
    // Two stuck chains at once copy different healthy sources.
    TwoBasin pair; pair.startChains(1, 1);
    for (unsigned c = 2; c < 4; ++c) { pair.state(c).parameters.assign(D, -C); pair.state(c).log_likelihood = -B; }
    check(pair.reseedChainsAt(20) == 2, "a flagged half was not reseeded");
    check(pair.state(2).parameters == pair.state(0).parameters && pair.state(3).parameters == pair.state(1).parameters,
          "reseed sources did not rotate");
    // A trapped majority is not reseeded: even group (median of others trapped) and odd
    // group (median of others averages a trapped and the healthy chain).
    TwoBasin most; most.startChains(1, 5);
    for (unsigned c = 1; c < 4; ++c) most.state(c).log_likelihood = -B;
    for (int sweep = 20; sweep <= 100; sweep += 20) check(most.reseedChainsAt(sweep) == 0, "a trapped majority overrode the healthy chain");
    TwoBasin odd; odd.startChains(1, 5, 3);
    for (unsigned c = 1; c < 3; ++c) odd.state(c).log_likelihood = -B;
    for (int sweep = 20; sweep <= 100; sweep += 20) check(odd.reseedChainsAt(sweep) == 0, "a trapped majority of three was reseeded");
    // Two chains: the lower one may copy the other.
    TwoBasin two; two.startChains(1, 1, 2);
    two.state(1).log_likelihood = -B;
    check(two.reseedChainsAt(20) == 1 && two.state(1).log_likelihood == two.state(0).log_likelihood, "lower of two chains not reseeded");
    most.setPhase(BCEngineMCMC::kMainRun, false);
    bool refused = false; try { most.reseedChainsAt(120); } catch (const std::logic_error&) { refused = true; }
    check(refused, "chain reseeding allowed outside the adaptive prerun");
    // Legacy prerun stopping would trust R-hat of copied chains: refused before initialization.
    TwoBasin legacy; legacy.SetNChains(3); legacy.SetPreRunChainReseeding(true);
    bool rejected = false; try { legacy.MetropolisPreRun(); } catch (const std::invalid_argument&) { rejected = true; }
    check(rejected && legacy.GetPreRunStatus().stage == "not_started", "legacy prerun accepted chain reseeding");
    bool invalid = false; try { TwoBasin().SetPreRunChainReseeding(true, 2., 0); } catch (const std::invalid_argument&) { invalid = true; }
    check(invalid, "zero patience accepted");
    std::cout << "PASS unit chains: patience, spacing, cap, relaxation, rotation, moment restart, odd/even majority, "
                 "phase and policy guards" << std::endl;
}

static std::vector<std::map<std::string, std::string>> rows(const std::string& path)
{
    std::ifstream in(path); check(in.good(), "missing " + path);
    std::string line; std::getline(in, line);
    std::vector<std::string> names; { std::stringstream s(line); std::string x; while (std::getline(s, x, ',')) names.push_back(x); }
    std::vector<std::map<std::string, std::string>> result;
    while (std::getline(in, line)) {
        std::map<std::string, std::string> row; std::stringstream s(line); std::string x;
        for (unsigned i = 0; std::getline(s, x, ','); ++i) row[names.at(i)] = x;
        result.push_back(row);
    }
    return result;
}

static void configure(TwoBasin& m, bool adaptive, const std::string& prefix)
{
    const std::vector<double> temperatures{1., 2., 4., 8.};
    const unsigned ladders = 2;
    m.SetParallelTempering(temperatures, ladders, 2);
    m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 200);
    m.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
    if (adaptive) m.SetPTTemperatureAdaptation(true, 50, 3, .5);
    m.SetProposeMultivariate(true); m.SetNIterationsPreRunFactorized(100);
    m.SetNIterationsPreRunCheck(20); m.SetNIterationsPreRunMax(600);
    m.SetNIterationsRun(1000); m.SetNLag(1); m.SetRandomSeed(2718);
    m.SetProposalFunctionDof(0.);
    // Cold and T=2 slots start in the good basin, the hotter ones in the bad basin.
    std::vector<std::vector<double>> start;
    for (unsigned t = 0; t < temperatures.size(); ++t)
        for (unsigned l = 0; l < ladders; ++l) start.push_back(std::vector<double>(D, t < 2 ? C : -C));
    m.SetInitialPositions(start);
    m.SetPTDiagnosticsOutput(prefix, 100, 20);
    m.SetPreRunStatusOutput(prefix + "warmup_status.csv");
}

// The last trace of one phase and the first of the next see the same states and labels.
static void identities(const std::string& prefix, unsigned slots = 8)
{
    std::map<std::string, std::vector<std::map<std::string, std::string>>> at;
    for (const auto& r : rows(prefix + "pt_states.csv")) at[r.at("phase") + ":" + r.at("sweep")].push_back(r);
    for (auto boundary : {std::make_pair("prerun:600", "warmup:0"), std::make_pair("warmup:200", "production:0")}) {
        const auto& before = at[boundary.first]; const auto& after = at[boundary.second];
        check(before.size() == slots && after.size() == slots, std::string("missing trace at ") + boundary.first);
        for (unsigned c = 0; c < slots; ++c)
            check(before[c].at("slot") == after[c].at("slot") && before[c].at("replica") == after[c].at("replica") &&
                  before[c].at("log_likelihood") == after[c].at("log_likelihood"),
                  std::string("replica relabelled across ") + boundary.first + " -> " + boundary.second);
    }
}

static void run(bool adaptive)
{
    const std::string name = adaptive ? "adaptive" : "fixed";
    {   // Control: without reseeding the hot slots never leave the bad basin.
        TwoBasin control; configure(control, adaptive, "reseed_off_" + name + "_");
        control.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(control.settling_seen && control.late_calls > 0, "control run skipped settling/production");
        check(control.GetPreRunStatus().replica_reseeds == 0, "reseeding happened while disabled");
        for (unsigned c = 0; c < 8; ++c) {
            check(control.good_at_settling[c] == (c < 4), "control ladder was not cut as intended");
            check(TwoBasin::good(control.GetChainState(c).parameters) == (c < 4), "control hot slot escaped by itself");
        }
        check(control.GetSwapAccepts()[1] == 0, "control swaps crossed the basin gap");
        std::ifstream stale("reseed_off_" + name + "_pt_reseeds.csv");
        check(!stale.good(), "reseed history written while disabled");
        identities("reseed_off_" + name + "_");
    }
    const std::string prefix = "reseed_on_" + name + "_";
    TwoBasin m; configure(m, adaptive, prefix);
    m.SetPTPreRunReseeding(true, 10., 10);
    m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const auto& status = m.GetPreRunStatus();
    check(status.replica_reseeding && status.replica_reseeds >= 4, "stuck hot replicas were not reseeded");
    check(status.replica_reseeds == 4, "expected one reseed plus one cascade per ladder");
    if (adaptive) check(status.temperature_updates == 3 && status.temperatures_frozen, "temperature adaptation did not run");
    check(status.last_replica_reseed > 0 && status.last_replica_reseed < 600, "reseed outside the adaptive prerun");
    check(m.reseeds_at_settling == status.replica_reseeds && m.late_calls > 0, "reseed count changed after prerun");
    for (unsigned c = 0; c < 8; ++c) {
        check(m.good_at_settling[c], "a slot entered settling in the bad basin");
        check(TwoBasin::good(m.GetChainState(c).parameters), "a slot ended production in the bad basin");
    }
    check(m.GetSwapAccepts()[1] > 0, "production ladder still cut between T=2 and T=4");
    const auto events = rows(prefix + "pt_reseeds.csv");
    check(events.size() == status.replica_reseeds, "reseed history and status disagree");
    for (const auto& e : events) {
        check(std::stoi(e.at("sweep")) < 600 && std::stoi(e.at("slot")) >= 4, "reseed event outside prerun or on a cold slot");
        check(std::stoul(e.at("swap_accepts")) == 0 || e.at("cascade") == "1", "reseed after an accepted swap");
        check(std::stoul(e.at("swap_attempts")) >= 10 || e.at("cascade") == "1", "reseed judged on too few swaps");
        check(std::stod(e.at("log_likelihood_before")) < -B + 1. && std::stod(e.at("log_likelihood_after")) > -200.,
              "reseed event did not move a bad-basin slot to the good basin");
    }
    const auto warmup = rows(prefix + "warmup_status.csv").at(0);
    check(warmup.at("replica_reseeding") == "1" && std::stoul(warmup.at("replica_reseeds")) == status.replica_reseeds,
          "warmup status CSV lacks the reseed count");
    identities(prefix);
    std::cout << "PASS " << name << ": hot replicas stuck in the bad basin reseeded only during prerun "
              << status.replica_reseeds << " times; control stays stuck; identities continuous" << std::endl;
}

static void configureChains(TwoBasin& m, bool pt, const std::string& prefix)
{
    const std::vector<double> temperatures{1., 2., 4., 8.};
    const unsigned chains = pt ? 3 : 4; // PT: ladders
    if (pt) m.SetParallelTempering(temperatures, chains, 2); else m.SetNChains(chains);
    m.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 200);
    m.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
    m.SetProposeMultivariate(true); m.SetNIterationsPreRunFactorized(100);
    m.SetNIterationsPreRunCheck(20); m.SetNIterationsPreRunMax(600);
    m.SetNIterationsRun(1000); m.SetNLag(1); m.SetRandomSeed(3141);
    m.SetProposalFunctionDof(0.);
    // The last chain (PT: every slot of the last ladder) starts in the bad basin.
    std::vector<std::vector<double>> start;
    for (unsigned c = 0; c < m.GetNChains(); ++c)
        start.push_back(std::vector<double>(D, c % chains == chains-1 ? -C : C));
    m.SetInitialPositions(start);
    if (pt) m.SetPTDiagnosticsOutput(prefix, 100, 20);
    m.SetPreRunReseedingOutput(prefix + "reseeds.csv");
    m.SetPreRunStatusOutput(prefix + "warmup_status.csv");
}

static void runChains(bool pt)
{
    const std::string name = pt ? "cold" : "chains";
    const unsigned stuck = pt ? 2 : 3;
    {
        TwoBasin control; configureChains(control, pt, "reseed_off_" + name + "_");
        control.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(control.GetPreRunStatus().chain_reseeds == 0, "chain reseeding happened while disabled");
        for (unsigned c = 0; c < control.GetNChains(); ++c)
            check(TwoBasin::good(control.GetChainState(c).parameters) == (c % (stuck+1) != stuck),
                  "control: the trapped chain escaped or a healthy one fell in");
    }
    const std::string prefix = "reseed_on_" + name + "_";
    TwoBasin m; configureChains(m, pt, prefix);
    m.SetPreRunChainReseeding(true, 2., 3, 1);
    if (pt) m.SetPTPreRunReseeding(true, 10., 5);
    m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const auto& status = m.GetPreRunStatus();
    check(status.chain_reseeding && status.chain_reseeds == 1, "trapped chain not reseeded exactly once");
    check(status.last_chain_reseed >= 60 && status.last_chain_reseed < 600, "chain reseed before patience or after prerun");
    if (pt) check(status.replica_reseeds == 3, "hot slots of the repaired ladder not reseeded from its new cold slot");
    check(m.settling_seen && m.reseeds_at_settling == status.replica_reseeds && m.late_calls > 0, "reseed after prerun");
    for (unsigned c = 0; c < m.GetNChains(); ++c) {
        check(m.good_at_settling[c], "a slot entered settling in the bad basin");
        check(TwoBasin::good(m.GetChainState(c).parameters), "a slot ended production in the bad basin");
    }
    const auto events = rows(prefix + "reseeds.csv");
    check(events.size() == status.chain_reseeds + status.replica_reseeds, "reseed history and status disagree");
    unsigned chain_events = 0;
    for (const auto& e : events) {
        check(std::stoi(e.at("sweep")) < 600 && std::stod(e.at("log_likelihood_after")) > -200., "bad reseed event");
        if (e.at("kind") == "chain") {
            ++chain_events;
            check(std::stoul(e.at("slot")) == stuck && std::stoul(e.at("source_slot")) != stuck &&
                  std::stoul(e.at("stuck_checks")) >= 3 && std::stod(e.at("temperature")) == 1., "wrong chain reseed event");
        } else check(e.at("kind") == "ladder" && std::stoul(e.at("slot")) % 3 == stuck, "wrong ladder reseed event");
    }
    check(chain_events == 1, "chain reseed event missing");
    const auto warmup = rows(prefix + "warmup_status.csv").at(0);
    check(warmup.at("chain_reseeding") == "1" && warmup.at("chain_reseeds") == "1", "warmup status lacks chain reseeds");
    if (pt) { check(m.GetSwapAccepts()[0] > 0, "repaired ladder does not exchange"); identities(prefix, 12); }
    std::cout << "PASS " << name << ": trapped " << (pt ? "ladder's cold slot" : "chain") << " reseeded once during prerun"
              << (pt ? ", its hot slots repaired by the ladder pass" : "") << "; control stays trapped" << std::endl;
}

// Legacy stopping may end the prerun at any check: never reseed on the window that ends it,
// since legacy mode adds no settling to discard the copied states.
static void runLegacy()
{
    auto legacy = [](const std::string& prefix, unsigned min_sweeps) {
        TwoBasin m; configure(m, false, prefix);
        m.SetPreRunPolicy(BCEngineMCMC::kPreRunLegacy, 0);
        m.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
        m.SetMinimumEfficiency(0.); m.SetMaximumEfficiency(1.);
        m.SetNIterationsPreRunMin(min_sweeps);
        m.SetRValueParametersCriterion(100.);
        m.SetNIterationsPreRunFactorized(0);
        m.SetNIterationsPreRunCheck(100);
        m.SetPTPreRunReseeding(true, 10., 20);
        m.MetropolisPreRun();
        return m.GetPreRunStatus();
    };
    const auto final_only = legacy("reseed_legacy_final_", 0);
    check(final_only.adaptation_sweeps == 100, "legacy prerun did not stop at its first check");
    check(final_only.replica_reseeds == 0, "replicas reseeded on the window that ended a legacy prerun");
    const auto later = legacy("reseed_legacy_min_", 300);
    check(later.adaptation_sweeps == 300, "legacy prerun did not stop once the minimum was reached");
    check(later.replica_reseeds >= 4, "legacy prerun did not reseed before its last check");
    check(later.last_replica_reseed > 0 && later.last_replica_reseed < later.adaptation_sweeps,
          "legacy reseed not followed by another adaptive window");
    std::cout << "PASS legacy: no reseed on the final legacy check (" << final_only.replica_reseeds << "), "
              << later.replica_reseeds << " reseeds before it, last at sweep " << later.last_replica_reseed << std::endl;
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank, size; MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        BCLog::SetLogLevelScreen(BCLog::nothing);
        const std::string mode = argc > 1 ? argv[1] : "unit";
        if (rank) {
            TwoBasin worker; double recv[D+1], value;
            for (;;) {
                MPI_Scatter(nullptr, D+1, MPI_DOUBLE, recv, D+1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                value = recv[0] == 1. ? worker.LogEval(std::vector<double>(recv+1, recv+D+1)) : -INFINITY;
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
        } else {
            if (mode == "unit") { unit(); unitChains(); }
            else if (mode == "fixed" || mode == "adaptive") { run(mode == "adaptive"); }
            else if (mode == "chains" || mode == "cold") { runChains(mode == "cold"); }
            else if (mode == "legacy") { runLegacy(); }
            else throw std::invalid_argument("unknown mode " + mode);
            std::vector<double> stop(size*(D+1), 0.); double recv[D+1];
            for (int i = 1; i < size; ++i) stop[i*(D+1)] = -1.;
            if (size > 1) MPI_Scatter(stop.data(), D+1, MPI_DOUBLE, recv, D+1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
    } catch (const std::exception& e) { std::cerr << "rank " << rank << ": " << e.what() << std::endl; MPI_Abort(MPI_COMM_WORLD, 1); }
    MPI_Finalize();
}
