// Numerical references and isolation of the two cold-chain checks.
#include <BAT/BCModel.h>
#include <BAT/BCLog.h>
#include "../src/TargetConvergence.h"
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <mpi.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

static void check(bool ok, const char* message)
{
    if (!ok) throw std::runtime_error(message);
}

static std::vector<double> fixture(bool drift, bool scale)
{
    // Odd length and many ties. Reference: ArviZ rhat(method="rank"),
    // ess(method="bulk") and ess(method="tail", prob=.05).
    std::vector<double> x;
    unsigned long long state = 123;
    for (unsigned c = 0; c < 4; ++c)
        for (unsigned j = 0; j < 501; ++j) {
            state = (16807*state) % 2147483647;
            x.push_back((double(state%59)-29.)*(scale ? c+1 : 1) + (drift ? j/28 : 0));
        }
    return x;
}

static void numerical()
{
    auto x = fixture(false, false);
    auto d = BCEngineMCMC::DiagnoseChains(x, 4);
    check(d.Passed() && std::abs(d.rhat-1.0008443801125149)<1e-9 &&
          std::abs(d.ess_bulk-1955.6612512123)<1e-6 && std::abs(d.ess_tail-1997.3044186968)<1e-6,
          "rank diagnostics disagree with ArviZ");
    check(!BCEngineMCMC::DiagnoseChains(x, 4, 500).Passed(), "ignored ESS threshold");
    d = BCEngineMCMC::DiagnoseChains(fixture(true, false), 4);
    check(!d.Passed() && std::abs(d.rhat-1.04242003892)<1e-9 &&
          std::abs(d.ess_bulk-77.1817610776)<1e-6, "common drift missed");
    d = BCEngineMCMC::DiagnoseChains(fixture(false, true), 4);
    check(!d.Passed() && std::abs(d.rhat-1.18029663945)<1e-9 &&
          std::abs(d.ess_tail-74.974818631)<1e-6, "folded R-hat or tail ESS failed");
    check(!BCEngineMCMC::DiagnoseChains(x, 1).Passed() &&
          !BCEngineMCMC::DiagnoseChains({1.,2.,3.,4.}, 2).Passed(), "insufficient data passed");
    // A stride of two can hide disagreement on every skipped draw.
    std::vector<double> full;
    for (size_t i = 0; i < x.size(); ++i) {
        full.push_back(x[i] + (i < 501 ? 60. : 0.));
        full.push_back(x[i]);
    }
    check(!BCEngineMCMC::DiagnoseChains(full, 4).Passed(), "missed disagreement between draws");
    std::fill(x.begin(), x.begin()+501, 2.);
    check(BCEngineMCMC::DiagnoseChains(x, 4).reason=="stuck_chain", "one stuck chain passed");
    x[250] = std::numeric_limits<double>::quiet_NaN();
    check(BCEngineMCMC::DiagnoseChains(x, 4).reason=="nonfinite", "nonfinite draw passed");
}

class Model : public BCModel {
public:
    Model(unsigned production, bool pt = false) : BCModel("rank_check")
    {
        AddParameter("x", -5., 5.);
        AddParameter("fixed", -1., 1.);
        SetPriorConstantAll();
        GetParameter(1).Fix(.1);
        SetNChains(4);
        if (pt) SetParallelTempering({1.,2.}, 4, 2);
        SetInitialPositionScheme(kInitRandomPrior);
        SetNIterationsPreRunMax(500);
        SetNIterationsPreRunCheck(100);
        SetPreRunPolicy(kPreRunStaged, 16101);
        SetNLag(2);
        SetNIterationsRun(production);
        SetConvergenceChecks(16000, 100, "check_rank.csv");
        SetPreRunStatusOutput("check_status.csv");
        SetRandomSeed(81323);
    }
    double LogLikelihood(const std::vector<double>& p) override { return -.5*p[0]*p[0]; }
    unsigned callbacks = 0;
    void MCMCUserIterationInterface() override { ++callbacks; }
    // A settling window of 6001 retained draws under a cap of 1000.
    bool ThinningLayout()
    {
        const auto b = PrepareDiagnosticDraws(12003);
        return b.stride == 7 && b.kept == 857 && b.offset == 2 && b.draws.size() == 2 &&
               b.draws[0].size() == 4*857 && b.draws[1].empty();
    }
};

// Two free parameters separated by a fixed one exercise the temporary block
// layout and the selection of branches from a tree that also includes pre-run rows.
class OutputModel : public Model {
public:
    OutputModel() : Model(12003, true)
    {
        AddParameter("y", -5., 5.);
        SetPriorConstantAll();
        SetConvergenceChecks(16000, 100, "check_rank.csv", 1000);
    }
    double LogLikelihood(const std::vector<double>& p) override
    { return -.5*(p[0]*p[0] + p[2]*p[2]); }
    bool interrupt = false;
    void MCMCUserIterationInterface() override
    {
        ++callbacks;
        if (interrupt && callbacks == 6001)
            WriteMarkovChainRun(false); // simulate loss of the last retained sweep
    }
};

// HEPfit opens its output file after a successful warmup even when only
// histograms are requested. Its initializer then disables chain writing.
class HistogramModel : public OutputModel {
public:
    bool open_file = true;
    void InitializeMarkovChainTree(bool replace_tree, bool replace_file) override
    {
        if (open_file)
            OutputModel::InitializeMarkovChainTree(replace_tree, replace_file);
        WriteMarkovChainRun(false);
    }
};

static std::string read(const char* file)
{
    std::ifstream in(file);
    return std::string(std::istreambuf_iterator<char>(in), {});
}

// Exercise the inverse of RecordDiagnosticDraws with a nonzero offset,
// non-unit lag, a fixed parameter between free parameters and hot replicas.
class SettlingFixture : public OutputModel {
public:
    void save()
    {
        SetConvergenceChecks(83, 8, "", 16);
        WriteMarkovChain("check_thinned.root", "RECREATE", true, false);
        fWarmup.status.settling_sweeps = 183;
        auto b = PrepareDiagnosticDraws(83);
        check(b.offset == 2 && b.stride == 3 && b.kept == 13, "wrong fixture layout");
        fMCMCStates.resize(GetNChains());
        for (unsigned j = 0; j < 41; ++j) {
            for (unsigned c = 0; c < GetNChains(); ++c)
                fMCMCStates[c].parameters = {1000.*c + 102. + 2*j, .1, -3.};
            RecordDiagnosticDraws(b, j);
        }
        WriteFailedSettling(b);
    }
};

static void checkFailedSettling()
{
    SettlingFixture fixture;
    fixture.save();
    TFile file("check_thinned_failed_settling.root", "READ");
    TTree* tree = nullptr;
    file.GetObject("failed_settling", tree);
    check(tree && tree->GetEntries() == 4*13 && !tree->GetBranch("fixed") &&
          !file.Get("rank_check_mcmc"), "incorrect settling columns or chain count");
    unsigned chain = 0, sweep = 0;
    double x = 0., y = 0.;
    tree->SetBranchAddress("Chain", &chain);
    tree->SetBranchAddress("Iteration", &sweep);
    tree->SetBranchAddress("x", &x);
    tree->SetBranchAddress("y", &y);
    for (unsigned i = 0; i < 4*13; ++i) {
        check(tree->GetEntry(i) > 0 && chain == i%4 && sweep == 110 + 6*(i/4) &&
              x == 1000.*chain + sweep && y == -3., "settling draw or sweep changed");
    }
    for (const char* name : {"x", "y"}) {
        TH1D* hist = nullptr;
        file.GetObject(name, hist);
        check(hist && hist->Integral() == 4*13, "settling histogram lost draws");
    }
    file.Close();

    // A bad destination must not mask the failed check or prevent a restart.
    Model bad(2000);
    bad.SetConvergenceChecks(16);
    bad.SetProposalFunctionOutput("check_recovery.txt");
    std::remove("check_recovery.txt");
    bad.WriteMarkovChain("check_thinned_failed_settling.root/impossible.root", "RECREATE", true, false);
    bool stopped = false;
    try { bad.MarginalizeAll(BCIntegrate::kMargMetropolis); }
    catch (const std::runtime_error& e) {
        stopped = std::string(e.what()).find("settling failed") != std::string::npos;
    }
    check(stopped && !bad.callbacks && !read("check_recovery.txt").empty(),
          "file error masked settling failure or lost proposal");
}

static void checkOutput()
{
    OutputModel saved;
    saved.WriteMarkovChain("check_rank.root", "RECREATE", true, true);
    saved.MarginalizeAll(BCIntegrate::kMargMetropolis);
    saved.CloseOutputFile();
    const auto csv = read("check_rank.csv");
    check(saved.GetPreRunStatus().posterior_convergence_passed, "healthy ROOT-based check failed");
    TFile file("check_rank.root", "READ");
    TTree* tree = nullptr;
    file.GetObject("rank_check_mcmc", tree);
    check(tree && tree->GetEntries() > 4*6001, "expected pre-run and production draws");
    unsigned chain = 0;
    int phase = 0;
    double x = 0., y = 0.;
    tree->SetBranchAddress("Chain", &chain);
    tree->SetBranchAddress("Phase", &phase);
    tree->SetBranchAddress("x", &x);
    tree->SetBranchAddress("y", &y);
    std::vector<double> xs(4*6001), ys(4*6001);
    unsigned counts[4] = {};
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        check(tree->GetEntry(i) > 0, "cannot read saved sample");
        if (phase != BCEngineMCMC::kMainRun) continue;
        check(chain < 4 && counts[chain] < 6001, "unexpected hot chain or extra draw");
        const unsigned j = chain*6001 + counts[chain]++;
        xs[j] = x;
        ys[j] = y;
    }
    for (unsigned n : counts) check(n == 6001, "incomplete cold chain");
    file.Close();
    for (const char* name : {"x", "y"}) {
        const auto d = BCEngineMCMC::DiagnoseChains(name[0] == 'x' ? xs : ys, 4);
        std::ostringstream row;
        row << std::setprecision(17) << "production,\"" << name << "\",4,6001,2,1,"
            << d.rhat << ',' << d.ess_bulk << ',' << d.ess_tail << ',';
        check(csv.find(row.str()) != std::string::npos, "production differs from saved chain");
    }

    OutputModel unsaved;
    unsaved.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(read("check_rank.csv") == csv, "temporary storage changed production diagnostics");

    HistogramModel histograms;
    histograms.WriteMarkovChain("check_histograms.root", "RECREATE", true, false);
    histograms.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(histograms.GetMarkovChainTree() && !histograms.GetMarkovChainTree()->GetEntries() &&
          read("check_rank.csv") == csv, "histogram-only output changed production diagnostics");
    histograms.CloseOutputFile();

    HistogramModel missing;
    missing.open_file = false;
    missing.WriteMarkovChain("check_missing.root", "RECREATE", true, false);
    bool rejected = false;
    try { missing.MarginalizeAll(BCIntegrate::kMargMetropolis); }
    catch (const std::runtime_error& e) {
        rejected = std::string(e.what()).find("requested ROOT output") != std::string::npos;
    }
    check(rejected && !missing.callbacks && !missing.GetPreRunStatus().posterior_convergence_assessed,
          "failed output initialization silently switched to temporary storage");

    OutputModel incomplete;
    incomplete.WriteMarkovChain("check_incomplete.root", "RECREATE", true, false);
    incomplete.interrupt = true;
    bool stopped = false;
    try { incomplete.MarginalizeAll(BCIntegrate::kMargMetropolis); }
    catch (const std::runtime_error& e) {
        stopped = std::string(e.what()).find("Incomplete ROOT chain") != std::string::npos;
    }
    incomplete.CloseOutputFile();
    check(stopped && !incomplete.GetPreRunStatus().posterior_convergence_assessed &&
          read("check_rank.csv").find("production,") == std::string::npos,
          "incomplete output received a posterior verdict");
}

static void lifecycle()
{
    Model ok(12003, true);
    ok.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const auto& status = ok.GetPreRunStatus();
    check(status.settling_check_passed && status.posterior_convergence_assessed &&
          status.posterior_convergence_passed, "healthy run failed");
    check(ok.callbacks == 6001 && ok.GetStatistics().n_samples == 4*6001, "incorrect production sample");
    const auto report = read("check_rank.csv");
    check(report.find("settling,\"x\",4,8000,2,1,")!=std::string::npos &&
          report.find("production,\"x\",4,6001,2,1,")!=std::string::npos &&
          report.find("fixed")==std::string::npos, "wrong window, lag, temperature or parameters");

    // Only the discarded settling check may use a subsample.
    Model capped(12003, true);
    bool rejected = false;
    try { capped.SetConvergenceChecks(16000, 100, "check_rank.csv", 199); }
    catch (const std::invalid_argument&) { rejected = true; }
    check(rejected, "cap below twice the ESS target accepted");
    capped.SetConvergenceChecks(16000, 100, "check_rank.csv", 1000);
    check(capped.ThinningLayout(), "wrong thinning layout");
    capped.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const auto& thinned = capped.GetPreRunStatus();
    const auto capped_report = read("check_rank.csv");
    check(thinned.settling_check_passed && thinned.posterior_convergence_passed &&
          capped.callbacks == 6001 && capped.GetStatistics().n_samples == 4*6001 &&
          capped_report.find("settling,\"x\",4,1000,2,8,")!=std::string::npos &&
          capped_report.find("production,\"x\",4,6001,2,1,")!=std::string::npos &&
          capped_report.substr(capped_report.find("production,")) == report.substr(report.find("production,")),
          "settling cap changed production results");

    Model bad(16);
    bad.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const auto& fail = bad.GetPreRunStatus();
    check(fail.settling_check_passed && fail.posterior_convergence_assessed &&
          !fail.posterior_convergence_passed && bad.callbacks==8, "production inherited a settling pass");

    Model short_window(2000);
    short_window.SetConvergenceChecks(16);
    short_window.SetProposalFunctionOutput("check_proposal.txt");
    std::remove("check_proposal.txt");
    bool stopped = false;
    try { short_window.MarginalizeAll(BCIntegrate::kMargMetropolis); }
    catch (const std::runtime_error&) { stopped = true; }
    const auto& blocked = short_window.GetPreRunStatus();
    check(stopped && blocked.settling_check_assessed && !blocked.settling_check_passed &&
          !blocked.posterior_convergence_assessed && short_window.callbacks==0 &&
          !read("check_proposal.txt").empty(), "failed settling did not stop safely");

    Model reload(14000);
    reload.LoadProposalFunction("check_proposal.txt", 16101);
    reload.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(reload.GetPreRunStatus().proposal_loaded && reload.GetPreRunStatus().settling_check_passed &&
          reload.GetPreRunStatus().posterior_convergence_passed, "reloaded proposal skipped checks");
    reload.ResetResults();
    check(!reload.GetPreRunStatus().posterior_convergence_assessed, "stale verdict survived reset");
}

// An explicit target lets finite nuisance diagnostics warn, but never hides
// chain disagreement, frozen nuisances, or a changing marginal.
class PolicyFixture : public Model {
public:
    PolicyFixture() : Model(1002)
    {
        AddParameter("y", -5., 5.);
        SetPriorConstantAll();
        SetProductionPolicy(settings());
    }
    static ProductionPolicy settings()
    {
        ProductionPolicy policy;
        policy.targets.emplace_back("x");
        policy.targets.back().bins = 10;
        policy.check_interval = 1002;
        policy.max_iterations = 3006;
        return policy;
    }
    void evaluate(const std::vector<double>& x, const std::vector<double>& y, unsigned checkNumber,
                  bool production = true)
    {
        ValidateProductionPolicy();
        DiagnosticDraws b;
        b.capacity = b.kept = x.size()/4;
        b.draws = {x, {}, y};
        fMCMCCurrentIteration = int(checkNumber * 1002);
        AssessDiagnosticDraws(b, production);
    }
    void validate() { ValidateProductionPolicy(); }
};

static void testRegions()
{
    using namespace BATTarget;
    Policy policy;
    policy.scale_tolerance = .05;
    const Regions pooled(Counts(20,1), -10., 1.);
    auto split = pooled;
    auto compare = [&](const Regions& ref, const Regions& other) {
        Stability s;
        s.compare(ref, ref, other, policy, "time");
        return s;
    };
    split.one = {-10., -4., -3., 10.};
    auto narrow = compare(pooled, split);
    check(narrow.topology && !narrow.incompatible && narrow.passed(), "one-bin fragmentation vetoed");
    check(!compare(split, pooled).passed(), "pooled components were merged");
    split.one = {-10., -4., -2., 10.};
    check(compare(pooled, split).incompatible, "material split ignored");
    auto shifted = split;
    shifted.one = {-10., 1., 3., 10.};
    check(!compare(split, shifted).passed(), "movement of internal endpoints ignored");
    split = pooled;
    split.two = {-10., -.5, .5, 10.};
    check(!compare(pooled, split).passed() && compare(pooled, split).zero_changed,
          "one-bin change in zero inclusion ignored");
    const Regions edge(Counts(20,1), 1., 1.);
    auto other = edge;
    other.two.front() = 0.;
    auto ambiguous = compare(edge, other);
    check(ambiguous.passed() && ambiguous.zeroWarning() && ambiguous.zero_split == "time",
          "zero flip at the one-bin boundary blocked acceptance");
    auto beyond = edge;
    beyond.two.front() = 1.5;
    check(!compare(beyond, other).passed(), "zero flip outside the boundary band accepted");
    other.one.front() += 3.;
    check(!compare(edge, other).passed(), "zero warning hid a separate interval failure");
    split.two = {-9., 9.};
    check(!compare(pooled, split).passed() && compare(pooled, split).scale_gap > .05,
          "scale bound change ignored");
    Target target("x");
    target.lower = -1.;
    target.upper = 1.;
    target.bins = 2;
    Values draws(200, 0.25);
    draws[0] = 2.;
    auto tail = Histograms(draws, 2, target).assess(policy, {});
    check(tail.outside == 1 && tail.passed(), "isolated outlier blocked production");
    std::fill_n(draws.begin(), 20, 2.);
    auto clipped = Histograms(draws, 2, target).assess(policy, {});
    check(clipped.clipped && !clipped.passed(), "clipped 95% region accepted");
}

static void testPartitions()
{
    using namespace BATTarget;
    const auto groups = nuisancePartitions({{"a",{0,1,2,3}}, {"b",{3,2,1,0}}, {"c",{1,0,3,2}}});
    check(groups.size()==1 && groups.begin()->first==Partition({0,1,2,3}),
          "permuted or reversed partitions counted twice");
    const auto odd = nuisancePartitions({{"a",{0,1,2,3,4}}, {"b",{4,3,2,1,0}}, {"c",{0,2,1,3,4}}});
    check(odd.size()==2 && odd.count({0,1,3,4}) && odd.count({0,2,3,4}),
          "odd partition lost the identity of the omitted chain");

    // Both time halves have 68.5% in bin one. Chains 0,1 have 70% and
    // chains 2,3 have 67%, so one nuisance partition moves a 68% endpoint.
    Values x, y;
    for (unsigned c=0; c<4; ++c) {
        for (unsigned j=0; j<1000; ++j) {
            double noise = ((79*j+17*c)%997)/997.;
            x.push_back(((37*j)%100 < (c<2 ? 70u : 67u) ? 1.1 : 2.1) + .5*noise);
            y.push_back((c<2 ? -2. : 2.) + noise);
        }
    }
    auto policy = PolicyFixture::settings();
    auto& t = policy.targets.front();
    t.bins = 2;
    t.lower = 1.;
    t.upper = 3.;
    policy.ess_advisory = true;
    Histograms h(x,4,t);
    const auto first = h.assess(policy, groups);
    check(!first.passed() && first.confirmation=="pending" && first.failed_partitions==1 &&
          first.partitions==1 && first.isolated==groups.begin()->first, "missing pending split");
    auto rotated = nuisancePartitions({{"a",{0,2,1,3}}});
    check(h.assess(policy, rotated).passed(), "balanced split failed");
    const auto next = h.assess(policy, rotated, first.isolated);
    check(!next.passed() && next.confirmation=="confirmed" && next.partitions==2 &&
          next.failed_partitions==1, "nuisance reordering silently cleared a failed split");
    check(h.assess(policy, groups, first.isolated).partitions==1, "duplicate confirmation");
    const Values same(x.begin(), x.begin()+1000);
    Values balanced;
    for (int i=0; i<4; ++i) balanced.insert(balanced.end(), same.begin(), same.end());
    const auto recovered = Histograms(balanced,4,t).assess(policy, {}, first.isolated);
    check(recovered.passed() && recovered.confirmation=="cleared" && recovered.isolated.empty(),
          "cleared partition continued blocking production");

    PolicyFixture model;
    model.SetProductionPolicy(policy);
    model.evaluate(x,y,1);
    check(model.GetPreRunStatus().production_decision=="continue" &&
          read("check_rank.csv").find(",pending,0 1 / 2 3")!=std::string::npos, "lost recheck state");
    model.evaluate(x,balanced,2);
    check(model.GetPreRunStatus().production_decision=="continue" &&
          read("check_rank.csv").find(",confirmed,")!=std::string::npos, "missing confirmation");
    model.evaluate(balanced,balanced,3);
    check(model.GetPreRunStatus().production_accepted &&
          read("check_rank.csv").find(",cleared,")!=std::string::npos, "failed to recover");
    model.SetProductionPolicy(policy);
    model.evaluate(x,y,3);
    check(model.GetPreRunStatus().production_decision=="limit_reached" &&
          read("check_rank.csv").find(",unconfirmed,")!=std::string::npos,
          "first nuisance failure at cap must remain unconfirmed");
    model.SetProductionPolicy(policy);
    model.evaluate(x,balanced,1);
    check(model.GetPreRunStatus().production_accepted, "stale partition survived reset");
}

static void testPolicy()
{
    auto x = fixture(false,false), drift = fixture(true,false);
    PolicyFixture model;
    auto policy = PolicyFixture::settings();
    model.evaluate(x,drift,1);
    check(model.GetPreRunStatus().production_decision=="continue" &&
          read("check_rank.csv").find("continue,0,") != std::string::npos,
          "changing disconnected intervals passed despite stable target rank");
    // Coarsen this deliberately flat fixture to isolate the nuisance and ESS decisions.
    policy.targets[0].bins = 2;
    model.SetProductionPolicy(policy);
    model.evaluate(x,drift,0,false);
    check(model.GetPreRunStatus().settling_check_passed, "nuisance blocked settling");
    model.evaluate(x,drift,1);
    auto s = model.GetPreRunStatus();
    check(s.production_accepted && !s.posterior_convergence_passed && s.nuisance_failures == 1 &&
          s.production_decision == "accepted_with_warnings", "wrong marginal or joint verdict");
    model.SetProductionPolicy(policy);
    model.evaluate(drift,x,1);
    check(model.GetPreRunStatus().production_decision=="continue" &&
          !model.GetPreRunStatus().posterior_convergence_assessed, "premature verdict");
    model.evaluate(drift,x,2);
    check(model.GetPreRunStatus().production_decision=="continue", "moving chains retuned before cap");
    model.evaluate(drift,x,3);
    check(model.GetPreRunStatus().production_decision=="retune", "target disagreement ignored at cap");
    model.SetProductionPolicy(policy);
    model.evaluate(drift,x,1);
    model.evaluate(drift,x,2);
    model.evaluate(x,x,3);
    check(model.GetPreRunStatus().production_accepted, "early disagreement prevented recovery");
    model.SetProductionPolicy(policy);
    model.SetConvergenceChecks(16000,1000);
    model.evaluate(x,x,1);
    check(model.GetPreRunStatus().production_decision=="continue","short ESS did not extend");
    model.evaluate(x,x,3);
    check(model.GetPreRunStatus().production_decision=="limit_reached","budget not respected");
    policy.ess_advisory = true;
    model.SetProductionPolicy(policy);
    model.evaluate(x,x,1);
    check(model.GetPreRunStatus().production_accepted && !model.GetPreRunStatus().posterior_convergence_passed,
          "advisory ESS policy ignored");
    auto frozen = x;
    std::fill(frozen.begin(),frozen.begin()+501,2.);
    model.evaluate(x,frozen,2);
    check(model.GetPreRunStatus().production_decision=="retune","stuck nuisance treated as advisory");
    frozen[1] = std::numeric_limits<double>::quiet_NaN();
    model.evaluate(x,frozen,3);
    check(model.GetPreRunStatus().production_decision=="invalid","nonfinite nuisance treated as advisory");
    for (auto name : {"fixed", "unknown", "x"}) {
        auto wrong = policy;
        wrong.targets.emplace_back(name);
        model.SetProductionPolicy(wrong);
        bool rejected = false;
        try { model.validate(); }
        catch (const std::invalid_argument&) { rejected = true; }
        check(rejected, "invalid target accepted");
    }
}

// Exercise ROOT while it is still live, temporary storage with a partial
// block at the first checkpoint, and a memory-only buffer larger than that
// checkpoint. A reference run with the same seed must give identical draws.
static void testExtension()
{
    std::string reference;
    std::vector<double> saved;
    for (unsigned mode = 0; mode < 4; ++mode) {
        OutputModel m;
        if (mode) {
            m.SetNIterationsRun(401); // not a multiple of the lag
            m.SetConvergenceChecks(16000,500,"check_rank.csv",mode==3 ? 10000 : 1000);
            auto policy = PolicyFixture::settings();
            policy.check_interval = 11602;
            policy.max_iterations = 12003;
            policy.targets[0].lower = -5.;
            policy.targets[0].upper = 5.;
            policy.interval_tolerance = 1.;
            m.SetProductionPolicy(policy);
        }
        if (mode < 2) m.WriteMarkovChain("check_extend.root","RECREATE",true,false);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        const auto& s = m.GetPreRunStatus();
        check(m.callbacks==6001 && m.GetStatistics().n_samples==4*6001,"lost or duplicated retained draws");
        if (mode) {
            check(s.production_checks==2 && s.production_sweeps==12003 && s.production_accepted,
                  "extension failed to recover");
            const auto report = read("check_rank.csv");
            const auto finalRows = report.substr(report.find("production,"));
            if (mode == 1) reference = finalRows;
            else check(finalRows == reference,"checkpoint storage changed production diagnostics");
        }
        if (mode < 2) {
            m.CloseOutputFile();
            TFile file("check_extend.root","READ");
            TTree* tree = nullptr;
            file.GetObject("rank_check_mcmc",tree);
            check(tree && tree->GetEntries()==4*6001,"checkpoint duplicated ROOT entries");
            double x=0., y=0.;
            tree->SetBranchAddress("x",&x);
            tree->SetBranchAddress("y",&y);
            for (Long64_t i=0; i<tree->GetEntries(); ++i) {
                check(tree->GetEntry(i)>0,"cannot read extended chain");
                if (!mode) { saved.push_back(x); saved.push_back(y); }
                else check(saved.at(2*i)==x && saved.at(2*i+1)==y, "extension changed the chain trajectory");
            }
        }
    }
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rc = 0;
    try {
        BCLog::SetLogLevelScreen(BCLog::nothing);
        numerical();
        lifecycle();
        checkFailedSettling();
        checkOutput();
        testRegions();
        testPartitions();
        testPolicy();
        testExtension();
        std::cout << "Rank, folded rank, bulk/tail ESS and independent cold-chain phases passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}
