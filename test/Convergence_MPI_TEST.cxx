// Numerical references and isolation of the two cold-chain checks.
#include <BAT/BCModel.h>
#include <BAT/BCLog.h>
#include <TFile.h>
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

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rc = 0;
    try {
        BCLog::SetLogLevelScreen(BCLog::nothing);
        numerical();
        lifecycle();
        checkOutput();
        std::cout << "Rank, folded rank, bulk/tail ESS and independent cold-chain phases passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}
