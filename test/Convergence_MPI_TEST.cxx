// Numerical references and isolation of the two cold-chain checks.
#include <BAT/BCModel.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <cmath>
#include <fstream>
#include <iostream>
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
    // Thinning keeps every other draw: the ESS of the subsample cannot exceed the full one.
    std::vector<double> thinned;
    for (unsigned c = 0; c < 4; ++c)
        for (unsigned j = 0; j < 501; j += 2) thinned.push_back(x[c*501 + j]);
    const auto full = BCEngineMCMC::DiagnoseChains(x, 4), t = BCEngineMCMC::DiagnoseChains(thinned, 4);
    check(t.ess_bulk < full.ess_bulk && t.ess_tail < full.ess_tail, "thinning raised the ESS");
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
    // 6001 retained draws under a cap of 1000: stride 7, 857 kept, the first 2 skipped.
    bool ThinningLayout()
    {
        const auto b = PrepareDiagnosticDraws(12003);
        return b.stride == 7 && b.kept == 857 && b.offset == 2 && b.draws.size() == 2 &&
               b.draws[0].size() == 4*857 && b.draws[1].empty();
    }
};

static std::string read(const char* file)
{
    std::ifstream in(file);
    return std::string(std::istreambuf_iterator<char>(in), {});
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

    // A capped buffer diagnoses a thinned subsample, aligned to the end of each phase.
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
          capped_report.find("production,\"x\",4,857,2,7,")!=std::string::npos,
          "capped buffer did not thin, or thinned the production sample");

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
        std::cout << "Rank, folded rank, bulk/tail ESS and independent cold-chain phases passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        rc = 1;
    }
    MPI_Finalize();
    return rc;
}
