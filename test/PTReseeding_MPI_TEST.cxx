// Prerun-only reseeding of PT replicas stuck in a bad basin, on a toy target with
// two basins separated by a likelihood wall that no local move can cross.
//   unit     : direct checks of the copy (state, covariance x T ratio, Cholesky) and phase guards
//   fixed    : full MPI run on a fixed ladder; control run without reseeding stays stuck
//   adaptive : the same with temperature adaptation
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
        InitializePTReseeding();
    }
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
    TwoBasin off; check(!off.GetPTPreRunReseeding(), "reseeding must be disabled by default");
    bool late = false; try { m.SetPTPreRunReseeding(false); } catch (const std::logic_error&) { late = true; }
    check(late, "reseeding reconfigured after initialization");
    bool invalid = false; try { off.SetPTPreRunReseeding(true, -1.); } catch (const std::invalid_argument&) { invalid = true; }
    check(invalid, "negative threshold accepted");
    std::cout << "PASS unit: copy, covariance/Cholesky scaling, cascade, accumulation, phase guards, defaults" << std::endl;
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
static void identities(const std::string& prefix)
{
    std::map<std::string, std::vector<std::map<std::string, std::string>>> at;
    for (const auto& r : rows(prefix + "pt_states.csv")) at[r.at("phase") + ":" + r.at("sweep")].push_back(r);
    for (auto boundary : {std::make_pair("prerun:600", "warmup:0"), std::make_pair("warmup:200", "production:0")}) {
        const auto& before = at[boundary.first]; const auto& after = at[boundary.second];
        check(before.size() == 8 && after.size() == 8, std::string("missing trace at ") + boundary.first);
        for (unsigned c = 0; c < 8; ++c)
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
            if (mode == "unit") unit();
            else if (mode == "fixed" || mode == "adaptive") { run(mode == "adaptive"); }
            else throw std::invalid_argument("unknown mode " + mode);
            std::vector<double> stop(size*(D+1), 0.); double recv[D+1];
            for (int i = 1; i < size; ++i) stop[i*(D+1)] = -1.;
            if (size > 1) MPI_Scatter(stop.data(), D+1, MPI_DOUBLE, recv, D+1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
    } catch (const std::exception& e) { std::cerr << "rank " << rank << ": " << e.what() << std::endl; MPI_Abort(MPI_COMM_WORLD, 1); }
    MPI_Finalize();
}
