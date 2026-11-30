// Check saved moments against actual cold states, including exchanges and repeated rejections.
#include <BAT/BCLog.h>
#include <BAT/BCModel.h>
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <vector>

typedef std::vector<double> Point;
typedef std::vector<std::vector<Point>> Traces; // per cold slot, in sweep order

static void check(bool ok, const char* reason)
{
    if (!ok) throw std::runtime_error(reason);
}

class Model : public BCModel {
public:
    Traces cold{2};
    std::vector<std::tuple<int, bool, Point>> moves;
    std::vector<Point> kernels;
    std::string save_after_reset;

    Model(bool pt, unsigned seed) : BCModel("history") {
        AddParameter("x", -8., 8.);
        AddParameter("y", -8., 8.);
        AddParameter("fixed", -1., 1.);
        GetParameter(2).Fix(.4);
        SetPriorConstantAll();
        AddObservable("x_squared", 0., 64.);
        SetNChains(2);
        if (pt) SetParallelTempering({1., 2., 6.}, 2, 2);
        SetProposeMultivariate(true);
        SetPreRunPolicy(kPreRunStaged, 7);
        SetScaleAdaptation(kScaleSmooth);
        SetNIterationsPreRunFactorized(15);
        SetNIterationsPreRunCheck(10);
        SetNIterationsPreRunMax(60);
        SetNIterationsRun(8);
        SetInitialPositionScheme(kInitRandomUniform);
        SetRandomSeed(seed);
    }

    double LogLikelihood(const Point& p) override {
        return -.5 * (p[0]*p[0] + p[1]*p[1] - 1.5*p[0]*p[1]);
    }

    void CalculateObservables(const Point& p) override {
        GetObservable(0) = p[0]*p[0];
        if (GetPreRunStatus().stage == "adapting" && GetCurrentChain() < cold.size())
            cold[GetCurrentChain()].push_back(p);
    }

    Point kernel() const {
        Point values{GetProposalFunctionDof(), double(GetMultivariateCovarianceUpdates())};
        for (const auto& scales : GetScaleFactors())
            values.insert(values.end(), scales.begin(), scales.end());
        for (const auto& matrix : fMultivariateProposalFunctionCovariance)
            for (int i = 0; i < matrix.GetNrows(); ++i)
                for (int j = 0; j < matrix.GetNcols(); ++j) values.push_back(matrix[i][j]);
        for (const auto& matrix : fMultivariateProposalFunctionCholeskyDecomposition)
            for (int i = 0; i < matrix.GetNrows(); ++i)
                for (int j = 0; j < matrix.GetNcols(); ++j) values.push_back(matrix[i][j]);
        return values;
    }

    void MCMCCurrentPointInterface(const Point& p, int chain, bool accepted) override {
        moves.emplace_back(chain, accepted, p);
        if (chain == 0) {
            const Point current = kernel();
            if (kernels.empty() || kernels.back() != current) kernels.push_back(current);
            if (!save_after_reset.empty() && GetCurrentIteration() == 10) {
                check(GetPreRunRValueHistorySamples() == 0, "stale snapshot immediately after reset");
                SaveProposalFunction(save_after_reset);
                save_after_reset.clear();
            }
        }
    }

    bool initialized() const { return !fMCMCStates.empty(); }
};

static Traces append(Traces first, const Traces& second)
{
    for (size_t c = 0; c < first.size(); ++c)
        first[c].insert(first[c].end(), second[c].begin(), second[c].end());
    return first;
}

// Two passes over raw samples. BAT's uncorrected legacy R is the square root of
// total sample variance divided by the pooled within-chain sample variance.
static Point referenceR(const Traces& traces)
{
    const size_t n = traces.at(0).size(), m = traces.size();
    check(m >= 2 && n >= 2, "insufficient reference data");
    Point result;
    for (unsigned p : {0u, 1u}) {
        double mean = 0., within = 0., total = 0.;
        for (const auto& chain : traces) {
            check(chain.size() == n, "unequal cold chain lengths");
            double chain_mean = 0.;
            for (const auto& point : chain) chain_mean += point[p];
            chain_mean /= n;
            mean += chain_mean / m;
            for (const auto& point : chain) within += std::pow(point[p] - chain_mean, 2);
        }
        for (const auto& chain : traces)
            for (const auto& point : chain) total += std::pow(point[p] - mean, 2);
        result.push_back(std::sqrt((total/(m*n-1)) / (within/(m*(n-1)))));
    }
    return result;
}

static void checkHistory(const Model& model, const Traces& expected)
{
    check(model.GetPreRunRValueHistorySamples() == expected.at(0).size(), "wrong cold samples per chain");
    const auto r = model.GetPreRunRValueHistory();
    check(r.size() == model.GetNParameters() && std::isnan(r[2]), "incorrect R parameters or fixed value");
    const Point reference = referenceR(expected);
    for (size_t p = 0; p < reference.size(); ++p)
        check(std::abs(r[p] - reference[p]) < 1.e-11, "saved R differs from raw cold draws");
}

static void checkSavedMoments(const std::string& path, const Traces& traces)
{
    std::ifstream input(path);
    std::string token;
    while (input >> token && token != "RVALUE_HISTORY") { }
    size_t cold, samples;
    bool corrected;
    check(bool(input >> cold >> samples >> corrected) && cold == traces.size() &&
          samples == traces.front().size() && !corrected, "incorrect R history header");
    for (size_t c = 0; c < cold; ++c) {
        size_t slot;
        check(bool(input >> token >> slot) && token == "RVALUE_MOMENTS" && slot == c, "wrong cold slot");
        for (size_t p = 0; p < traces[c].front().size(); ++p) {
            double mean = 0., m2 = 0., saved_mean, saved_m2;
            for (const auto& point : traces[c]) mean += point[p];
            mean /= samples;
            for (const auto& point : traces[c]) m2 += std::pow(point[p] - mean, 2);
            check(bool(input >> saved_mean >> saved_m2) && std::abs(saved_mean-mean) < 1.e-12 &&
                  std::abs(saved_m2-m2) < 1.e-11 * std::max(1., m2), "saved moments differ from raw cold draws");
        }
    }
}

static void exercise(bool pt)
{
    const std::string prefix = pt ? "history_pt_" : "history_standard_";
    const std::string first = prefix+"first.txt", next = prefix+"next.txt";
    Model trained(pt, 7951);
    trained.SetProposalFunctionOutput(first);
    trained.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(trained.cold[0].size() == 60, "initial settling or production entered R");
    checkHistory(trained, trained.cold);
    checkSavedMoments(first, trained.cold);
    if (!pt) {
        const std::string bad = prefix+"invalid.txt";
        {
            std::ifstream input(first);
            std::ofstream output(bad);
            std::string line;
            while (std::getline(input, line)) {
                if (line.find("RVALUE_MOMENTS 0 ") == 0) line = "RVALUE_MOMENTS 0 0 -1 0 1 0.4 0";
                output << line << '\n';
            }
        }
        Model invalid(false, 1234);
        invalid.ResumeProposalFunction(bad);
        bool rejected = false;
        try { invalid.MetropolisPreRun(); } catch (const std::runtime_error&) { rejected = true; }
        check(rejected && !invalid.initialized(), "negative central second moment reached initialization");
    }

    Model local(pt, 2781), pooled(pt, 2781);
    for (Model* model : {&local, &pooled}) {
        model->ResumeProposalFunction(first);
        model->SetNIterationsPreRunMax(30);
    }
    pooled.SetResumeRValueHistory();
    pooled.SetProposalFunctionOutput(next);
    local.MarginalizeAll(BCIntegrate::kMargMetropolis);
    pooled.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(local.moves == pooled.moves && local.cold == pooled.cold, "R history changed the seeded trajectory");
    check(local.kernels == pooled.kernels && pooled.kernels.front() == trained.kernel() &&
          pooled.kernels.size() > 1, "history changed the starting or adapted joint kernel");
    check(local.GetPreRunStatus().joint_scale_updates == pooled.GetPreRunStatus().joint_scale_updates &&
          pooled.GetPreRunStatus().joint_scale_updates == 3 && pooled.GetPreRunStatus().factorized_scale_updates == 0,
          "wrong smooth adaptation schedule");
    check(local.GetRValueParameters() == pooled.GetRValueParameters(), "history changed the current R stopping statistic");
    check(local.GetStatistics().n_samples == pooled.GetStatistics().n_samples &&
          pooled.GetStatistics().n_samples == 16, "diagnostic history entered posterior counts");
    const Traces combined = append(trained.cold, pooled.cold);
    checkHistory(local, local.cold);
    checkHistory(pooled, combined);
    checkSavedMoments(next, combined);

    // Place the legacy stopping threshold between the local and pooled R at
    // the first check. Substituting the pooled estimate would change the stop.
    Traces window = local.cold;
    for (auto& chain : window) chain.resize(10);
    const auto fresh_r = referenceR(window), pooled_r = referenceR(append(trained.cold, window));
    const double local_max = *std::max_element(fresh_r.begin(), fresh_r.end());
    const double history_max = *std::max_element(pooled_r.begin(), pooled_r.end());
    check(std::isfinite(local_max) && std::abs(local_max-history_max) > 1.e-6,
          "seed did not distinguish stopping diagnostics");
    Model legacy(pt, 2781), legacy_history(pt, 2781);
    for (Model* model : {&legacy, &legacy_history}) {
        model->ResumeProposalFunction(first);
        model->SetResumeRValueHistory(model == &legacy_history);
        model->SetPreRunPolicy(BCEngineMCMC::kPreRunLegacy);
        model->SetNIterationsPreRunMin(10);
        model->SetNIterationsPreRunMax(30);
        model->SetMinimumEfficiency(0.);
        model->SetMaximumEfficiency(1.);
        model->SetRValueParametersCriterion((local_max + history_max)/2.);
        model->MetropolisPreRun();
    }
    check((legacy.cold[0].size() == 10) == (local_max < history_max), "unexpected legacy stopping point");
    check(legacy.moves == legacy_history.moves && legacy.kernels == legacy_history.kernels &&
          legacy.GetNIterationsConvergenceGlobal() == legacy_history.GetNIterationsConvergenceGlobal(),
          "diagnostic history changed legacy stopping or proposals");

    Model fixed(pt, 875);
    fixed.LoadProposalFunction(next, 9);
    fixed.SetProposalFunctionOutput(prefix+"fixed.txt");
    fixed.MarginalizeAll(BCIntegrate::kMargMetropolis);
    checkHistory(fixed, combined);
    checkSavedMoments(prefix+"fixed.txt", combined);

    Model repeated(pt, 983);
    repeated.ResumeProposalFunction(prefix+"fixed.txt");
    repeated.SetResumeRValueHistory();
    repeated.SetNIterationsPreRunMax(30);
    repeated.MetropolisPreRun();
    checkHistory(repeated, append(combined, repeated.cold));

    Model reset(pt, 1257);
    reset.ResumeProposalFunction(next);
    reset.SetResumeRValueHistory();
    reset.SetNIterationsPreRunMax(30);
    reset.save_after_reset = prefix+"after_reset.txt";
    if (pt) reset.SetPTTemperatureAdaptation(true, 10, 1);
    else reset.SetPreRunCheckClear(1);
    reset.MetropolisPreRun();
    check(reset.save_after_reset.empty(), "missing snapshot between reset and next R check");
    Model between_checks(pt, 1284);
    if (pt) between_checks.SetParallelTempering(reset.GetTemperatures(), 2, 2);
    between_checks.LoadProposalFunction(prefix+"after_reset.txt", 0);
    between_checks.MetropolisPreRun();
    check(between_checks.GetPreRunRValueHistory().empty(), "intermediate cache retained old R history");
    Traces tail = reset.cold;
    for (auto& chain : tail)
        chain.erase(chain.begin(), chain.begin() + (pt ? 10 : 20));
    checkHistory(reset, tail);
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    try {
        BCLog::SetLogLevelScreen(BCLog::nothing);
        exercise(false);
        exercise(true);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
}
