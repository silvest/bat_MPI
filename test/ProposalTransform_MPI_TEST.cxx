// Proposal transforms (SetProposalTransform): local moves in log or logit coordinates.
//
// Three independent parameters with flat priors and known tempered posteriors:
//   a in [0, 1], likelihood exp(30 a): piled against its upper bound (logit);
//   b in [0, 1e7], log-normal likelihood: log b ~ N(T - 1, T) at temperature T (log);
//   c in [-5, 5], N(0, 1) likelihood: N(0, T) (linear, a control).
// Without the Jacobian in the acceptance, or with it tempered, the chains would sample
// other distributions (a piled at both bounds; mean of log b equal to 0 at every T).
// "config" checks the settings, the errors and the proposal cache on one rank.
#include <BAT/BCModel.h>
#include <BAT/BCDisjointFlatPrior.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

static void check(bool ok, const std::string& message)
{ if (!ok) throw std::runtime_error(message); }

template <class E, class F> static std::string throws(F f)
{
    try { f(); } catch (const E& e) { return e.what(); }
    return std::string();
}

static const double kappa = 30.;
static const unsigned D = 3;

class Model : public BCModel {
public:
    std::vector<std::vector<double> > sums; // per chain: a, [a > 0.99], log b, log^2 b, c, c^2
    unsigned samples = 0;
    explicit Model(bool disjoint = false) : BCModel("proposal_transform_test") {
        AddParameter("a", 0., 1.);
        AddParameter("b", 0., 1e7);
        AddParameter("c", -5., 5.);
        for (unsigned i = 0; i < D; ++i) GetParameter(i).SetPriorConstant();
        if (disjoint)
            GetParameter(2).SetPrior(std::make_shared<BCDisjointFlatPrior>(
                std::vector<std::pair<double, double> >{{-5., -1.}, {1., 5.}}));
    }
    double LogLikelihood(const std::vector<double>& p) override {
        check(p[0] > 0. && p[0] < 1. && p[1] > 0., "likelihood evaluated on a bound");
        const double y = std::log(p[1]);
        return kappa * p[0] - 0.5 * y * y - y - 0.5 * p[2] * p[2];
    }
    void MCMCUserIterationInterface() override {
        if (sums.empty()) sums.assign(GetNChains(), std::vector<double>(6, 0.));
        for (unsigned c = 0; c < GetNChains(); ++c) {
            const std::vector<double>& x = fMCMCStates[c].parameters;
            const double y = std::log(x[1]);
            const double v[6] = {x[0], x[0] > 0.99 ? 1. : 0., y, y * y, x[2], x[2] * x[2]};
            for (unsigned k = 0; k < 6; ++k) sums[c][k] += v[k];
        }
        ++samples;
    }
    bool untouched() const { return fMCMCStates.empty(); }
};

static void configure(Model& m, bool multivariate, bool pt, bool transforms = true)
{
    m.SetNChains(2);
    if (pt) m.SetParallelTempering({1., 2., 4.}, 2, 1);
    m.SetRandomSeed(13579);
    m.SetProposeMultivariate(multivariate);
    m.SetProposalFunctionDof(0.);
    m.SetNIterationsPreRunMin(2000);
    m.SetNIterationsPreRunMax(6000);
    m.SetNIterationsPreRunCheck(500);
    m.SetNIterationsPreRunFactorized(multivariate ? 1000 : 0);
    m.SetInitialPositionScheme(BCEngineMCMC::kInitRandomUniform);
    if (transforms) {
        m.SetProposalTransform("a", BCEngineMCMC::kProposalLogit);
        m.SetProposalTransform("b", BCEngineMCMC::kProposalLog);
    }
}

static void checkMoments(const Model& m)
{
    double worst_a = 0., worst_tail = 0., worst_y = 0., worst_c = 0.;
    for (unsigned c = 0; c < m.GetNChains(); ++c) {
        const double T = m.GetChainTemperature(c), k = kappa / T, n = m.samples;
        const std::vector<double>& s = m.sums[c];
        const double mean_a = 1. / (1. - std::exp(-k)) - 1. / k;
        const double tail = (1. - std::exp(-0.01 * k)) / (1. - std::exp(-k));
        const double mean_y = T - 1., var_y = s[3] / n - (s[2] / n) * (s[2] / n);
        worst_a = std::max(worst_a, std::abs(s[0] / n - mean_a));
        worst_tail = std::max(worst_tail, std::abs(s[1] / n - tail));
        worst_y = std::max(worst_y, std::max(std::abs(s[2] / n - mean_y), std::abs(var_y - T) / T));
        worst_c = std::max(worst_c, std::max(std::abs(s[4] / n), std::abs(s[5] / n - T) / T));
    }
    std::cout << "worst |mean a - exact| " << worst_a << ", |P(a > 0.99) - exact| " << worst_tail
              << ", log b mean or relative variance " << worst_y << ", c " << worst_c << std::endl;
    check(worst_a < 0.01, "mean of the logit parameter differs from the exact posterior");
    check(worst_tail < 0.04, "tail of the logit parameter differs from the exact posterior");
    check(worst_y < 0.15, "log b differs from the exact posterior");
    check(worst_c < 0.2, "the untransformed parameter differs from the exact posterior");
}

static std::string slurp(const std::string& file)
{
    std::ifstream in(file);
    std::stringstream s;
    s << in.rdbuf();
    return s.str();
}

struct Flat : BCModel {
    Flat(double lo = 0., double hi = 1.) : BCModel("transform_flat") {
        AddParameter("x", lo, hi);
        GetParameter(0).SetPriorConstant();
        SetNChains(1);
        SetRandomSeed(13579);
        SetInitialPositionScheme(kInitCenter);
        SetNIterationsPreRunFactorized(0);
        SetNIterationsPreRunMin(100);
        SetNIterationsPreRunMax(100);
        SetNIterationsPreRunCheck(50);
        SetNIterationsRun(100);
    }
    double LogLikelihood(const std::vector<double>&) override { return 0.; }
};

static void checkNarrowRanges()
{
    // Check both the zero-limit case and the ordinary positive log range.
    for (double lo : {0., 1.}) {
        Flat m(lo, 2.);
        m.SetProposalTransform("x", BCEngineMCMC::kProposalLog);
        m.InitializeProposalTransforms();
        const double expected = lo == 0. ? 1. : 1. - 2. * std::log(2.) * std::log(2.);
        check(std::abs(m.ProposalTransformVariance(0) - expected) < 1.e-14, "wrong log variance");
    }

    // Start directly with the joint proposal so that factorized moves cannot
    // mask a zero initial covariance.
    Flat joint(1., 1.000001);
    joint.SetProposeMultivariate(true);
    joint.SetProposalTransform("x", BCEngineMCMC::kProposalLog);
    joint.MarginalizeAll(BCIntegrate::kMargMetropolis);
    const double t = std::log(1.000001);
    check(std::abs(joint.ProposalTransformVariance(0) / (t * t / 12.) - 1.) < 1.e-10,
          "inaccurate variance for a narrow log range");
    check(joint.GetStatistics(0).variance[0] > 0., "joint log proposal never moved");

    // The 1% and 99% quantiles round to the endpoints in physical coordinates.
    Flat single(1., 1.00000000000001);
    single.SetProposeMultivariate(false);
    single.SetInitialScaleFactors({0.1});
    single.SetProposalTransform("x", BCEngineMCMC::kProposalLogit);
    single.MarginalizeAll(BCIntegrate::kMargMetropolis);
    check(std::abs(single.ProposalTransformWidth(0) - 2. * std::log(99.)) < 1.e-12,
          "inaccurate width for a narrow logit range");
    check(single.GetStatistics(0).variance[0] > 0., "factorized logit proposal never moved");
}

static void checkTreeRestart()
{
    struct Writer : Flat {
        // Record exactly [start, start + 1/4] with an interior final point.
        double ProposalFunction(unsigned, unsigned) override {
            return GetPhase() == kMainRun && GetCurrentIteration() == 1 ? 0.25 : 0.;
        }
    };
    for (double start : {0., 0.25}) {
        const std::string file = start == 0. ? "restart_bound.root" : "restart_interior.root";
        {
            Writer writer;
            writer.SetProposeMultivariate(false);
            writer.SetInitialPositions(std::vector<double>{start});
            writer.SetNIterationsPreRunMin(1);
            writer.SetNIterationsPreRunMax(1);
            writer.SetNIterationsRun(2);
            writer.WriteMarkovChain(file, "RECREATE", true, false);
            writer.MarginalizeAll(BCIntegrate::kMargMetropolis);
            writer.CloseOutputFile();
            check(writer.Getx(0, 0) == start + 0.25, "restart fixture must end inside the bounds");
        }
        Flat reader;
        reader.SetProposeMultivariate(true);
        reader.SetProposalTransform("x", BCEngineMCMC::kProposalLogit);
        const auto resume = [&] { reader.PrepareToContinueMarginalization(file, "", "", true, false); };
        if (start == 0.) {
            const std::string what = throws<std::runtime_error>(resume);
            check(what.find("proposal coordinate") != std::string::npos, "bound in earlier tree row: " + what);
        } else {
            resume();
            reader.MarginalizeAll(BCIntegrate::kMargMetropolis);
            check(reader.GetStatistics(0).n_samples == 2 + reader.GetNIterationsRun(), "interior tree did not continue");
        }
        std::remove(file.c_str());
    }
}

static void config()
{
    checkTreeRestart();
    checkNarrowRanges();

    // Settings
    {
        Model m;
        check(m.GetProposalTransform("a") == BCEngineMCMC::kProposalLinear, "default transform is not linear");
        m.SetProposalTransform("a", BCEngineMCMC::kProposalLogit);
        m.SetProposalTransform("b", BCEngineMCMC::kProposalLog);
        check(m.GetProposalTransform("a") == BCEngineMCMC::kProposalLogit && m.GetProposalTransforms().size() == 2,
              "transform not stored");
        m.SetProposalTransform("b", BCEngineMCMC::kProposalLinear);
        check(m.GetProposalTransforms().size() == 1, "linear does not remove a transform");
        check(!throws<std::invalid_argument>([&] { m.SetProposalTransform("", BCEngineMCMC::kProposalLog); }).empty(),
              "empty name accepted");
        Model copy;
        copy.SetPrecision(m);
        check(copy.GetProposalTransforms() == m.GetProposalTransforms(), "SetPrecision does not copy the transforms");
    }
    // Errors found at MCMC initialization, before any state exists
    const auto rejected = [](Model& m, const std::string& expected) {
        const std::string what = throws<std::invalid_argument>([&] { m.MetropolisPreRun(); });
        check(what.find(expected) != std::string::npos, "expected '" + expected + "', got '" + what + "'");
    };
    {
        Model m; configure(m, true, false);
        m.SetProposalTransform("nosuch", BCEngineMCMC::kProposalLog);
        rejected(m, "no parameter named 'nosuch'");
    }
    {
        Model m(true); configure(m, true, false);
        m.SetProposalTransform("c", BCEngineMCMC::kProposalLogit);
        rejected(m, "disjoint flat prior");
    }
    {
        Model m; configure(m, true, false);
        m.SetProposalTransform("c", BCEngineMCMC::kProposalLog);
        rejected(m, "needs a lower limit >= 0");
    }
    {
        Model m; configure(m, true, false);
        BCEngineMCMC::ModeJump A{"A", {0.}, {1.}}, B{"B", {5.}, {1.}};
        m.SetModeJumps({"b"}, {A, B}, 2.);
        rejected(m, "which mode jumps do not support");
    }
    {
        // A fixed parameter is ignored.
        Model m; configure(m, true, false);
        m.GetParameter(1).Fix(1.);
        m.SetNIterationsPreRunMax(2000);
        m.SetNIterationsPreRunMin(2000);
        m.SetNIterationsRun(10);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    }
    {
        // A start on a bound of a logit coordinate could never move.
        Model m; configure(m, true, false);
        m.SetInitialPositions(std::vector<std::vector<double> >(2, std::vector<double>{1., 1., 0.}));
        const std::string what = throws<std::runtime_error>([&] { m.MCMCInitialize(); });
        check(what.find("on a bound of its logit proposal coordinate") != std::string::npos, "start on a bound: " + what);
    }
    {
        // No changes once sampling has started.
        Model m; configure(m, true, false);
        m.MCMCInitialize();
        check(!throws<std::logic_error>([&] { m.SetProposalTransform("c", BCEngineMCMC::kProposalLogit); }).empty(),
              "transform changed after initialization");
        Model other; configure(other, true, false, false);
        check(!throws<std::logic_error>([&] { m.SetPrecision(other); }).empty(),
              "SetPrecision changed the transforms of a running engine");
    }
    // Proposal cache: the covariance is learnt in t, so only a run with the same transforms loads it.
    const std::string file = "proposal_transform.txt", linear = "proposal_transform_linear.txt";
    for (bool transforms : {true, false}) {
        Model m; configure(m, true, false, transforms);
        m.SetNIterationsRun(100);
        m.SetProposalFunctionOutput(transforms ? file : linear);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
    }
    const std::string text = slurp(file);
    check(text.rfind("BAT_MPI_PROPOSAL 5\n", 0) == 0 && text.find("\nTRANSFORMS 2 0 logit 1 log\n") != std::string::npos,
          "cache does not record the transforms:\n" + text.substr(0, 200));
    check(slurp(linear).find("TRANSFORMS") == std::string::npos, "a cache without transforms records some");
    {
        // Replace the last chain's position, immediately before the R-value history.
        const std::string bad = "proposal_transform_bound.txt";
        const auto end = text.find("\nRVALUE_HISTORY ");
        check(end != std::string::npos, "expected R-value history in the two-chain cache");
        std::ofstream(bad) << text.substr(0, text.rfind('\n', end - 1) + 1) << "0 1 0" << text.substr(end);
        Model m; configure(m, true, false);
        m.LoadProposalFunction(bad, 0);
        const std::string what = throws<std::runtime_error>([&] { m.MetropolisPreRun(); });
        check(what.find("proposal coordinate") != std::string::npos, "invalid saved position: " + what);
        check(m.untouched() && m.GetNIterationsPreRunFactorized() == 1000,
              "invalid saved position changed the engine before rejection");
        std::remove(bad.c_str());
        // Retrying on the same engine must work.
        m.LoadProposalFunction(file, 10);
        m.SetNIterationsRun(100);
        m.MarginalizeAll(BCIntegrate::kMargMetropolis);
        check(m.GetProposalFunctionLoaded(), "cache with the same transforms not loaded");
    }
    const auto mismatch = [](bool transforms, const std::string& input, const std::string& expected) {
        Model m; configure(m, true, false, transforms);
        m.LoadProposalFunction(input, 0);
        const std::string what = throws<std::runtime_error>([&] { m.MetropolisPreRun(); });
        check(what.find(expected) != std::string::npos, "cache mismatch: expected '" + expected + "', got '" + what + "'");
        check(m.untouched(), "a rejected cache left the model initialized");
    };
    mismatch(false, file, "parameter 'a' was proposed in the logit coordinate, this run proposes it in the linear one");
    mismatch(true, linear, "parameter 'a' was proposed in the linear coordinate, this run proposes it in the logit one");
    {
        Model m; configure(m, true, false, false);
        m.SetProposalTransform("a", BCEngineMCMC::kProposalLog);
        m.SetProposalTransform("b", BCEngineMCMC::kProposalLog);
        m.LoadProposalFunction(file, 0);
        const std::string what = throws<std::runtime_error>([&] { m.MetropolisPreRun(); });
        check(what.find("proposed in the logit coordinate, this run proposes it in the log one") != std::string::npos,
              "different transforms: " + what);
    }
    std::remove(file.c_str());
    std::remove(linear.c_str());
    std::cout << "PASS config" << std::endl;
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        const std::string scenario = argc > 1 ? argv[1] : "multivariate";
        check(scenario == "multivariate" || scenario == "factorized" || scenario == "pt" || scenario == "config",
              "unknown scenario");
        BCLog::SetLogLevelScreen(BCLog::nothing);
        if (scenario == "config") {
            check(size == 1, "config runs on one rank");
            config();
        } else if (rank) {
            Model m;
            std::vector<double> recv(D + 1);
            while (true) {
                MPI_Scatter(nullptr, D + 1, MPI_DOUBLE, recv.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                double value = recv[0] == 1. ? m.LogEval(std::vector<double>(recv.begin() + 1, recv.end())) : -INFINITY;
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
        } else {
            const bool multivariate = scenario != "factorized";
            Model m;
            configure(m, multivariate, scenario == "pt");
            const unsigned run = 40000;
            m.SetNIterationsRun(run);
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);
            check(m.samples == run, "wrong number of samples");
            std::cout << scenario << ": ";
            checkMoments(m);
            std::vector<double> stop((D + 1) * size, 0.), dummy(D + 1);
            for (int p = 1; p < size; ++p) stop[(D + 1) * p] = -1.;
            if (size > 1) MPI_Scatter(stop.data(), D + 1, MPI_DOUBLE, dummy.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            std::cout << "PASS " << scenario << std::endl;
        }
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << ": " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
}
