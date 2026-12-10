// Gap crossing for disjoint flat priors in many dimensions.
//
// Each of D parameters has the sign-gap prior [-1.5,-0.5] U [0.5,1.5] and an
// independent Gaussian likelihood, so the exact posterior probability of each
// sign is known. Every chain starts with all signs negative. With proposals in
// the gap-free coordinate the chains must flip every sign and reproduce the
// exact sign probabilities; with steps in the original coordinate a joint
// proposal in D dimensions essentially never crosses a gap of width 1.
#include <BAT/BCModel.h>
#include <BAT/BCDisjointFlatPrior.h>
#include <BAT/BCLog.h>
#include <mpi.h>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

static void check(bool ok, const std::string& message)
{ if (!ok) throw std::runtime_error(message); }

static const unsigned D = 20;
static const double sigma = 0.5;
static double center(unsigned i) { return i % 2 ? -0.2 : 0.8; }

static double Phi(double z) { return 0.5 * std::erfc(-z / std::sqrt(2.)); }
static double exactPositive(unsigned i)
{
    const double m = center(i);
    const double plus = Phi((1.5 - m) / sigma) - Phi((0.5 - m) / sigma);
    const double minus = Phi((-0.5 - m) / sigma) - Phi((-1.5 - m) / sigma);
    return plus / (plus + minus);
}

static void checkContiguousMap()
{
    // Unequal widths and an unsorted input.
    BCDisjointFlatPrior p({{2., 2.5}, {-1., 0.}, {0.5, 1.}});
    check(p.GetContiguousLower() == 0. && std::abs(p.GetContiguousUpper() - 2.) < 1e-15
          && std::abs(p.GetSupportWidth() - 2.) < 1e-15, "wrong contiguous range");
    const double xs[] = {-1., -0.3, 0., 0.5, 0.75, 1., 2., 2.2, 2.5};
    const double us[] = {0., 0.7, 1., 1., 1.25, 1.5, 1.5, 1.7, 2.};
    for (unsigned k = 0; k < 9; ++k)
        check(std::abs(p.ToContiguous(xs[k]) - us[k]) < 1e-14, "wrong contiguous coordinate");
    for (double x : {-0.9, -0.01, 0.6, 0.99, 2.01, 2.49})
        check(std::abs(p.FromContiguous(p.ToContiguous(x)) - x) < 1e-14, "contiguous map does not invert");
    // Joints map to the upper end of the lower interval; gaps and outside clamp.
    check(p.FromContiguous(1.) == 0. && p.FromContiguous(1.5) == 1., "wrong joint convention");
    check(p.ToContiguous(0.2) == 1. && p.ToContiguous(1.7) == 1.5, "gap point not moved down");
    check(p.ToContiguous(-5.) == 0. && p.ToContiguous(9.) == p.GetContiguousUpper(), "outside point not clamped");
    check(p.FromContiguous(-3.) == -1. && p.FromContiguous(3.) == 2.5, "contiguous coordinate not clamped");
    // Intervals far from the origin: the coordinate must resolve the narrow ones.
    BCDisjointFlatPrior far({{-1e16, -1e16 + 2}, {0., 2.}});
    for (double x : {0.25, 0.75, 1.5})
        check(far.FromContiguous(far.ToContiguous(x)) == x, "contiguous map loses precision far from the origin");
}

class SignModel : public BCModel {
public:
    std::vector<std::vector<double> > positive; // per chain and parameter
    std::vector<std::vector<unsigned> > flips;
    std::vector<std::vector<double> > last;
    unsigned samples = 0;
    unsigned long long evaluations = 0;
    // wide: the prior's lower interval reaches far below the parameter limits,
    // so only [-1.5,-0.5] U [0.5,1.5] can be accepted, as in the other scenarios.
    explicit SignModel(bool wide = false) : BCModel("disjoint_proposal_test") {
        for (unsigned i = 0; i < D; ++i) {
            AddParameter("c" + std::to_string(i), -1.5, 1.5);
            GetParameter(i).SetPrior(std::make_shared<BCDisjointFlatPrior>(
                std::vector<std::pair<double, double> >{{wide ? -1e6 : -1.5, -0.5}, {0.5, 1.5}}));
        }
    }
    double LogLikelihood(const std::vector<double>& p) override {
        double l = 0.;
        for (unsigned i = 0; i < D; ++i) {
            check(std::abs(p[i]) >= 0.5 && std::abs(p[i]) <= 1.5, "likelihood evaluated in a gap");
            l -= 0.5 * std::pow((p[i] - center(i)) / sigma, 2);
        }
        return l;
    }
    double LogEval(const std::vector<double>& p) override { ++evaluations; return BCModel::LogEval(p); }
    void MCMCUserIterationInterface() override {
        const unsigned n = GetNChains();
        if (positive.empty()) {
            positive.assign(n, std::vector<double>(D, 0.));
            flips.assign(n, std::vector<unsigned>(D, 0));
            last.assign(n, std::vector<double>(D, 0.));
        }
        for (unsigned c = 0; c < n; ++c)
            for (unsigned i = 0; i < D; ++i) {
                const double x = fMCMCStates[c].parameters[i];
                check(std::abs(x) >= 0.5 && std::abs(x) <= 1.5, "stored sample in a gap");
                positive[c][i] += x > 0.;
                if (samples && (x > 0.) != (last[c][i] > 0.)) ++flips[c][i];
                last[c][i] = x;
            }
        ++samples;
    }
};

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    try {
        const std::string scenario = argc > 1 ? argv[1] : "multivariate";
        check(scenario == "multivariate" || scenario == "factorized" || scenario == "pt"
              || scenario == "limits", "unknown scenario");
        SignModel m(scenario == "limits");
        const bool factorized = scenario == "factorized" || scenario == "limits";
        BCLog::SetLogLevelScreen(BCLog::nothing);
        if (rank) {
            std::vector<double> recv(D + 1);
            while (true) {
                MPI_Scatter(nullptr, D + 1, MPI_DOUBLE, recv.data(), D + 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
                if (recv[0] == -1.) break;
                double value = recv[0] == 1. ? m.LogEval(std::vector<double>(recv.begin() + 1, recv.end())) : -INFINITY;
                MPI_Gather(&value, 1, MPI_DOUBLE, nullptr, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
            }
        } else {
            checkContiguousMap();
            const unsigned chains = 4;
            m.SetNChains(chains);
            if (scenario == "pt")
                m.SetParallelTempering({1., 2., 4.}, chains, 1);
            m.SetRandomSeed(24681);
            m.SetProposeMultivariate(!factorized);
            m.SetProposalFunctionDof(0.);
            m.SetNIterationsPreRunMin(4000);
            m.SetNIterationsPreRunMax(6000);
            m.SetNIterationsPreRunCheck(500);
            m.SetNIterationsPreRunFactorized(factorized ? 0 : 1000);
            // One joint proposal per sweep against D coordinate proposals: run the
            // multivariate cases longer, for a comparable number of evaluations.
            const unsigned run = factorized ? 20000 : 200000;
            m.SetNIterationsRun(run);
            // All signs negative: crossing every gap is required.
            m.SetInitialPositions(std::vector<std::vector<double> >(m.GetNChains(), std::vector<double>(D, -1.)));
            m.MarginalizeAll(BCIntegrate::kMargMetropolis);

            check(m.samples == run, "wrong number of samples");
            double worst = 0.;
            unsigned fewest = ~0u;
            for (unsigned i = 0; i < D; ++i) {
                double pooled = 0.;
                for (unsigned c = 0; c < chains; ++c) {
                    pooled += m.positive[c][i];
                    fewest = std::min(fewest, m.flips[c][i]);
                }
                pooled /= chains * m.samples;
                worst = std::max(worst, std::abs(pooled - exactPositive(i)));
            }
            if (factorized) {
                // Steps are scaled by the allowed width within the limits, so the
                // wide prior of "limits" adapts exactly like the narrow one. Scaled by
                // the whole union, the factors would shrink to ~1e-6 and the prerun
                // would not converge.
                for (const auto& chain : m.GetScaleFactors())
                    for (double f : chain)
                        check(f > 0.1, "factorized step not scaled to the support within the limits");
                check(m.GetNIterationsPreRun() < 6000, "prerun did not converge");
            }
            std::cout << scenario << ": fewest sign flips of a parameter in a cold chain " << fewest
                      << ", worst |P(c>0) - exact| " << worst << std::endl;
            check(fewest >= 20, "a cold chain did not cross a gap repeatedly");
            check(worst < 0.04, "sign probabilities differ from the exact posterior");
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
