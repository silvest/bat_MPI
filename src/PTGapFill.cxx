// Gap filling for parallel tempering (SetPTGapFill).
//
// A BCDisjointFlatPrior has zero density in the gaps between its intervals, at every
// temperature: tempering flattens only the likelihood. With many such parameters,
// replicas then keep their sectors at every temperature, and only dedicated moves
// (interval jumps) can change them. Gap filling gives the hot replicas a different
// prior instead. At temperature index t the replica samples
//
//   pi_t(x) ~ L(x)^(1/T_t) p(fold(x)) w_t^n(x),
//
// where n(x) counts the filled coordinates strictly inside a gap and fold(x) moves each
// of them to the nearest edge of an adjacent interval. Since the prior of a filled
// parameter is flat on its intervals, p(fold(x)) is its value on the intervals, and the
// density inside a gap is w_t times that. With w_0 = 0 the cold target is the posterior.
//
// Detailed balance. Local moves, interval jumps and reseeding are Metropolis steps (or
// copies) within one pi_t, and use that replica's own log prior. An exchange of the
// states x_a and x_b between indices a and b is a Metropolis step on the product of the
// targets: its log ratio is
//   (1/T_a - 1/T_b) (logL(x_b) - logL(x_a)) + n(x_b) (log w_a - log w_b)
//                                           + n(x_a) (log w_b - log w_a),
// since p(fold(x)) cancels. A state with n > 0 never enters an index with w = 0. The
// normalization of each pi_t cancels in every ratio, so the pi_t need not be normalized.
//
// Evaluation. Inside a gap the model's own prior is zero, and BCModel::LogProbabilityNN
// skips the likelihood there. Such points are therefore sent to the MPI workers with
// evaluation code kGapFillEvaluation, answered by the likelihood alone
// (LogLikelihoodForGapFill), and rank 0 adds log p(fold(x)) + n(x) log w_t.
#include "BCEngineMCMC.h"
#include "BCDisjointFlatPrior.h"
#include "BCLog.h"
#include "BCParameter.h"

#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

void BCEngineMCMC::SetPTGapFill(const std::vector<double>& weights, const std::vector<std::string>& parameters)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure gap filling before MCMC initialization");
    if (!weights.empty()) {
        if (weights.front() != 0.)
            throw std::invalid_argument("Gap filling needs weight 0 at the first temperature (T = 1), "
                                        "so that the cold chains sample the true prior");
        bool positive = false;
        for (size_t t = 0; t < weights.size(); ++t) {
            if (!std::isfinite(weights[t]) || weights[t] < 0. || weights[t] > 1.)
                throw std::invalid_argument("Gap-filling weights must lie in [0, 1]");
            if (t && weights[t] < weights[t - 1])
                throw std::invalid_argument("Gap-filling weights must not decrease with the temperature index");
            positive |= weights[t] > 0.;
        }
        if (!positive)
            throw std::invalid_argument("Gap filling needs at least one positive weight; pass empty weights to disable it");
    } else if (!parameters.empty())
        throw std::invalid_argument("Gap-filling parameters were given without weights");
    GapFilling previous = fGapFill;
    fGapFill.weights = weights;
    fGapFill.names = parameters;
    fGapFill.parameters.clear();
    fGapFill.intervals.clear();
    // Check the parameters now if they already exist; MCMC initialization checks again.
    if (!weights.empty() && GetNParameters()) {
        try {
            FindGapFillParameters(fGapFill.names, fGapFill.parameters, fGapFill.intervals);
        } catch (...) {
            fGapFill = previous;
            throw;
        }
    }
}

void BCEngineMCMC::SetPTGapFillOutput(const std::string& filename)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure gap-filling output before MCMC initialization");
    fGapFill.output = filename;
}

double BCEngineMCMC::LogLikelihoodForGapFill(const std::vector<double>&)
{
    throw std::logic_error("Gap filling needs the log-likelihood alone: this engine does not override "
                           "LogLikelihoodForGapFill() (BCModel does)");
}

void BCEngineMCMC::FindGapFillParameters(const std::vector<std::string>& names, std::vector<unsigned>& parameters,
        std::vector<std::vector<std::pair<double, double> > >& intervals) const
{
    parameters.clear();
    intervals.clear();
    const unsigned n = GetNParameters();
    std::vector<bool> requested(n, names.empty());
    for (const std::string& name : names) {
        unsigned p = 0;
        while (p < n && GetParameter(p).GetName() != name) ++p;
        if (p == n)
            throw std::invalid_argument("Gap filling: no parameter named '" + name + "'");
        if (requested[p])
            throw std::invalid_argument("Gap filling: parameter '" + name + "' is listed twice");
        requested[p] = true;
    }
    for (unsigned p = 0; p < n; ++p) {
        if (!requested[p])
            continue;
        const BCParameter& parameter = GetParameter(p);
        const BCDisjointFlatPrior* prior = dynamic_cast<const BCDisjointFlatPrior*>(parameter.GetPrior().get());
        std::vector<std::pair<double, double> > overlapping;
        if (prior) {
            const double lo = parameter.GetLowerLimit(), hi = parameter.GetUpperLimit();
            for (const auto& interval : prior->GetIntervals()) // sorted by the prior
                if (std::min(interval.second, hi) > std::max(interval.first, lo))
                    overlapping.push_back(interval);
        }
        if (parameter.Fixed() || overlapping.size() < 2) {
            if (!names.empty())
                throw std::invalid_argument("Gap filling: parameter '" + parameter.GetName() + "' is " +
                    (parameter.Fixed() ? std::string("fixed")
                                       : std::string("not a parameter with a disjoint flat prior of two or more "
                                                     "intervals within its limits")));
            continue;
        }
        parameters.push_back(p);
        intervals.push_back(overlapping);
    }
    if (parameters.empty())
        throw std::invalid_argument("Gap filling was requested, but no free parameter has a disjoint flat prior "
                                    "with two or more intervals within its limits");
}

void BCEngineMCMC::InitializeGapFill()
{
    GapFilling& G = fGapFill;
    G.phases.clear();
    G.active = false;
    G.parameters.clear();
    G.intervals.clear();
    G.path.clear();
    if (G.weights.empty()) {
        // Do not leave a previous run's statistics next to this run's diagnostics.
        if (!fPTDiagnostics.prefix.empty()) std::remove((fPTDiagnostics.prefix + "pt_gap_fill.csv").c_str());
        return;
    }
    if (!GetParallelTempering())
        throw std::invalid_argument("Gap filling needs parallel tempering with at least two temperatures");
    if (G.weights.size() != fPT.temperatures.size())
        throw std::invalid_argument(Form("Gap filling needs one weight per temperature: %u weights for %u temperatures",
                                         unsigned(G.weights.size()), unsigned(fPT.temperatures.size())));
    FindGapFillParameters(G.names, G.parameters, G.intervals);
    G.path = !G.output.empty() ? G.output
        : (!fPTDiagnostics.prefix.empty() ? fPTDiagnostics.prefix + "pt_gap_fill.csv" : std::string());
    std::ostringstream w;
    w.imbue(std::locale::classic());
    for (size_t t = 0; t < G.weights.size(); ++t) w << (t ? ":" : "") << G.weights[t];
    BCLog::OutSummary(Form(" --> Gap filling in hot replicas: %u parameters, gap weight per temperature %s%s%s.",
        unsigned(G.parameters.size()), w.str().data(), G.path.empty() ? "" : "; statistics in ", G.path.data()));
}

unsigned BCEngineMCMC::CountGapCoordinates(const std::vector<double>& x, std::vector<double>* folded) const
{
    const GapFilling& G = fGapFill;
    if (folded) *folded = x;
    unsigned n = 0;
    for (size_t i = 0; i < G.parameters.size(); ++i) {
        const unsigned p = G.parameters[i];
        const double v = x.at(p);
        const std::vector<std::pair<double, double> >& in = G.intervals[i];
        for (size_t k = 0; k + 1 < in.size(); ++k)
            if (v > in[k].second && v < in[k + 1].first) {
                ++n;
                // Both edges lie within the limits, since both intervals overlap them.
                if (folded) (*folded)[p] = v - in[k].second <= in[k + 1].first - v ? in[k].second : in[k + 1].first;
                break;
            }
    }
    return n;
}

double BCEngineMCMC::GapFillLogWeight(unsigned chain) const
{
    const double w = fGapFill.weights.at(chain / GetNColdChains());
    return w > 0. ? std::log(w) : -std::numeric_limits<double>::infinity();
}

double BCEngineMCMC::GapFillEvaluationCode(unsigned chain, const std::vector<double>& x)
{
    if (fGapFill.weights.empty())
        return 1.;
    std::vector<double> folded;
    if (!CountGapCoordinates(x, &folded))
        return 1.;
    if (!(fGapFill.weights.at(chain / GetNColdChains()) > 0.))
        return 0.;
    // Outside the support for another reason (say, an unfilled parameter in its own
    // gap): reject without evaluating the likelihood, as LogEval() would. The prior
    // may depend on GetCurrentChain(): select this replica first, whatever the caller.
    UpdateChainIndex(chain);
    return std::isfinite(LogAPrioriProbability(folded)) ? kGapFillEvaluation : 0.;
}

void BCEngineMCMC::GapFillSplit(unsigned chain, const std::vector<double>& x, double code, double value,
                                double& prior, double& likelihood, double& probability)
{
    UpdateChainIndex(chain); // the prior may depend on GetCurrentChain()
    if (code == kGapFillEvaluation) {
        std::vector<double> folded;
        const unsigned n = CountGapCoordinates(x, &folded);
        prior = LogAPrioriProbability(folded) + n * GapFillLogWeight(chain);
        likelihood = value;
        probability = prior + likelihood;
    } else {
        prior = LogAPrioriProbability(x);
        likelihood = value - prior;
        probability = value;
    }
}

double BCEngineMCMC::GapFillPriorShift(const std::vector<double>& x, unsigned from, unsigned to) const
{
    if (fGapFill.weights.empty())
        return 0.;
    const double wf = fGapFill.weights.at(from / GetNColdChains()), wt = fGapFill.weights.at(to / GetNColdChains());
    if (wf == wt)
        return 0.;
    const unsigned n = CountGapCoordinates(x);
    if (!n)
        return 0.;
    if (wf == 0.)
        throw std::logic_error("A replica at a temperature without gap filling has a coordinate inside a gap");
    return wt > 0. ? n * (std::log(wt) - std::log(wf)) : -std::numeric_limits<double>::infinity();
}

void BCEngineMCMC::EvaluateInitialPoint(unsigned chain)
{
    ThreadLocalStorage& s = fMCMCThreadLocalStorage[chain];
    // A random start on a bound of a transformed coordinate is drawn again.
    if (FindProposalTransformBound(s.parameters) < GetNParameters()) {
        s.log_prior = s.log_likelihood = s.log_probability = -std::numeric_limits<double>::infinity();
        return;
    }
    const double code = GapFillEvaluationCode(chain, s.parameters);
    if (code == 1.) {
        LogEval(s.parameters);
        return;
    }
    if (code == 0.) {
        s.log_prior = s.log_likelihood = s.log_probability = -std::numeric_limits<double>::infinity();
        return;
    }
    GapFillSplit(chain, s.parameters, code, LogLikelihoodForGapFill(s.parameters),
                 s.log_prior, s.log_likelihood, s.log_probability);
}

void BCEngineMCMC::FoldLoadedGapPositions(std::vector<std::vector<double> >& positions) const
{
    // A proposal cache saved by a run with gap filling may start hot replicas inside a
    // gap. Saved positions are only initial guesses: where this run does not fill that
    // gap (gap filling off, another parameter list, or weight 0 at that slot), start
    // from the nearest edge instead of failing at the first evaluation.
    std::vector<unsigned> filled;
    std::vector<std::vector<std::pair<double, double> > > unused;
    if (!fGapFill.weights.empty() && fGapFill.weights.size() == fPT.temperatures.size())
        FindGapFillParameters(fGapFill.names, filled, unused);
    const unsigned ladders = GetNColdChains();
    unsigned moved = 0, replicas = 0;
    for (unsigned c = 0; c < positions.size(); ++c) {
        const bool hot = !filled.empty() && c / ladders < fGapFill.weights.size() && fGapFill.weights[c / ladders] > 0.;
        bool any = false;
        for (unsigned p = 0; p < GetNParameters() && p < positions[c].size(); ++p) {
            const BCDisjointFlatPrior* prior = GetContiguousProposalPrior(p);
            if (!prior || (hot && std::binary_search(filled.begin(), filled.end(), p)))
                continue;
            double& x = positions[c][p];
            const std::vector<std::pair<double, double> >& in = prior->GetIntervals(); // sorted
            for (size_t k = 0; k + 1 < in.size(); ++k)
                if (x > in[k].second && x < in[k + 1].first) {
                    const double lower = in[k].second, upper = in[k + 1].first;
                    const BCParameter& parameter = GetParameter(p);
                    // The nearest edge within the limits (the limits exclude neither, as a rule).
                    double edge = x - lower <= upper - x ? lower : upper;
                    if (!parameter.IsWithinLimits(edge)) edge = edge == lower ? upper : lower;
                    if (parameter.IsWithinLimits(edge)) { x = edge; ++moved; any = true; }
                    break;
                }
        }
        replicas += any;
    }
    if (moved)
        BCLog::OutSummary(Form(" --> Gap filling: %u saved coordinates of %u replicas lay inside gaps this run does not "
                               "fill there; they start from the nearest interval edge.", moved, replicas));
}

void BCEngineMCMC::BeginGapFillPhase(const std::string& phase)
{
    GapFilling& G = fGapFill;
    if (G.weights.empty() || G.parameters.empty()) return;
    if (G.active) EndGapFillPhase();
    for (auto it = G.phases.begin(); it != G.phases.end(); ++it)
        if (it->name == phase) { G.phases.erase(it); break; }
    GapFillPhase record;
    record.name = phase;
    record.counts.assign(fPT.temperatures.size(), GapFillCounts());
    G.phases.push_back(record);
    G.active = true;
}

void BCEngineMCMC::EndGapFillPhase()
{
    GapFilling& G = fGapFill;
    if (!G.active) return;
    G.active = false;
    const GapFillPhase& phase = G.phases.back();
    std::ostringstream f;
    f.imbue(std::locale::classic());
    f << std::setprecision(3);
    for (size_t t = 0; t < phase.counts.size(); ++t) {
        const GapFillCounts& k = phase.counts[t];
        f << (t ? " " : "") << (k.replica_sweeps ? double(k.sweeps_in_gap) / k.replica_sweeps : 0.);
    }
    BCLog::OutSummary(Form(" --> Gap filling (%s): fraction of replica sweeps with a coordinate inside a gap, "
                           "per temperature index: %s.", phase.name.data(), f.str().data()));
    if (!G.path.empty()) WritePTGapFillStatistics(G.path);
}

void BCEngineMCMC::RecordGapFillSweep()
{
    GapFilling& G = fGapFill;
    if (G.weights.empty() || G.parameters.empty()) return;
    if (!G.active) // a sampling loop outside the named phases
        BeginGapFillPhase(fMCMCPhase == kMainRun ? "production" : "prerun");
    GapFillPhase& phase = G.phases.back();
    ++phase.sweeps;
    const unsigned ladders = GetNColdChains();
    for (unsigned c = 0; c < fMCMCNChains; ++c) {
        const unsigned n = CountGapCoordinates(fMCMCStates[c].parameters);
        GapFillCounts& k = phase.counts[c / ladders];
        ++k.replica_sweeps;
        if (n) ++k.sweeps_in_gap;
        k.gap_coordinates += n;
    }
    const unsigned every = fPTDiagnostics.prefix.empty() ? 1000u : fPTDiagnostics.checkpoint_sweeps;
    if (!G.path.empty() && phase.sweeps % every == 0)
        WritePTGapFillStatistics(G.path);
}

std::vector<BCEngineMCMC::GapFillCounts> BCEngineMCMC::GetPTGapFillStatistics(const std::string& phase) const
{
    for (const auto& record : fGapFill.phases)
        if (record.name == phase) return record.counts;
    return std::vector<GapFillCounts>();
}

void BCEngineMCMC::WritePTGapFillStatistics(const std::string& filename) const
{
    const GapFilling& G = fGapFill;
    const std::string tmp = filename + ".tmp";
    {
        std::ofstream out(tmp.c_str(), std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot open gap-filling statistics: " + tmp);
        out.imbue(std::locale::classic());
        out << std::setprecision(17);
        out << "phase,sweeps,temperature_index,temperature,weight,replica_sweeps,sweeps_in_gap,"
               "fraction_in_gap,mean_gap_coordinates\n";
        for (const auto& phase : G.phases)
            for (size_t t = 0; t < phase.counts.size(); ++t) {
                const GapFillCounts& k = phase.counts[t];
                out << phase.name << ',' << phase.sweeps << ',' << t << ','
                    << (t < fPT.temperatures.size() ? fPT.temperatures[t] : 1.) << ','
                    << (t < G.weights.size() ? G.weights[t] : 0.) << ',' << k.replica_sweeps << ','
                    << k.sweeps_in_gap << ',';
                if (k.replica_sweeps)
                    out << double(k.sweeps_in_gap) / k.replica_sweeps << ','
                        << double(k.gap_coordinates) / k.replica_sweeps << '\n';
                else
                    out << "nan,nan\n";
            }
        out.flush();
        if (!out) throw std::runtime_error("Cannot write gap-filling statistics: " + tmp);
    }
    if (std::rename(tmp.c_str(), filename.c_str()) != 0)
        throw std::runtime_error("Cannot replace gap-filling statistics: " + filename);
}
