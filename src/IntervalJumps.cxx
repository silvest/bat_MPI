// Interval-jump ("sign-flip") Metropolis move for parameters with disjoint flat priors.
//
// A local random walk crosses from one interval of a BCDisjointFlatPrior to another
// only through the gap-free coordinate, i.e. through the joint of two intervals,
// where the likelihood of a real fit is often small (|c| at its lower bound). In many
// dimensions chains then keep their sign sectors for the whole run, at every
// temperature, since parallel tempering flattens only the likelihood. This move
// proposes the corresponding point of another interval directly.
//
// Detailed balance. For a block B of parameters and targets j_q (q in B), the
// proposal x -> y moves every q in B from its interval k_q to j_q by an affine map
// T_{k j} between intervals of equal width:
//   mirror:    T_{kj}(x) = a_j + (b_k - x),     translate: T_{kj}(x) = a_j + (x - a_k).
// Both have |Jacobian| 1, and T_{jk} o T_{kj} = identity because the widths are equal.
// Widths may differ by a relative 1e-9 (rounding in the prior definition): the maps then
// use the smallest width w in both directions, x -> a_j + (w - (x - a_k)) or
// a_j + (x - a_k), and reject points more than w from a_k, which have no partner, so the
// map remains an exact bijection (to rounding) between [a_k, a_k + w] and [a_j, a_j + w].
// The block size, the block and the targets are drawn uniformly and independently of
// the position within the intervals, so the reverse move y -> x (same block, targets
// k_q) has the same probability: q(x, y) = q(y, x). The Metropolis ratio of the
// replica's tempered target therefore satisfies detailed balance. Attempting the
// move with a fixed probability per sweep is a state-independent mixture with the
// identity, and the composition with local moves and exchanges preserves every
// tempered target. Intervals that do not overlap the parameter limits are never
// chosen: that set is fixed, so the choice stays symmetric. A target that leaves the
// limits within an overlapping interval has zero target density and is rejected.
#include "BCEngineMCMC.h"
#include "BCDisjointFlatPrior.h"
#include "BCLog.h"
#include "BCParameter.h"

#include <TString.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

namespace {
std::string quote(const std::string& value)
{
    std::string result = "\"";
    for (char c : value) { if (c == '"') result += '"'; result += c; }
    return result + '"';
}
}

void BCEngineMCMC::SetIntervalJumps(bool enabled, double probability, unsigned max_block, IntervalJumpMap map)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure interval jumps before MCMC initialization");
    if (enabled) {
        // Probability 1 is excluded: where local moves never change sector and every
        // jump is accepted (a symmetric two-sector target), the sector would alternate
        // deterministically from sweep to sweep, and an even lag (SetNLag) would then
        // keep a single sector. Any probability below 1 makes the jump step aperiodic.
        if (!std::isfinite(probability) || probability <= 0. || probability >= 1.)
            throw std::invalid_argument("Interval jumps need a probability per sweep in (0, 1); with probability 1 "
                                        "deterministic sector flips can synchronize with the lag (SetNLag)");
        if (!max_block)
            throw std::invalid_argument("Interval jumps need a maximum block size of at least 1");
        if (map != kIntervalJumpMirror && map != kIntervalJumpTranslate)
            throw std::invalid_argument("Unknown interval-jump map");
        // Check the prior layouts now if the parameters already exist; MCMC
        // initialization checks again, after any later change of priors or limits.
        if (GetNParameters()) {
            std::vector<unsigned> parameters;
            std::vector<std::vector<std::pair<double, double> > > intervals;
            FindIntervalJumpParameters(parameters, intervals);
        }
    }
    fIntervalJumps.enabled = enabled;
    fIntervalJumps.probability = probability;
    fIntervalJumps.max_block = max_block;
    fIntervalJumps.map = map;
}

void BCEngineMCMC::SetIntervalJumpOutput(const std::string& filename)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure interval-jump output before MCMC initialization");
    fIntervalJumps.output = filename;
}

double BCEngineMCMC::IntervalJumpTarget(double x, const std::pair<double, double>& from,
        const std::pair<double, double>& to, double width, IntervalJumpMap map)
{
    // For x >= from.first the offset is exact to rounding and never negative. Points
    // beyond the common width (in an interval wider than it, within the tolerance)
    // have no partner in the narrowest interval: jumps from them are rejected, and no
    // jump lands there, so the restricted map stays a bijection with unit Jacobian.
    const double t = x - from.first;
    if (!(t >= 0. && t <= width))
        return std::numeric_limits<double>::quiet_NaN();
    const double y = to.first + (map == kIntervalJumpMirror ? width - t : t);
    return y >= to.first && y <= to.second ? y : std::numeric_limits<double>::quiet_NaN();
}

void BCEngineMCMC::FindIntervalJumpParameters(std::vector<unsigned>& parameters,
        std::vector<std::vector<std::pair<double, double> > >& intervals) const
{
    parameters.clear();
    intervals.clear();
    for (unsigned p = 0; p < GetNParameters(); ++p) {
        const BCParameter& parameter = GetParameter(p);
        if (parameter.Fixed())
            continue;
        const BCDisjointFlatPrior* prior = dynamic_cast<const BCDisjointFlatPrior*>(parameter.GetPrior().get());
        if (!prior)
            continue;
        const double lo = parameter.GetLowerLimit(), hi = parameter.GetUpperLimit();
        std::vector<std::pair<double, double> > overlapping;
        for (const auto& interval : prior->GetIntervals()) // sorted by the prior
            if (std::min(interval.second, hi) > std::max(interval.first, lo))
                overlapping.push_back(interval);
        if (overlapping.size() < 2)
            continue; // nothing to jump to within the limits
        double wmin = std::numeric_limits<double>::infinity(), wmax = 0.;
        for (const auto& interval : overlapping) {
            wmin = std::min(wmin, interval.second - interval.first);
            wmax = std::max(wmax, interval.second - interval.first);
        }
        if (wmax - wmin > 1e-9 * wmax)
            throw std::invalid_argument(Form("Interval jumps need intervals of equal width, so that the affine map "
                "between them has unit Jacobian and the proposal is symmetric; parameter %s has %u intervals within "
                "its limits with widths from %.17g to %.17g. Change its prior or limits, or disable interval jumps.",
                parameter.GetName().data(), unsigned(overlapping.size()), wmin, wmax));
        parameters.push_back(p);
        intervals.push_back(overlapping);
    }
    if (parameters.empty())
        throw std::invalid_argument("Interval jumps were requested, but no free parameter has a disjoint flat prior "
                                    "with two or more intervals within its limits");
}

void BCEngineMCMC::InitializeIntervalJumps()
{
    IntervalJumping& J = fIntervalJumps;
    J.phases.clear();
    J.active = false;
    J.parameters.clear();
    J.intervals.clear();
    J.path.clear();
    if (!J.enabled) {
        // Do not leave a previous run's statistics next to this run's diagnostics.
        if (!fPTDiagnostics.prefix.empty()) std::remove((fPTDiagnostics.prefix + "pt_interval_jumps.csv").c_str());
        return;
    }
    FindIntervalJumpParameters(J.parameters, J.intervals);
    J.path = !J.output.empty() ? J.output
        : (!fPTDiagnostics.prefix.empty() ? fPTDiagnostics.prefix + "pt_interval_jumps.csv" : std::string());
    BCLog::OutSummary(Form(" --> Interval jumps: probability %g per sweep and replica, blocks of 1 to %u, %s map, %u eligible parameters%s%s.",
        J.probability, std::min<unsigned>(J.max_block, J.parameters.size()),
        J.map == kIntervalJumpMirror ? "mirror" : "translate", unsigned(J.parameters.size()),
        J.path.empty() ? "" : "; statistics in ", J.path.data()));
}

void BCEngineMCMC::BeginIntervalJumpPhase(const std::string& phase)
{
    IntervalJumping& J = fIntervalJumps;
    if (!J.enabled || J.parameters.empty()) return;
    if (J.active) EndIntervalJumpPhase();
    const unsigned slots = fPT.temperatures.empty() ? 1 : fPT.temperatures.size();
    for (auto it = J.phases.begin(); it != J.phases.end(); ++it)
        if (it->name == phase) { J.phases.erase(it); break; }
    IntervalJumpPhase record;
    record.name = phase;
    record.counts.assign(size_t(slots) * GetNParameters(), IntervalJumpCounts());
    J.phases.push_back(record);
    J.active = true;
}

void BCEngineMCMC::EndIntervalJumpPhase()
{
    IntervalJumping& J = fIntervalJumps;
    if (!J.active) return;
    J.active = false;
    const IntervalJumpPhase& phase = J.phases.back();
    unsigned long long attempts = 0, accepted = 0, cold_attempts = 0, cold_accepted = 0;
    const size_t npar = GetNParameters();
    for (size_t i = 0; i < phase.counts.size(); ++i) {
        attempts += phase.counts[i].attempts;
        accepted += phase.counts[i].accepted;
        if (i < npar) {
            cold_attempts += phase.counts[i].attempts;
            cold_accepted += phase.counts[i].accepted;
        }
    }
    BCLog::OutSummary(Form(" --> Interval jumps (%s): %llu parameter attempts, %llu accepted (%.3g%%); at T=1: %llu, %llu accepted (%.3g%%).",
        phase.name.data(), attempts, accepted, attempts ? 100. * accepted / attempts : 0.,
        cold_attempts, cold_accepted, cold_attempts ? 100. * cold_accepted / cold_attempts : 0.));
    if (!J.path.empty()) WriteIntervalJumpStatistics(J.path);
}

std::vector<BCEngineMCMC::IntervalJumpCounts> BCEngineMCMC::GetIntervalJumpStatistics(const std::string& phase) const
{
    for (const auto& record : fIntervalJumps.phases)
        if (record.name == phase) return record.counts;
    return std::vector<IntervalJumpCounts>();
}

void BCEngineMCMC::WriteIntervalJumpStatistics(const std::string& filename) const
{
    const IntervalJumping& J = fIntervalJumps;
    const std::string tmp = filename + ".tmp";
    {
        std::ofstream out(tmp.c_str(), std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot open interval-jump statistics: " + tmp);
        out.imbue(std::locale::classic());
        out << std::setprecision(17);
        out << "phase,sweeps,parameter_index,parameter,temperature_index,temperature,attempts,accepted,"
               "acceptance_rate,invalid_proposals,nonfinite_evaluations,block_attempts,block_accepted\n";
        const unsigned npar = GetNParameters();
        for (const auto& phase : J.phases) {
            const unsigned slots = npar ? phase.counts.size() / npar : 0;
            for (unsigned t = 0; t < slots; ++t)
                for (unsigned p : J.parameters) {
                    const IntervalJumpCounts& n = phase.counts[size_t(t) * npar + p];
                    out << phase.name << ',' << phase.sweeps << ',' << p << ',' << quote(GetParameter(p).GetName())
                        << ',' << t << ',' << (t < fPT.temperatures.size() ? fPT.temperatures[t] : 1.) << ','
                        << n.attempts << ',' << n.accepted << ',';
                    if (n.attempts) out << double(n.accepted) / n.attempts;
                    else out << "nan";
                    out << ',' << n.invalid << ',' << n.nonfinite << ',' << n.block_attempts << ','
                        << n.block_accepted << '\n';
                }
        }
        out.flush();
        if (!out) throw std::runtime_error("Cannot write interval-jump statistics: " + tmp);
    }
    if (std::rename(tmp.c_str(), filename.c_str()) != 0)
        throw std::runtime_error("Cannot replace interval-jump statistics: " + filename);
}

void BCEngineMCMC::ProposeIntervalJumps()
{
    IntervalJumping& J = fIntervalJumps;
    if (!J.enabled || J.parameters.empty()) return;
    if (!J.active) // a sampling loop outside the named phases
        BeginIntervalJumpPhase(fMCMCPhase == kMainRun ? "production" : "prerun");
    IntervalJumpPhase& phase = J.phases.back();
    ++phase.sweeps;
    ProposeIntervalJumpsInPhase(phase);
    const unsigned every = fPTDiagnostics.prefix.empty() ? 1000u : fPTDiagnostics.checkpoint_sweeps;
    if (!J.path.empty() && phase.sweeps % every == 0)
        WriteIntervalJumpStatistics(J.path);
}

void BCEngineMCMC::ProposeIntervalJumpsInPhase(IntervalJumpPhase& phase)
{
    IntervalJumping& J = fIntervalJumps;
    const unsigned npar = GetNParameters(), nj = J.parameters.size(), group = GetNColdChains();
    const unsigned max_block = std::min(J.max_block, nj);
    std::vector<unsigned> order(nj);
    std::vector<unsigned> pending;                                // replicas with a valid proposal
    std::vector<std::vector<unsigned> > blocks(fMCMCNChains);     // indices into J.parameters
    std::vector<double> code(fMCMCNChains, 0.);                  // MPI evaluation code per replica
    for (unsigned c = 0; c < fMCMCNChains; ++c) {
        ThreadLocalStorage& tls = fMCMCThreadLocalStorage[c];
        if (tls.rng->Rndm() >= J.probability)
            continue;
        // Block: size uniform in 1..max_block, then a uniform subset (partial Fisher-Yates).
        const unsigned m = max_block > 1 ? 1 + tls.rng->Integer(max_block) : 1;
        for (unsigned i = 0; i < nj; ++i) order[i] = i;
        for (unsigned i = 0; i < m; ++i)
            std::swap(order[i], order[i + tls.rng->Integer(nj - i)]);
        blocks[c].assign(order.begin(), order.begin() + m);

        std::vector<double>& x = tls.parameters;
        x = fMCMCStates[c].parameters;
        bool valid = true;
        for (unsigned i : blocks[c]) {
            const unsigned p = J.parameters[i];
            const std::vector<std::pair<double, double> >& in = J.intervals[i];
            const unsigned n = in.size();
            unsigned k = n;
            for (unsigned r = 0; r < n; ++r)
                if (in[r].first <= x[p] && x[p] <= in[r].second) { k = r; break; }
            // Draw the target even for an invalid state, so random-number use does not depend on it.
            const unsigned draw = tls.rng->Integer(n - 1);
            if (k == n) { valid = false; continue; }
            const unsigned j = draw < k ? draw : draw + 1;
            // Map over the common (smallest) width in both directions, so that the map
            // from j back to k inverts this one to rounding even when the widths differ
            // within the tolerance.
            double width = std::numeric_limits<double>::infinity();
            for (const auto& interval : in) width = std::min(width, interval.second - interval.first);
            const double y = IntervalJumpTarget(x[p], in[k], in[j], width, J.map);
            if (!std::isfinite(y)) { valid = false; continue; }
            x[p] = y;
            valid &= GetParameter(p).IsWithinLimits(y);
        }
        // Gap filling: other coordinates of a hot replica may lie inside a gap (code
        // kGapFillEvaluation, likelihood alone). Code 0 (zero prior) is not evaluated
        // and counts as an invalid proposal. A jumped parameter that lies inside a gap
        // has no interval to jump from and is already invalid above.
        if (valid && (code[c] = GapFillEvaluationCode(c, x)) == 0.)
            valid = false;
        IntervalJumpCounts* counts = &phase.counts[size_t(c / group) * npar];
        for (unsigned i : blocks[c]) {
            IntervalJumpCounts& n = counts[J.parameters[i]];
            ++n.attempts;
            if (m > 1) ++n.block_attempts;
            if (!valid) ++n.invalid;
        }
        if (valid)
            pending.push_back(c);
        else {
            // Rejected without evaluation; notify the model as for an invalid local proposal.
            UpdateChainIndex(c);
            MCMCCurrentPointInterface(x, c, false);
        }
    }
    EvaluateJumpProposals(pending, code, std::vector<double>(), [&](unsigned c, bool finite, bool accept, double) {
        IntervalJumpCounts* counts = &phase.counts[size_t(c / group) * npar];
        for (unsigned i : blocks[c]) {
            IntervalJumpCounts& n = counts[J.parameters[i]];
            if (!finite) ++n.nonfinite;
            if (accept) {
                ++n.accepted;
                if (blocks[c].size() > 1) ++n.block_accepted;
            }
        }
    });
}

void BCEngineMCMC::EvaluateJumpProposals(const std::vector<unsigned>& pending, const std::vector<double>& code,
        const std::vector<double>& log_jacobian, const std::function<void(unsigned, bool, bool, double)>& done)
{
    if (pending.empty()) return;
    const unsigned npar = GetNParameters();

    // Evaluate the proposals on the MPI ranks with the protocol of AcceptOrRejectPoint:
    // rank r evaluates the r-th replica of each group; flag 0 means no evaluation.
    const int buffsize = npar + 1;
    std::vector<double> send(size_t(procnum) * buffsize, 0.), recv(buffsize), values(procnum);
    for (size_t first = 0; first < pending.size(); first += procnum) {
        const unsigned count = std::min<size_t>(procnum, pending.size() - first);
        std::fill(send.begin(), send.end(), 0.);
        for (unsigned j = 0; j < count; ++j) {
            const std::vector<double>& x = fMCMCThreadLocalStorage[pending[first + j]].parameters;
            send[size_t(j) * buffsize] = code[pending[first + j]];
            std::copy(x.begin(), x.end(), send.begin() + size_t(j) * buffsize + 1);
        }
        MPI_Scatter(send.data(), buffsize, MPI_DOUBLE, recv.data(), buffsize, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        double value = -std::numeric_limits<double>::infinity();
        if (recv[0] == 1. || recv[0] == kGapFillEvaluation) {
            UpdateChainIndex(pending[first]);
            const std::vector<double> pars(recv.begin() + 1, recv.end());
            value = recv[0] == 1. ? LogEval(pars) : LogLikelihoodForGapFill(pars);
        }
        MPI_Gather(&value, 1, MPI_DOUBLE, values.data(), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);

        for (unsigned j = 0; j < count; ++j) {
            const unsigned c = pending[first + j];
            ThreadLocalStorage& tls = fMCMCThreadLocalStorage[c];
            ChainState& state = fMCMCStates[c];
            bool finite = false, accept = false;
            double log_ratio = std::numeric_limits<double>::quiet_NaN();
            if (std::isfinite(values[j])) {
                UpdateChainIndex(c);
                double prior, likelihood, probability;
                GapFillSplit(c, tls.parameters, code[c], values[j], prior, likelihood, probability);
                finite = std::isfinite(prior) && std::isfinite(likelihood);
                const double delta = (GetParallelTempering()
                    ? (likelihood - state.log_likelihood) / GetChainTemperature(c) + prior - state.log_prior
                    : probability - state.log_probability) + (log_jacobian.empty() ? 0. : log_jacobian[c]);
                if (finite) log_ratio = delta;
                // Always draw for a finite proposal, as AcceptOrRejectPoint does.
                if (finite && (delta >= 0. || std::log(tls.rng->Rndm()) < delta)) {
                    state.parameters = tls.parameters;
                    state.log_probability = probability;
                    state.log_prior = prior;
                    state.log_likelihood = likelihood;
                    accept = true;
                }
            }
            done(c, finite, accept, log_ratio);
            if (accept) RecordPTDiagnosticJump(c);
            // Every evaluated jump reaches the model, accepted or not, as local proposals do.
            UpdateChainIndex(c);
            MCMCCurrentPointInterface(tls.parameters, c, accept);
        }
    }
}
