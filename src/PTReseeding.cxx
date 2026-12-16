// Prerun-only reseeding of chains and parallel-tempering replicas left stuck far
// from the posterior. Uses no likelihood evaluations and no random numbers.
//
// Two independent options:
//  - ladder (PT) reseeding: slot k of a ladder copies slot k-1 when the link between
//    them is cut (no accepted exchange) and slot k is far below;
//  - chain reseeding: a whole chain (or the cold slot of a PT ladder) copies another
//    chain when it stays far below the median of the others.
//
// Why this is safe: it runs only between adaptive prerun check windows. All prerun
// (and settling) samples are discarded, and the production kernel is a fixed
// Metropolis (+ replica-exchange) kernel that preserves its targets whatever its
// starting point. Reseeding therefore changes only where production starts and the
// proposal it uses, like any other prerun adaptation, never detailed balance.
#include "BCEngineMCMC.h"
#include "BCLog.h"
#include <TDecompChol.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

void BCEngineMCMC::SetPTPreRunReseeding(bool enabled, double threshold, unsigned min_swap_attempts)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure PT replica reseeding before MCMC initialization");
    if (!std::isfinite(threshold) || threshold <= 0. || !min_swap_attempts)
        throw std::invalid_argument("PT replica reseeding needs a positive finite threshold and at least one swap attempt");
    fPTReseed.enabled = enabled;
    fPTReseed.threshold = threshold;
    fPTReseed.min_swap_attempts = min_swap_attempts;
    ResetPreRunStatus();
}

void BCEngineMCMC::SetPreRunChainReseeding(bool enabled, double threshold, unsigned patience,
                                           unsigned max_per_chain)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure chain reseeding before MCMC initialization");
    if (!std::isfinite(threshold) || threshold <= 0. || !patience || !max_per_chain)
        throw std::invalid_argument("Chain reseeding needs a positive finite threshold, patience and per-chain cap");
    fChainReseed.enabled = enabled;
    fChainReseed.threshold = threshold;
    fChainReseed.patience = patience;
    fChainReseed.max_per_chain = max_per_chain;
    ResetPreRunStatus();
}

void BCEngineMCMC::SetPreRunReseedingOutput(const std::string& filename)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure reseeding output before MCMC initialization");
    fPTReseed.output = filename;
}

void BCEngineMCMC::InitializePreRunReseeding()
{
    fPTReseed.base_attempts = fPT.ladder_attempts;
    fPTReseed.base_accepts = fPT.ladder_accepts;
    const unsigned group = GetNColdChains();
    fChainReseed.last_check = 0;
    fChainReseed.stuck_checks.assign(group, 0);
    fChainReseed.reseeds.assign(group, 0);
    fChainReseed.last_log_likelihood.assign(group, std::numeric_limits<double>::quiet_NaN());

    const bool ladder = fPTReseed.enabled && GetParallelTempering();
    const bool chains = fChainReseed.enabled && group > 1;
    if (fPTReseed.enabled && !GetParallelTempering())
        BCLog::OutWarning("PT replica reseeding was requested without parallel tempering; it is ignored.");
    if (fChainReseed.enabled && group < 2)
        BCLog::OutWarning("Chain reseeding needs at least two chains (PT: two ladders); it is ignored.");
    if (!ladder && !chains) {
        // Do not leave a previous run's events next to this run's diagnostics.
        if (!fPTDiagnostics.prefix.empty()) std::remove((fPTDiagnostics.prefix + "pt_reseeds.csv").c_str());
        return;
    }
    if (fPTReseed.output.empty() && !fPTDiagnostics.prefix.empty())
        fPTReseed.output = fPTDiagnostics.prefix + "pt_reseeds.csv";
    if (!fPTReseed.output.empty()) {
        std::ofstream out(fPTReseed.output.c_str(), std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot open reseed history: " + fPTReseed.output);
        out << "kind,sweep,ladder,slot,temperature,source_slot,source_temperature,replica,"
               "log_likelihood_before,log_likelihood_after,log_likelihood_gap,gap_limit,"
               "swap_attempts,swap_accepts,stuck_checks,cascade\n";
        out.close();
        if (!out) throw std::runtime_error("Cannot write reseed history: " + fPTReseed.output);
    }
    if (ladder)
        BCLog::OutSummary(Form(" --> PT replica reseeding during adaptive prerun only: slot k copies slot k-1 after >=%u rejected swaps "
                               "and logL(k-1)-logL(k) > %g*T_k*sqrt(%u).",
                               fPTReseed.min_swap_attempts, fPTReseed.threshold, GetNFreeParameters()));
    if (chains)
        BCLog::OutSummary(Form(" --> %s reseeding during adaptive prerun only: after %u flagged checks, at most %u per chain, "
                               "when median logL of the others exceeds its own by > %g*%u.",
                               GetParallelTempering() ? "Cold-slot (cross-ladder)" : "Chain",
                               fChainReseed.patience, fChainReseed.max_per_chain, fChainReseed.threshold, GetNFreeParameters()));
}

void BCEngineMCMC::CopyReplicaState(unsigned source, unsigned target)
{
    ChainState& to = fMCMCStates[target];
    const ChainState& from = fMCMCStates[source];
    // Gap filling: the target slot may weigh the gaps differently. Reseeding copies a
    // colder state into a hotter slot (or between cold slots), whose weight is not
    // smaller, so the shift is finite.
    const double shift = GapFillPriorShift(from.parameters, source, target);
    if (!std::isfinite(shift))
        throw std::logic_error("Reseeding would move a state with a coordinate inside a gap to a temperature without gap filling");
    to.parameters = from.parameters;
    to.observables = from.observables;
    to.log_likelihood = from.log_likelihood;
    to.log_prior = from.log_prior + shift;
    to.log_probability = from.log_probability + shift;
    ThreadLocalStorage& tls = fMCMCThreadLocalStorage[target];
    tls.parameters = from.parameters;
    tls.log_likelihood = from.log_likelihood;
    tls.log_prior = to.log_prior;
    tls.log_probability = to.log_probability;

    const unsigned n = GetNChains();
    if (fMCMCProposeMultivariate && fMultivariateProposalFunctionCovariance.size() == n) {
        // A tempered Gaussian at T has covariance proportional to T.
        const double ratio = GetChainTemperature(target) / GetChainTemperature(source);
        fMultivariateProposalFunctionCovariance[target] = fMultivariateProposalFunctionCovariance[source];
        fMultivariateProposalFunctionCovariance[target] *= ratio;
        if (fMultivariateProposalFunctionCholeskyDecomposition.size() == n) {
            // The stored factor is chol(covariance * scale); keep the target's scale.
            const double s_from = fMCMCProposalFunctionScaleFactor[source][0];
            const double s_to = fMCMCProposalFunctionScaleFactor[target][0];
            if (s_from > 0. && std::isfinite(s_to / s_from)) {
                fMultivariateProposalFunctionCholeskyDecomposition[target] = fMultivariateProposalFunctionCholeskyDecomposition[source];
                fMultivariateProposalFunctionCholeskyDecomposition[target] *= std::sqrt(ratio * s_to / s_from);
            } else {
                TDecompChol decomposer(fMultivariateProposalFunctionCovariance[target] * s_to);
                if (decomposer.Decompose())
                    fMultivariateProposalFunctionCholeskyDecomposition[target].Transpose(decomposer.GetU());
            }
        }
    }
    // Moments sampled in the abandoned basin must not shape the next covariance update.
    fMCMCStatistics[target].Reset(false, false);
    if (target < fMCMCProposalStatistics.size()) fMCMCProposalStatistics[target].Reset(false, false);
    RecordPTDiagnosticReseed(source, target);
}

void BCEngineMCMC::WriteReseedEvent(const char* kind, unsigned target, unsigned source, double before,
                                    double gap, double limit, unsigned long long attempts,
                                    unsigned long long accepts, unsigned stuck_checks, bool cascade) const
{
    if (fPTReseed.output.empty()) return;
    std::ofstream out(fPTReseed.output.c_str(), std::ios::app);
    if (!out) throw std::runtime_error("Cannot open reseed history: " + fPTReseed.output);
    out.imbue(std::locale::classic());
    const unsigned replica = target < fPT.replica_ids.size() ? fPT.replica_ids[target] : target;
    out << std::setprecision(17) << kind << ',' << fMCMCCurrentIteration << ',' << target % GetNColdChains() << ','
        << target << ',' << GetChainTemperature(target) << ',' << source << ',' << GetChainTemperature(source) << ','
        << replica << ',' << before << ',' << fMCMCStates[target].log_likelihood << ',' << gap << ',' << limit << ','
        << attempts << ',' << accepts << ',' << stuck_checks << ',' << (cascade ? 1 : 0) << '\n';
    out.close();
    if (!out) throw std::runtime_error("Cannot write reseed history: " + fPTReseed.output);
}

unsigned BCEngineMCMC::ReseedStuckReplicas()
{
    if (!fPTReseed.enabled || !GetParallelTempering()) return 0;
    if (fMCMCPhase != kPreRun || fWarmup.fixed_kernel || fWarmup.status.stage != "adapting")
        throw std::logic_error("PT replica reseeding is allowed only during adaptive prerun");
    if (fPTReseed.base_attempts.size() != fPT.ladder_attempts.size()) {
        fPTReseed.base_attempts = fPT.ladder_attempts;
        fPTReseed.base_accepts = fPT.ladder_accepts;
        return 0;
    }
    const unsigned ladders = GetNColdChains(), ntemps = fPT.temperatures.size();
    const double root_d = std::sqrt(double(std::max(1u, GetNFreeParameters())));
    unsigned reseeds = 0;

    for (unsigned l = 0; l < ladders; ++l) {
        // After a reseed, the next pair's swap counts describe a vanished state.
        bool cascade = false;
        for (unsigned k = 1; k < ntemps; ++k) {
            const unsigned lo = (k-1)*ladders + l, hi = k*ladders + l; // lo is also the edge index
            const unsigned long long attempts = fPT.ladder_attempts[lo] - fPTReseed.base_attempts[lo];
            const unsigned long long accepts = fPT.ladder_accepts[lo] - fPTReseed.base_accepts[lo];
            const bool measured = attempts >= fPTReseed.min_swap_attempts;
            const double t_lo = fPT.temperatures[k-1], t_hi = fPT.temperatures[k];
            const double before = fMCMCStates[hi].log_likelihood;
            const double gap = fMCMCStates[lo].log_likelihood - before;
            const double limit = fPTReseed.threshold * t_hi * root_d;
            const bool stuck = std::isfinite(fMCMCStates[lo].log_likelihood) && gap > limit &&
                               (cascade || (measured && accepts == 0));
            // A pair's interval restarts once it has been judged or one of its states changed.
            if (measured || stuck || cascade) {
                fPTReseed.base_attempts[lo] = fPT.ladder_attempts[lo];
                fPTReseed.base_accepts[lo] = fPT.ladder_accepts[lo];
            }
            if (!stuck) { cascade = false; continue; }

            CopyReplicaState(lo, hi);
            // The configuration was not transported here: its replica must revisit cold.
            fPT.journey_stage[fPT.replica_ids[hi]] = 0;
            ++reseeds;
            ++fWarmup.status.replica_reseeds;
            fWarmup.status.last_replica_reseed = fMCMCCurrentIteration;
            BCLog::OutSummary(Form(" --> PT reseed at prerun sweep %d: ladder %u, slot %u (T=%g) copied slot %u (T=%g); "
                                   "logL %.8g -> %.8g (gap %.6g > %.6g; swaps %llu accepted of %llu%s).",
                                   fMCMCCurrentIteration, l, hi, t_hi, lo, t_lo, before, fMCMCStates[hi].log_likelihood,
                                   gap, limit, accepts, attempts, cascade ? ", cascade" : ""));
            WriteReseedEvent("ladder", hi, lo, before, gap, limit, attempts, accepts, 0, cascade);
            cascade = true;
        }
    }
    return reseeds;
}

unsigned BCEngineMCMC::ReseedStuckChains()
{
    const unsigned group = GetNColdChains(); // all chains without PT, cold slots with PT
    if (!fChainReseed.enabled || group < 2) return 0;
    if (fMCMCPhase != kPreRun || fWarmup.fixed_kernel || fWarmup.status.stage != "adapting")
        throw std::logic_error("Chain reseeding is allowed only during adaptive prerun");
    if (fChainReseed.stuck_checks.size() != group)
        throw std::logic_error("Chain reseeding was not initialized");
    // Judge persistence on a fixed sweep scale, not on short factorized windows.
    if (fMCMCCurrentIteration - fChainReseed.last_check < int(std::max(1u, fMCMCNIterationsPreRunCheck)))
        return 0;
    fChainReseed.last_check = fMCMCCurrentIteration;

    const unsigned d = std::max(1u, GetNFreeParameters());
    const double limit = fChainReseed.threshold * d, noise = std::sqrt(double(d));
    std::vector<double> logL(group), gap(group, -std::numeric_limits<double>::infinity());
    for (unsigned c = 0; c < group; ++c) logL[c] = fMCMCStates[c].log_likelihood;
    std::vector<bool> flagged(group, false);
    for (unsigned c = 0; c < group; ++c) {
        std::vector<double> others;
        for (unsigned o = 0; o < group; ++o)
            if (o != c && std::isfinite(logL[o])) others.push_back(logL[o]);
        if (!others.empty()) {
            std::sort(others.begin(), others.end());
            const size_t m = others.size();
            const double median = m % 2 ? others[m/2] : .5*(others[m/2-1] + others[m/2]);
            gap[c] = median - logL[c];
            flagged[c] = gap[c] > limit; // also true for a nonfinite logL[c]
        }
        const double previous = fChainReseed.last_log_likelihood[c];
        const bool relaxing = std::isfinite(previous) && logL[c] > previous + noise;
        fChainReseed.stuck_checks[c] = flagged[c] && !relaxing ? fChainReseed.stuck_checks[c] + 1 : 0;
        fChainReseed.last_log_likelihood[c] = logL[c];
    }
    std::vector<unsigned> healthy;
    for (unsigned c = 0; c < group; ++c) if (!flagged[c]) healthy.push_back(c);
    // With an even number of others the median averages a trapped and a healthy value,
    // so trapped chains can be flagged even when they are the majority. A basin holding
    // most chains is not called a trap: reseed only while flagged chains are a minority
    // (with two chains, the lower one may still copy the other).
    if (2 * (group - healthy.size()) > group) {
        for (unsigned c = 0; c < group; ++c)
            if (fChainReseed.stuck_checks[c] == fChainReseed.patience)
                BCLog::OutWarning(Form("Chain %u is far below the others, but most chains are flagged; nothing is reseeded. "
                                       "Inspect the chains: the run may be multimodal.", c));
        return 0;
    }

    unsigned reseeds = 0;
    for (unsigned c = 0; c < group; ++c) {
        if (fChainReseed.stuck_checks[c] < fChainReseed.patience) continue;
        if (fChainReseed.reseeds[c] >= fChainReseed.max_per_chain) {
            if (fChainReseed.stuck_checks[c] == fChainReseed.patience)
                BCLog::OutWarning(Form("Chain %u is stuck again after %u reseed(s); the cap is reached. It may sit in a genuine mode: inspect it.",
                                       c, fChainReseed.reseeds[c]));
            continue;
        }
        // Rotate sources so that several stuck chains do not all copy the same one.
        const unsigned source = healthy[fWarmup.status.chain_reseeds % healthy.size()];
        const double before = logL[c];
        const unsigned checks = fChainReseed.stuck_checks[c];
        CopyReplicaState(source, c);
        if (GetParallelTempering()) {
            // A new cold occupant starts a journey; the link to T_1 restarts its counts.
            fPT.journey_stage[fPT.replica_ids[c]] = 1;
            fPT.journey_start[fPT.replica_ids[c]] = fMCMCCurrentIteration;
            if (c < fPTReseed.base_attempts.size()) {
                fPTReseed.base_attempts[c] = fPT.ladder_attempts[c];
                fPTReseed.base_accepts[c] = fPT.ladder_accepts[c];
            }
        }
        fChainReseed.stuck_checks[c] = 0;
        fChainReseed.last_log_likelihood[c] = fMCMCStates[c].log_likelihood;
        ++fChainReseed.reseeds[c];
        ++reseeds;
        ++fWarmup.status.chain_reseeds;
        fWarmup.status.last_chain_reseed = fMCMCCurrentIteration;
        BCLog::OutSummary(Form(" --> Chain reseed at prerun sweep %d: %s %u copied %u; logL %.8g -> %.8g "
                               "(gap to median of others %.6g > %.6g for %u checks).",
                               fMCMCCurrentIteration, GetParallelTempering() ? "cold slot" : "chain", c, source,
                               before, fMCMCStates[c].log_likelihood, gap[c], limit, checks));
        WriteReseedEvent("chain", c, source, before, gap[c], limit, 0, 0, checks, false);
    }
    if (reseeds) {
        // R-values and their saved history normalize every cold chain by chain 0's sample
        // count: restart the shared moment window so that all cold chains stay equal.
        for (unsigned c = 0; c < group; ++c) {
            fMCMCStatistics[c].Reset(false, false);
            if (c < fMCMCProposalStatistics.size()) fMCMCProposalStatistics[c].Reset(false, false);
        }
        ClearRValueHistory();
    }
    return reseeds;
}
