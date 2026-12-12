// Prerun-only reseeding of parallel-tempering replicas that are cut off from the
// cold end of their ladder. Uses no likelihood evaluations and no random numbers.
//
// Why this is safe: it runs only between adaptive prerun check windows. All prerun
// (and settling) samples are discarded, and the production kernel is a fixed
// Metropolis + replica-exchange kernel that preserves the tempered targets whatever
// its starting point. Reseeding therefore changes only where production starts and
// the proposal it uses, like any other prerun adaptation, never detailed balance.
#include "BCEngineMCMC.h"
#include "BCLog.h"
#include <TDecompChol.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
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

void BCEngineMCMC::SetPTPreRunReseedingOutput(const std::string& filename)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure PT replica reseeding output before MCMC initialization");
    fPTReseed.output = filename;
}

void BCEngineMCMC::InitializePTReseeding()
{
    fPTReseed.base_attempts = fPT.ladder_attempts;
    fPTReseed.base_accepts = fPT.ladder_accepts;
    if (!fPTReseed.enabled) {
        // Do not leave a previous run's events next to this run's diagnostics.
        if (!fPTDiagnostics.prefix.empty()) std::remove((fPTDiagnostics.prefix + "pt_reseeds.csv").c_str());
        return;
    }
    if (!GetParallelTempering()) {
        BCLog::OutWarning("PT replica reseeding was requested without parallel tempering; it is ignored.");
        return;
    }
    if (fPTReseed.output.empty() && !fPTDiagnostics.prefix.empty())
        fPTReseed.output = fPTDiagnostics.prefix + "pt_reseeds.csv";
    if (!fPTReseed.output.empty()) {
        std::ofstream out(fPTReseed.output.c_str(), std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot open PT reseed history: " + fPTReseed.output);
        out << "sweep,ladder,slot,temperature,source_slot,source_temperature,replica,"
               "log_likelihood_before,log_likelihood_after,log_likelihood_gap,gap_limit,"
               "swap_attempts,swap_accepts,cascade\n";
        out.close();
        if (!out) throw std::runtime_error("Cannot write PT reseed history: " + fPTReseed.output);
    }
    BCLog::OutSummary(Form(" --> PT replica reseeding during adaptive prerun only: slot k copies slot k-1 after >=%u rejected swaps "
                           "and logL(k-1)-logL(k) > %g*T_k*sqrt(%u).",
                           fPTReseed.min_swap_attempts, fPTReseed.threshold, GetNFreeParameters()));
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
    const bool joint = fMCMCProposeMultivariate && fMultivariateProposalFunctionCovariance.size() == GetNChains();
    const bool cholesky = joint && fMultivariateProposalFunctionCholeskyDecomposition.size() == GetNChains();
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

            ChainState& target = fMCMCStates[hi];
            const ChainState& source = fMCMCStates[lo];
            target.parameters = source.parameters;
            target.observables = source.observables;
            target.log_likelihood = source.log_likelihood;
            target.log_prior = source.log_prior;
            target.log_probability = source.log_probability;
            ThreadLocalStorage& tls = fMCMCThreadLocalStorage[hi];
            tls.parameters = source.parameters;
            tls.log_likelihood = source.log_likelihood;
            tls.log_prior = source.log_prior;
            tls.log_probability = source.log_probability;

            if (joint) {
                // A tempered Gaussian at T has covariance proportional to T.
                const double ratio = t_hi / t_lo;
                fMultivariateProposalFunctionCovariance[hi] = fMultivariateProposalFunctionCovariance[lo];
                fMultivariateProposalFunctionCovariance[hi] *= ratio;
                if (cholesky) {
                    // The stored factor is chol(covariance * scale); keep slot hi's scale.
                    const double s_lo = fMCMCProposalFunctionScaleFactor[lo][0];
                    const double s_hi = fMCMCProposalFunctionScaleFactor[hi][0];
                    if (s_lo > 0. && std::isfinite(s_hi / s_lo)) {
                        fMultivariateProposalFunctionCholeskyDecomposition[hi] = fMultivariateProposalFunctionCholeskyDecomposition[lo];
                        fMultivariateProposalFunctionCholeskyDecomposition[hi] *= std::sqrt(ratio * s_hi / s_lo);
                    } else {
                        TDecompChol decomposer(fMultivariateProposalFunctionCovariance[hi] * s_hi);
                        if (decomposer.Decompose())
                            fMultivariateProposalFunctionCholeskyDecomposition[hi].Transpose(decomposer.GetU());
                    }
                }
            }
            // Moments sampled in the abandoned basin must not shape the next covariance update.
            fMCMCStatistics[hi].Reset(false, false);
            if (hi < fMCMCProposalStatistics.size()) fMCMCProposalStatistics[hi].Reset(false, false);
            // The configuration was not transported here: its replica must revisit cold.
            fPT.journey_stage[fPT.replica_ids[hi]] = 0;
            RecordPTDiagnosticReseed(lo, hi);

            ++reseeds;
            ++fWarmup.status.replica_reseeds;
            fWarmup.status.last_replica_reseed = fMCMCCurrentIteration;
            BCLog::OutSummary(Form(" --> PT reseed at prerun sweep %d: ladder %u, slot %u (T=%g) copied slot %u (T=%g); "
                                   "logL %.8g -> %.8g (gap %.6g > %.6g; swaps %llu accepted of %llu%s).",
                                   fMCMCCurrentIteration, l, hi, t_hi, lo, t_lo, before, target.log_likelihood,
                                   gap, limit, accepts, attempts, cascade ? ", cascade" : ""));
            if (!fPTReseed.output.empty()) {
                std::ofstream out(fPTReseed.output.c_str(), std::ios::app);
                if (!out) throw std::runtime_error("Cannot open PT reseed history: " + fPTReseed.output);
                out.imbue(std::locale::classic());
                out << std::setprecision(17) << fMCMCCurrentIteration << ',' << l << ',' << hi << ',' << t_hi << ','
                    << lo << ',' << t_lo << ',' << fPT.replica_ids[hi] << ',' << before << ',' << target.log_likelihood
                    << ',' << gap << ',' << limit << ',' << attempts << ',' << accepts << ',' << (cascade ? 1 : 0) << '\n';
                out.close();
                if (!out) throw std::runtime_error("Cannot write PT reseed history: " + fPTReseed.output);
            }
            cascade = true;
        }
    }
    return reseeds;
}
