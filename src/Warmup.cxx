// Bounded proposal adaptation followed by discarded fixed-kernel settling.
#include "BCEngineMCMC.h"
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <iomanip>
#include <cmath>
#include <sstream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <system_error>
#include <unistd.h>

void BCEngineMCMC::SetResumeRValueHistory(bool enabled)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure R-value history before MCMC initialization");
    fProposalCache.resume_rvalue_history = enabled;
}

std::vector<double> BCEngineMCMC::GetPreRunRValueHistory() const
{
    const auto& h = fRValueHistory;
    if (!h.samples) return {};
    std::vector<double> values(GetNParameters(), std::numeric_limits<double>::quiet_NaN());
    std::vector<double> means(h.mean.size()), variances(h.mean.size());
    for (unsigned p = 0; p < GetNParameters(); ++p) {
        if (GetParameter(p).Fixed()) continue;
        for (unsigned c = 0; c < means.size(); ++c) {
            means[c] = h.mean[c][p];
            variances[c] = h.samples > 1 ? h.m2[c][p] / double(h.samples - 1) : 0.;
        }
        values[p] = CalculateRValue(means, variances, h.samples, h.correct_for_sampling_variability);
    }
    return values;
}

void BCEngineMCMC::ClearRValueHistory()
{
    fRValueHistory = RValueHistory();
    fRValueHistoryBase = RValueHistory();
}

void BCEngineMCMC::ReportPreviousRValues()
{
    if (!fRValueHistory.samples) {
        BCLog::OutDetail("Previous pre-run R unavailable: proposal cache contains no cold-chain moments.");
        return;
    }
    BCLog::OutDetail(Form("Previous pre-run R: %llu sweeps per cold chain, %u cold chains",
        fRValueHistory.samples, GetNColdChains()));
    const auto values = GetPreRunRValueHistory();
    for (unsigned p = 0; p < values.size(); ++p)
        if (!GetParameter(p).Fixed())
            BCLog::OutDetail(Form("Previous pre-run R for %s: %.6g", GetParameter(p).GetName().c_str(), values[p]));
    if (fProposalCache.resume_rvalue_history)
        fRValueHistoryBase = fRValueHistory;
}

void BCEngineMCMC::UpdateRValueHistory()
{
    const unsigned cold = GetNColdChains(), n = fMCMCStatistics.front().n_samples;
    const auto& base = fRValueHistoryBase;
    if (n > std::numeric_limits<unsigned long long>::max() - base.samples)
        throw std::overflow_error("Combined R-value sample count exhausted");
    auto& h = fRValueHistory;
    h.samples = base.samples + n;
    h.correct_for_sampling_variability = fCorrectRValueForSamplingVariability;
    h.mean.resize(cold);
    h.m2.resize(cold);
    const double current_fraction = h.samples ? double(n) / double(h.samples) : 0.;
    // Each fresh estimate already covers all samples since the last clear.
    // Merge it with the saved window exactly once using parallel central moments.
    for (unsigned c = 0; c < cold; ++c) {
        const auto& current = fMCMCStatistics[c];
        h.mean[c].resize(GetNParameters());
        h.m2[c].resize(GetNParameters());
        for (unsigned p = 0; p < GetNParameters(); ++p) {
            h.mean[c][p] = current.mean[p];
            h.m2[c][p] = n > 1 ? current.variance[p] * (n - 1.) : 0.;
            if (base.samples) {
                const double delta = current.mean[p] - base.mean[c][p];
                h.mean[c][p] = base.mean[c][p] + current_fraction * delta;
                h.m2[c][p] += base.m2[c][p] + delta * delta * (double(base.samples) * current_fraction);
            }
            if (!std::isfinite(h.mean[c][p]) || !std::isfinite(h.m2[c][p]) || h.m2[c][p] < 0.) {
                h = RValueHistory();
                BCLog::OutWarning("R-value history unavailable: invalid cold-chain moments.");
                return;
            }
        }
    }
    if (base.samples) {
        BCLog::OutDetail(Form("Combined pre-run R: %llu saved + %u current = %llu sweeps per cold chain, %u cold chains",
            base.samples, n, h.samples, cold));
        const auto values = GetPreRunRValueHistory();
        for (unsigned p = 0; p < values.size(); ++p)
            if (!GetParameter(p).Fixed())
                BCLog::OutDetail(Form("Combined pre-run R for %s: %.6g", GetParameter(p).GetName().c_str(), values[p]));
    }
}

void BCEngineMCMC::SetPreRunPolicy(PreRunPolicy policy, unsigned settling_sweeps)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure the prerun policy before MCMC initialization");
    if ((policy != kPreRunLegacy && policy != kPreRunStaged) ||
        settling_sweeps > static_cast<unsigned>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Invalid prerun policy or settling sweep count");
    fWarmup.policy = policy;
    fWarmup.settling_sweeps = settling_sweeps;
    ResetPreRunStatus();
}

void BCEngineMCMC::SetScaleAdaptation(ScaleAdaptation method, double target, double gain, double decay)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure scale adaptation before MCMC initialization");
    if ((method != kScaleLegacy && method != kScaleSmooth) || !std::isfinite(target) || target <= 0. || target >= 1. ||
        !std::isfinite(gain) || gain <= 0. || !std::isfinite(decay) || decay <= 0.5 || decay > 1.)
        throw std::invalid_argument("Invalid scale adaptation method, target, gain or decay");
    fWarmup.scale_adaptation = method;
    fWarmup.scale_target = target; fWarmup.scale_gain = gain; fWarmup.scale_decay = decay;
    ResetPreRunStatus();
}

BCEngineMCMC::ScaleUpdateResult BCEngineMCMC::UpdateSmoothProposalScales(bool joint)
{
    if (fMCMCPhase != kPreRun || fWarmup.fixed_kernel || fWarmup.status.stage != "adapting")
        throw std::logic_error("Scale adaptation is allowed only during adaptive warmup");
    // The proposal's own count sets the gain; the warmup status reports every update.
    auto& updates = joint ? fProposalScaleUpdates.joint : fProposalScaleUpdates.factorized;
    const auto prior_updates = joint ? fProposalCache.prior_joint_updates : fProposalCache.prior_factorized_updates;
    if (updates == std::numeric_limits<unsigned long long>::max() - prior_updates)
        throw std::overflow_error("Smooth scale adaptation update count exhausted");
    ++(joint ? fWarmup.status.joint_scale_updates : fWarmup.status.factorized_scale_updates);
    const double eta = fWarmup.scale_gain / std::pow(double(prior_updates + ++updates), fWarmup.scale_decay);
    const double lower = std::max(fMCMCScaleFactorLowerLimit, std::numeric_limits<double>::min());
    const double upper = fMCMCScaleFactorUpperLimit;
    ScaleUpdateResult result;
    for (unsigned c = 0; c < GetNChains(); ++c) {
        if (!fMCMCStatistics[c].n_samples_efficiency) continue;
        for (unsigned p = 0; p < (joint ? 1 : GetNParameters()); ++p) {
            if (!joint && GetParameter(p).Fixed()) continue;
            const double rate = fMCMCStatistics[c].efficiency[p];
            double& scale = fMCMCProposalFunctionScaleFactor[c][p];
            if (!std::isfinite(rate) || rate < 0. || rate > 1. || !std::isfinite(scale) || scale <= 0.)
                throw std::runtime_error("Smooth adaptation requires finite positive scales and finite acceptance estimates");
            const double old = scale;
            const bool outlier = rate < fMCMCEfficiencyMin || rate > fMCMCEfficiencyMax;
            result.all_efficient &= !outlier;
            if (outlier && ((rate < fWarmup.scale_target && scale > lower) ||
                            (rate > fWarmup.scale_target && scale < upper))) result.adjustable = true;
            // Work in log standard deviation. The joint native multiplier is a
            // variance factor, unlike the coordinate proposal's standard deviation.
            const double delta = std::max(-0.5, std::min(0.5, eta * (rate - fWarmup.scale_target)));
            const double log_scale = std::max(std::log(lower),
                std::min(std::log(upper), std::log(scale) + (joint ? 2. : 1.) * delta));
            scale = std::max(lower, std::min(upper, std::exp(log_scale)));
            result.changed |= scale != old;
        }
    }
    return result;
}

void BCEngineMCMC::SetPreRunStatusOutput(const std::string& filename)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure warmup status output before MCMC initialization");
    fWarmup.output = filename;
}

void BCEngineMCMC::ResetPreRunStatus()
{
    fWarmup.status = PreRunStatus();
    fWarmup.settling_rows.clear();
    fWarmup.nuisance_rechecks.clear();
    fWarmup.status.targeted = !fWarmup.production.targets.empty();
    fWarmup.status.policy = fWarmup.policy;
    fWarmup.status.scale_adaptation = fWarmup.scale_adaptation;
    fWarmup.status.scale_target = fWarmup.scale_target;
    fWarmup.status.scale_gain = fWarmup.scale_gain;
    fWarmup.status.scale_decay = fWarmup.scale_decay;
    fWarmup.status.temperature_adaptation = fPTTuning.enabled;
    fWarmup.status.temperatures_frozen = !fPTTuning.enabled;
    fWarmup.status.replica_reseeding = fPTReseed.enabled;
    fWarmup.status.chain_reseeding = fChainReseed.enabled;
    fWarmup.fixed_kernel = false;
}

void BCEngineMCMC::UpdatePreRunStatusOutput() const
{
    if (!fWarmup.output.empty()) WritePreRunStatus(fWarmup.output);
}

void BCEngineMCMC::WritePreRunStatus(const std::string& filename) const
{
    if (filename.empty()) throw std::invalid_argument("Warmup status requires a filename");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    const auto& s = fWarmup.status;
    out << "policy,stage,stop_reason,adaptation_sweeps,settling_sweeps,adaptation_complete,settling_complete,proposal_loaded,"
           "adaptation_efficiency_outliers,adaptation_zero_acceptance,settling_efficiency_outliers,settling_zero_acceptance,"
           "legacy_rvalue_checked,legacy_rvalue_passed,posterior_convergence_assessed,scale_adaptation,scale_target,scale_gain,scale_decay,scale_max_log_step,factorized_scale_updates,joint_scale_updates,temperature_adaptation,temperature_updates,last_temperature_update,temperatures_frozen,"
           "replica_reseeding,replica_reseeds,last_replica_reseed,chain_reseeding,chain_reseeds,last_chain_reseed,"
           "settling_check_assessed,settling_check_passed,posterior_convergence_passed,"
           "targeted,production_sweeps,production_checks,nuisance_failures,production_accepted,production_decision\n"
        << (s.policy == kPreRunStaged ? "staged" : "legacy") << ',' << s.stage << ',' << s.stop_reason << ','
        << s.adaptation_sweeps << ',' << s.settling_sweeps << ',' << s.adaptation_complete << ','
        << s.settling_complete << ',' << s.proposal_loaded << ',' << s.adaptation_efficiency_outliers << ','
        << s.adaptation_zero_acceptance << ',' << s.settling_efficiency_outliers << ','
        << s.settling_zero_acceptance << ',' << s.legacy_rvalue_checked << ',' << s.legacy_rvalue_passed << ','
        << s.posterior_convergence_assessed << ',' << (s.scale_adaptation == kScaleSmooth ? "smooth" : "legacy") << ','
        << s.scale_target << ',' << s.scale_gain << ',' << s.scale_decay << ",0.5,"
        << s.factorized_scale_updates << ',' << s.joint_scale_updates << ',' << s.temperature_adaptation << ','
        << s.temperature_updates << ',' << s.last_temperature_update << ',' << s.temperatures_frozen << ','
        << s.replica_reseeding << ',' << s.replica_reseeds << ',' << s.last_replica_reseed << ','
        << s.chain_reseeding << ',' << s.chain_reseeds << ',' << s.last_chain_reseed << ','
        << s.settling_check_assessed << ',' << s.settling_check_passed << ',' << s.posterior_convergence_passed << ','
        << s.targeted << ',' << s.production_sweeps << ',' << s.production_checks << ',' << s.nuisance_failures << ','
        << s.production_accepted << ',' << s.production_decision << '\n';
    if (!out) throw std::runtime_error("Cannot format warmup status: " + filename);
    WriteStatusFile(filename, out.str());
}

void BCEngineMCMC::WriteStatusFile(const std::string& filename, const std::string& contents)
{
    // A unique sibling avoids stale temporary files and keeps rename atomic.
    std::string temporary = filename + ".tmp.XXXXXX";
    const int fd = ::mkstemp(&temporary[0]);
    if (fd == -1) {
        const int error = errno;
        throw std::system_error(error, std::generic_category(),
                                "Cannot create temporary status file for " + filename);
    }

    const auto fail = [&](int error, const char* operation) {
        std::remove(temporary.c_str());
        throw std::system_error(error, std::generic_category(), operation + filename);
    };
    for (std::size_t offset = 0; offset < contents.size();) {
        const auto count = ::write(fd, contents.data() + offset, contents.size() - offset);
        if (count < 0 && errno == EINTR)
            continue;
        if (count <= 0) {
            const int error = count < 0 ? errno : EIO;
            ::close(fd);
            fail(error, "Cannot write status file for ");
        }
        offset += count;
    }
    if (::close(fd) != 0)
        fail(errno, "Cannot close temporary status file for ");
    if (std::rename(temporary.c_str(), filename.c_str()) != 0)
        fail(errno, "Cannot replace status file ");
}

void BCEngineMCMC::RecordPreRunEfficiencies(bool settling, bool joint)
{
    unsigned outliers = 0, zero = 0;
    for (unsigned c = 0; c < GetNChains(); ++c) {
        if (!fMCMCStatistics[c].n_samples_efficiency) continue;
        for (unsigned p = 0; p < (joint ? 1 : GetNParameters()); ++p) {
            if (!joint && GetParameter(p).Fixed()) continue;
            const double rate = fMCMCStatistics[c].efficiency[p];
            if (!std::isfinite(rate) || rate < fMCMCEfficiencyMin || rate > fMCMCEfficiencyMax) ++outliers;
            if (rate == 0.) ++zero;
        }
    }
    if (settling) {
        fWarmup.status.settling_efficiency_outliers = outliers;
        fWarmup.status.settling_zero_acceptance = zero;
    } else {
        fWarmup.status.adaptation_efficiency_outliers = outliers;
        fWarmup.status.adaptation_zero_acceptance = zero;
    }
}

void BCEngineMCMC::RunFixedProposalWarmup(unsigned sweeps)
{
    if (!fWarmup.status.temperatures_frozen)
        throw std::logic_error("Temperature tuning must finish before fixed-kernel settling");
    fWarmup.status.stage = "settling";
    fWarmup.status.settling_sweeps = 0;
    fWarmup.status.settling_complete = false;
    // A separate phase uses fresh efficiency counters and journeys. No adaptation,
    // user iteration callbacks or production output. The optional rank
    // check has its own buffer, saved separately only on a failed check.
    const unsigned start = sweeps - fWarmup.convergence_window;
    auto draws = PrepareDiagnosticDraws(fWarmup.convergence_window);
    for (auto& statistics : fMCMCStatistics) statistics.Reset(false, true);
    ResetReplicaExchangeStatistics(true); // keep identities across the phase boundary
    fMCMCPhase = kPreRun;
    fMCMCCurrentIteration = 0;
    fWarmup.fixed_kernel = true;
    struct Restore { bool& flag; ~Restore() { flag = false; } } restore{fWarmup.fixed_kernel};
    UpdatePreRunStatusOutput();
    BeginPTDiagnostics("warmup");
    BeginIntervalJumpPhase("warmup");
    BeginGapFillPhase("warmup");
    BCLog::OutSummary(Form(" --> Discarding %u settling sweeps with fixed proposals; posterior convergence must be assessed separately.", sweeps));
    while (fMCMCCurrentIteration < static_cast<int>(sweeps)) {
        GetNewPointMetropolis();
        fWarmup.status.settling_sweeps = fMCMCCurrentIteration;
        const unsigned done = fWarmup.status.settling_sweeps;
        if (!draws.empty() && done > start && (done-start) % GetNLag() == 0)
            RecordDiagnosticDraws(draws, (done-start) / GetNLag() - 1);
        if (fMCMCNIterationsPreRunCheck && fMCMCCurrentIteration % fMCMCNIterationsPreRunCheck == 0) {
            RecordPreRunEfficiencies(true, UseMultivariateProposal());
            UpdatePreRunStatusOutput();
        }
    }
    RecordPreRunEfficiencies(true, UseMultivariateProposal());
    EndPTDiagnostics();
    EndIntervalJumpPhase();
    EndGapFillPhase();
    fWarmup.status.settling_complete = true;
    fWarmup.status.stage = "complete";
    if (!draws.empty()) AssessDiagnosticDraws(draws, false);
    if (fWarmup.status.adaptation_efficiency_outliers || fWarmup.status.settling_efficiency_outliers)
        BCLog::OutWarning(Form("Warmup proposal diagnostics: %u acceptance estimates outside target in the last adaptation window; %u during fixed settling. These are tuning diagnostics, not posterior convergence tests.",
            fWarmup.status.adaptation_efficiency_outliers, fWarmup.status.settling_efficiency_outliers));
    if (fWarmup.status.settling_zero_acceptance)
        BCLog::OutWarning(Form("Warmup proposal problems: %u parameter/slot kernels accepted no local moves during settling. Inspect the proposal and transport diagnostics before using production results.",
            fWarmup.status.settling_zero_acceptance));
    // Production starts with fresh counters even if a diagnostic file is saved.
    for (auto& statistics : fMCMCStatistics) statistics.Reset(false, true);
    UpdatePreRunStatusOutput();
    if (fWarmup.status.settling_check_assessed && !fWarmup.status.settling_check_passed &&
        !fMCMCOutputFilename.empty()) {
        try {
            WriteFailedSettling(draws);
        } catch (const std::exception& error) {
            // Still save the proposal and report the original settling failure.
            BCLog::OutError(std::string("Cannot save failed settling diagnostics: ") + error.what());
        }
    }
}
