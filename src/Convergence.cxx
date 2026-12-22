// Rank-normalized split diagnostics for independent cold chains.
// Vehtari et al. (2021), doi:10.1214/20-BA1221. The ESS truncation follows
// the initial positive/monotone sequence convention used by ArviZ.
#include "BCEngineMCMC.h"
#include "TargetConvergence.h"
#include <set>
#include <Math/QuantFuncMathCore.h>
#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TTree.h>
#include <TUUID.h>
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <complex>
#include <iomanip>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <system_error>

namespace {
using std::size_t;
using Values = std::vector<double>;
using Complex = std::complex<double>;
const double rhat_limit = 1.01;
const double undefined = std::numeric_limits<double>::quiet_NaN();

// Average tied ranks, including repeated Metropolis states. Keep the order
// within each split chain and use Blom's normal scores.
Values scores(const Values& x, double* median = nullptr)
{
    std::vector<size_t> order(x.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::sort(order.begin(), order.end(), [&](size_t i, size_t j) { return x[i] < x[j]; });
    if (median)
        *median = 0.5 * x[order[(x.size()-1)/2]] + 0.5 * x[order[x.size()/2]];
    Values z(x.size());
    for (size_t i = 0, end; i < order.size(); i = end) {
        end = i + 1;
        while (end < order.size() && x[order[end]] == x[order[i]]) ++end;
        const double rank = 0.5 * (double(i) + 1. + end);
        const double score = ROOT::Math::normal_quantile((rank - 0.375) / (x.size() + 0.25), 1.);
        for (size_t j = i; j < end; ++j) z[order[j]] = score;
    }
    return z;
}

// Power-of-two, unnormalized FFT. ROOT installations on batch nodes need
// not have the optional FFTW plugin. Reuse the roots for every chain.
void transform(std::vector<Complex>& x, const std::vector<Complex>& roots)
{
    const size_t n = x.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n / 2;
        for (; j & bit; bit /= 2) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(x[i], x[j]);
    }
    for (size_t half = 1; half < n; half *= 2) {
        const size_t step = n / (2 * half);
        for (size_t i = 0; i < n; i += 2 * half)
            for (size_t j = 0; j < half; ++j) {
                const Complex t = x[i+j+half] * roots[j*step];
                x[i+j+half] = x[i+j] - t;
                x[i+j] += t;
            }
    }
}

struct Moments {
    Values means;
    double within = 0., marginal = 0.;

    Moments(const Values& x, size_t n) : means(x.size()/n)
    {
        for (size_t c = 0; c < means.size(); ++c) {
            const auto start = x.begin() + c*n;
            means[c] = std::accumulate(start, start+n, 0.) / n;
            for (size_t j = 0; j < n; ++j) {
                const double d = start[j] - means[c];
                within += d*d;
            }
        }
        within /= double(means.size()) * (n-1);
        const double mean = std::accumulate(means.begin(), means.end(), 0.) / means.size();
        double between = 0.;
        for (double m : means) between += (m-mean)*(m-mean);
        marginal = within * ((n-1.) / n) + between / (means.size()-1);
    }
    double rhat() const { return within > 0. ? std::sqrt(marginal / within) : undefined; }

    double ess(const Values& x, size_t n) const
    {
        if (!(marginal > 0.)) return undefined;
        size_t padded = 1;
        while (padded < 2*n) padded *= 2;
        std::vector<Complex> roots(padded/2), work(padded), power(padded);
        const double angle = -2. * std::acos(-1.) / padded;
        for (size_t i = 0; i < roots.size(); ++i) roots[i] = std::polar(1., angle*i);
        // Sum the spectra before transforming back. The real autocovariance
        // is even, so the forward transform gives the same real part.
        for (size_t c = 0; c < means.size(); ++c) {
            for (size_t j = 0; j < n; ++j) work[j] = x[c*n+j] - means[c];
            std::fill(work.begin()+n, work.end(), Complex());
            transform(work, roots);
            for (size_t j = 0; j < padded; ++j) power[j] += std::norm(work[j]);
        }
        transform(power, roots);
        auto rho = [&](size_t j) {
            const double acov = power[j].real() / (double(padded) * x.size());
            return 1. - (within - acov) / marginal;
        };
        // Pair adjacent autocorrelations, retaining the positive even
        // endpoint at half weight. Bound negative autocorrelation gains.
        double even = 1., odd = rho(1), previous = 2., sum = 0.;
        for (size_t j = 2; j + 2 < n && even + odd > 0.; j += 2) {
            previous = std::min(previous, even + odd);
            sum += previous;
            even = rho(j);
            odd = rho(j+1);
        }
        const double tau = -1. + 2.*sum + std::max(0., even);
        return x.size() / std::max(tau, 1. / std::log10(double(x.size())));
    }
};

double quantile(Values& x, double prob)
{
    const double position = prob * (x.size()-1);
    const size_t i = size_t(position);
    std::nth_element(x.begin(), x.begin()+i, x.end());
    const double a = x[i], b = *std::min_element(x.begin()+i+1, x.end());
    return a + (position-i) * (b-a);
}

std::string csvName(const std::string& name)
{
    std::string quoted = "\"";
    for (char ch : name) {
        if (ch == '"') quoted += '"';
        quoted += ch;
    }
    return quoted + '"';
}

// Read just one scalar branch of the live output tree. Keep the writer's
// bindings and restore its last value, including on an incomplete read.
template <typename T, typename Consume>
void readColumn(TTree& tree, Long64_t first, const std::string& name, T& value, Consume consume)
{
    TBranch* branch = tree.GetBranch(name.c_str());
    if (!branch || static_cast<void*>(branch->GetAddress()) != &value ||
        branch->GetEntries() != tree.GetEntries())
        throw std::runtime_error("Missing or inconsistent production branch: " + name);
    const T saved = value;
    const Long64_t end = tree.GetEntries();
    for (Long64_t entry = first; entry < end; ++entry) {
        if (branch->GetEntry(entry) <= 0 || !consume(entry - first, value)) {
            value = saved;
            throw std::runtime_error("Invalid production entry in branch " + name);
        }
    }
    value = saved;
}
}

BCEngineMCMC::RankDiagnostics BCEngineMCMC::DiagnoseChains(
    const std::vector<double>& values, unsigned chains, unsigned ess_per_chain)
{
    RankDiagnostics result;
    if (chains < 2 || values.size() % chains || values.size()/chains < 8 || !ess_per_chain) {
        result.reason = "insufficient_or_invalid_input";
        return result;
    }
    const size_t draws = values.size()/chains, n = draws/2;
    Values split;
    split.reserve(2*n*chains);
    for (unsigned c = 0; c < chains; ++c) {
        const auto first = values.begin() + c*draws;
        if (!std::all_of(first, first+draws, [](double v){ return std::isfinite(v); })) {
            result.reason = "nonfinite";
            return result;
        }
        // Omit an odd middle draw rather than overlapping the two halves.
        split.insert(split.end(), first, first+n);
        split.insert(split.end(), first+draws-n, first+draws);
        if (std::all_of(split.end()-2*n, split.end(), [&](double v){ return v == *first; })) {
            result.reason = "stuck_chain";
            return result;
        }
    }

    double median;
    Values z = scores(split, &median);
    const Moments bulk(z, n);
    result.ess_bulk = bulk.ess(z, n);
    for (size_t i = 0; i < split.size(); ++i) z[i] = std::abs(split[i]-median);
    const double folded = Moments(scores(z), n).rhat();
    if (std::isfinite(folded) && std::isfinite(bulk.rhat()))
        result.rhat = std::max(bulk.rhat(), folded);

    // Thresholds use all original draws, then the indicator chains are split.
    z = values;
    const double lo = quantile(z, 0.05), hi = quantile(z, 0.95);
    z.resize(split.size());
    auto tail = [&](double q) {
        for (size_t i = 0; i < split.size(); ++i) z[i] = double(split[i] <= q);
        return Moments(z, n).ess(z, n);
    };
    const double lower = tail(lo), upper = tail(hi);
    if (std::isfinite(lower) && std::isfinite(upper)) result.ess_tail = std::min(lower, upper);
    const double minimum = double(chains) * ess_per_chain;
    auto flag = [&](const char* reason) {
        if (!result.reason.empty()) result.reason += '+';
        result.reason += reason;
    };
    if (!(result.rhat < rhat_limit)) flag("rhat");
    if (!(result.ess_bulk >= minimum)) flag("ess_bulk");
    if (!(result.ess_tail >= minimum)) flag("ess_tail");
    if (result.reason.empty()) result.reason = "ok";
    return result;
}

void BCEngineMCMC::SetConvergenceChecks(unsigned window_sweeps, unsigned ess_per_chain,
                                         const std::string& output, unsigned max_draws_per_chain)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure rank diagnostics before initialization");
    if (window_sweeps && !ess_per_chain)
        throw std::invalid_argument("The ESS target per cold chain must be positive");
    // A stride of ceil(retained/cap) keeps more than cap/2 draws, so 16 guarantees
    // eight and 2 * ess_per_chain guarantees at least ess_per_chain.
    if (window_sweeps && max_draws_per_chain &&
        max_draws_per_chain < std::max<unsigned long long>(16, 2ull * ess_per_chain))
        throw std::invalid_argument("The settling cap must be at least 16 and at least twice the ESS target per cold chain");
    fWarmup.convergence_window = window_sweeps;
    fWarmup.ess_per_chain = ess_per_chain;
    fWarmup.convergence_output = output;
    fWarmup.max_draws_per_chain = max_draws_per_chain;
}

void BCEngineMCMC::SetProductionPolicy(const ProductionPolicy& policy)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure production checks before initialization");
    fWarmup.production = policy;
    ResetPreRunStatus();
}

void BCEngineMCMC::ValidateProductionPolicy() const
{
    const auto& policy = fWarmup.production;
    if (policy.targets.empty()) {
        if (policy.max_iterations || policy.check_interval || policy.ess_advisory)
            throw std::invalid_argument("Production controls require a convergence target");
        return;
    }
    if (!fWarmup.convergence_window)
        throw std::invalid_argument("Targeted production requires convergence checks");
    if (policy.max_iterations || policy.check_interval) {
        if (policy.check_interval < GetNLag() || policy.max_iterations <= GetNIterationsRun() ||
            policy.max_iterations > unsigned(std::numeric_limits<int>::max()) ||
            policy.max_iterations / GetNLag() <= GetNIterationsRun() / GetNLag())
            throw std::invalid_argument("Set an interval >= lag and a production limit allowing additional retained draws");
    }
    if (!(policy.interval_tolerance > 0. && policy.interval_tolerance <= 1.) ||
        !(policy.scale_tolerance >= 0. && policy.scale_tolerance <= 1.))
        throw std::invalid_argument("Invalid interval or scale tolerance");
    std::set<std::string> seen;
    for (const auto& target : policy.targets) {
        unsigned matches = 0;
        for (unsigned p = 0; p < GetNParameters(); ++p)
            if (!GetParameter(p).Fixed() && GetParameter(p).GetName() == target.name) ++matches;
        if (matches != 1 || target.name.empty() || !seen.insert(target.name).second)
            throw std::invalid_argument("Expected a unique, free convergence target: " + target.name);
        if (target.bins < 2 || target.lower > target.upper ||
            !std::isfinite(target.lower) || !std::isfinite(target.upper))
            throw std::invalid_argument("Invalid convergence axis for " + target.name);
    }
}

BCEngineMCMC::DiagnosticDraws BCEngineMCMC::PrepareDiagnosticDraws(unsigned sweeps, bool production) const
{
    if (!fWarmup.convergence_window) return {};
    const unsigned retained = sweeps / GetNLag();
    if (GetNColdChains() < 2 || retained < 8 || !GetNFreeParameters())
        throw std::invalid_argument("Rank diagnostics need at least two cold chains, eight retained draws each and a free parameter");
    const unsigned cap = fWarmup.max_draws_per_chain ? fWarmup.max_draws_per_chain :
        unsigned(std::min<unsigned long long>(std::numeric_limits<unsigned>::max(), 100ull * fWarmup.ess_per_chain));
    DiagnosticDraws buffer;
    if (production && fMCMCFlagWriteChainToFile) {
        if (!fMCMCTree || !fMCMCTree->GetCurrentFile())
            throw std::runtime_error("Missing ROOT output tree for production convergence checks");
        // A pre-run may already have written entries into the same tree.
        buffer.first_entry = fMCMCTree->GetEntries();
        buffer.kept = retained;
        BCLog::OutSummary(Form(" --> Checking all %u retained production draws per cold chain from ROOT.", retained));
        return buffer;
    }
    if (!production)
        buffer.stride = retained / cap + (retained % cap != 0);
    buffer.kept = retained / buffer.stride;
    buffer.offset = retained - buffer.kept * buffer.stride;
    buffer.capacity = std::min(cap, buffer.kept);
    // Runs without chain output use one temporary file for all free parameters.
    if (buffer.kept > buffer.capacity) {
        if (std::numeric_limits<long>::max() / sizeof(double) / retained / GetNColdChains() < GetNFreeParameters())
            throw std::length_error("Production draws exceed temporary file offsets. Enable ROOT chain output.");
        buffer.spool.reset(std::tmpfile());
        if (!buffer.spool)
            throw std::runtime_error("Cannot create temporary file for production convergence checks");
        BCLog::OutSummary(" --> Buffering production draws in temporary storage for the full check.");
    }
    buffer.draws.resize(GetNParameters());
    for (unsigned p = 0; p < GetNParameters(); ++p)
        if (!GetParameter(p).Fixed()) buffer.draws[p].resize(size_t(buffer.capacity) * GetNColdChains());
    const double megabytes = 8e-6 * buffer.capacity * GetNColdChains() * GetNFreeParameters();
    BCLog::OutSummary(Form(" --> %s diagnostics: %u of %u retained draws per cold chain (stride %u), %.1f MB buffer.",
        production ? "Production" : "Settling", buffer.kept, retained, buffer.stride, megabytes));
    return buffer;
}

void BCEngineMCMC::RecordDiagnosticDraws(DiagnosticDraws& buffer, unsigned retained) const
{
    if (retained < buffer.offset || (retained - buffer.offset + 1) % buffer.stride) return;
    const size_t index = ((retained - buffer.offset + 1) / buffer.stride - 1) % buffer.capacity;
    const unsigned cold = GetNColdChains();
    for (unsigned p = 0; p < buffer.draws.size(); ++p) {
        if (buffer.draws[p].empty()) continue;
        for (unsigned c = 0; c < cold; ++c)
            buffer.draws[p][c*size_t(buffer.capacity) + index] = fMCMCStates[c].parameters[p];
    }
    if (buffer.spool && index + 1 == buffer.capacity) {
        // Each block contains one contiguous run of chains per free parameter.
        // A checkpoint never commits a partial block. Previous reads can
        // leave the cursor in the middle of the file.
        if (std::fseek(buffer.spool.get(), 0, SEEK_END))
            throw std::runtime_error("Cannot append diagnostic block");
        for (const auto& column : buffer.draws) {
            if (column.empty()) continue;
            for (unsigned c = 0; c < cold; ++c)
                if (std::fwrite(column.data() + size_t(c)*buffer.capacity, sizeof(double), index+1,
                                buffer.spool.get()) != index+1)
                    throw std::runtime_error("Cannot buffer production draws in temporary storage");
        }
    }
}

void BCEngineMCMC::DiagnosticDraws::ReadSpoolColumn(std::vector<double>& column, unsigned chains,
                                                    unsigned free_parameters, unsigned index) const
{
    // The file is ordered by block, free parameter, cold chain, then draw.
    // Skip all preceding blocks and the preceding parameters of this block.
    for (size_t start = 0; start + capacity <= kept; start += capacity) {
        const size_t count = capacity;
        const size_t offset = (start * free_parameters + count * index) * chains;
        if (std::fseek(spool.get(), long(offset * sizeof(double)), SEEK_SET) != 0)
            throw std::runtime_error("Cannot seek to temporary production draws");
        for (unsigned c = 0; c < chains; ++c)
            if (std::fread(column.data() + size_t(c)*kept + start, sizeof(double), count, spool.get()) != count)
                throw std::runtime_error("Cannot read temporary production draws");
    }
}

void BCEngineMCMC::DiagnosticDraws::CopyTail(std::vector<double>& column, unsigned chains, unsigned p) const
{
    const size_t count = kept % capacity;
    for (unsigned c = 0; c < chains; ++c)
        std::copy_n(draws[p].begin() + size_t(c)*capacity, count, column.begin() + size_t(c+1)*kept - count);
}

void BCEngineMCMC::AssessDiagnosticDraws(DiagnosticDraws& buffer, bool production)
{
    const auto started = std::chrono::steady_clock::now();
    const char* phase = production ? "production" : "settling";
    const unsigned chains = GetNColdChains();
    const size_t total = size_t(buffer.kept) * chains;
    Values column;
    if (buffer.first_entry >= 0) {
        if (!fMCMCTree || !fMCMCTree->GetCurrentFile() ||
            fMCMCTree->GetEntries() - buffer.first_entry != Long64_t(total) ||
            fMCMCTree->FlushBaskets() < 0 || fMCMCTree->AutoSave("SaveSelf") <= 0 ||
            fMCMCTree->GetCurrentFile()->TestBit(TFile::kWriteError))
            throw std::runtime_error("Incomplete ROOT chain for production convergence checks");
        // InChainFillTree writes the cold slots in order at each retained sweep.
        readColumn(*fMCMCTree, buffer.first_entry, "Chain", fMCMCTree_Chain,
                   [chains](Long64_t row, unsigned c) { return c == row % chains; });
        readColumn(*fMCMCTree, buffer.first_entry, "Phase", fMCMCPhase,
                   [](Long64_t, Phase value) { return value == kMainRun; });
        column.resize(total);
    } else if (buffer.spool) {
        if (std::fflush(buffer.spool.get()) != 0)
            throw std::runtime_error("Cannot flush temporary production draws");
        column.resize(total);
    }
    const auto& policy = fWarmup.production;
    const bool targeted = !policy.targets.empty();
    std::map<std::string, const ConvergenceTarget*> targets;
    for (const auto& t : policy.targets) targets.emplace(t.name, &t);
    std::map<std::string, BATTarget::Histograms> histograms;
    std::map<std::string, Values> slow;
    std::vector<std::pair<std::string,RankDiagnostics>> results;
    bool invalid = false, stuck = false, low_ess = false, high_rhat = false;
    unsigned failed = 0;
    for (unsigned p = 0; p < GetNParameters(); ++p) {
        if (GetParameter(p).Fixed()) continue;
        const std::string& name = GetParameter(p).GetName();
        if (buffer.first_entry >= 0) {
            readColumn(*fMCMCTree, buffer.first_entry, GetParameter(p).GetSafeName(),
                       fMCMCTree_State.parameters.at(p), [&](Long64_t row, double value) {
                column[(row % chains) * buffer.kept + row / chains] = value;
                return true;
            });
        } else if (buffer.spool) {
            buffer.ReadSpoolColumn(column, chains, GetNFreeParameters(), results.size());
            buffer.CopyTail(column, chains, p);
        } else if (buffer.kept < buffer.capacity) {
            column.resize(total);
            buffer.CopyTail(column, chains, p);
        }
        const Values& draws = column.empty() ? buffer.draws[p] : column;
        results.emplace_back(name, DiagnoseChains(draws, chains, fWarmup.ess_per_chain));
        const auto& d = results.back().second;
        if (!d.Passed()) {
            ++failed;
            BCLog::OutWarning(Form("%s: %s failed %s (rank split R-hat %.7g, bulk ESS %.6g, tail ESS %.6g)",
                phase, name.c_str(), d.reason.c_str(), d.rhat, d.ess_bulk, d.ess_tail));
        }
        if (!targeted) continue;
        if (d.reason == "stuck_chain") { stuck = true; continue; }
        if (!std::isfinite(d.rhat) || !std::isfinite(d.ess_bulk) || !std::isfinite(d.ess_tail)) {
            invalid = true;
            continue;
        }
        const auto it = targets.find(name);
        if (it == targets.end()) {
            if (production && !d.Passed()) {
                auto& means = slow[name];
                for (unsigned c = 0; c < chains; ++c) {
                    const auto first = draws.begin() + size_t(c)*buffer.kept;
                    means.push_back(std::accumulate(first, first+buffer.kept, 0.L)/buffer.kept);
                }
            }
            continue;
        }
        high_rhat |= d.rhat >= rhat_limit;
        low_ess |= std::min(d.ess_bulk,d.ess_tail) < double(chains)*fWarmup.ess_per_chain;
        if (production) {
            auto axis = *it->second;
            ResolveConvergenceAxis(axis);
            if (axis.bins < 2 || axis.lower > axis.upper ||
                !std::isfinite(axis.lower) || !std::isfinite(axis.upper))
                throw std::runtime_error("Invalid reporting axis for " + name);
            histograms.emplace(name, BATTarget::Histograms(draws, chains, axis));
        }
    }
    if (results.empty()) throw std::logic_error("No free parameter was checked");
    const bool canExtend = production && unsigned(fMCMCCurrentIteration) / GetNLag() < policy.max_iterations / GetNLag();
    const auto groups = BATTarget::nuisancePartitions(slow);
    std::map<std::string,BATTarget::Stability> scores;
    bool stable = true, clipped = false, marginal_warning = false;
    for (const auto& entry : histograms) {
        auto& score = scores[entry.first];
        auto& recheck = fWarmup.nuisance_rechecks[entry.first];
        score = entry.second.assess(policy, groups, recheck);
        recheck = score.isolated;
        if (!canExtend && score.confirmation == "pending") score.confirmation = "unconfirmed";
        if (score.confirmation != "none")
            BCLog::OutSummary(entry.first + ": isolated nuisance comparison " + score.confirmation);
        if (score.outside)
            BCLog::OutWarning(Form("%s: %zu draws outside the reporting histogram", entry.first.c_str(), score.outside));
        if (!score.passed())
            BCLog::OutWarning(Form("%s: unstable HPD regions (%s, topology %d, gaps %.4g / %.4g, scale %.4g)",
                entry.first.c_str(), score.worst.c_str(), int(score.topology), score.gap68, score.gap95, score.scale_gap));
        else if (score.topology)
            BCLog::OutWarning(entry.first + ": a split sample has a one-bin gap in a connected pooled HPD region.");
        if (score.zeroWarning())
            BCLog::OutWarning(entry.first + ": 95% exclusion of zero is unresolved at histogram resolution ("
                              + score.zero_split + ").");
        stable &= score.passed();
        clipped |= score.clipped;
        marginal_warning |= score.topology || score.zeroWarning();
        // A completely clipped sample can also leave a split with no
        // visible bins. Point the user to the reporting axis in that case.
        invalid |= score.invalid && !score.clipped;
    }
    auto& s = fWarmup.status;
    s.targeted = targeted;
    // A non-finite diagnostic or a frozen parameter is never a nuisance warning.
    const bool healthy = !invalid && !stuck && !high_rhat;
    const bool accept = targeted ? healthy && stable && (!production || !low_ess || policy.ess_advisory) : !failed;
    if (production) {
        ++s.production_checks;
        s.production_sweeps = fMCMCCurrentIteration;
        s.nuisance_failures = slow.size();
        s.production_accepted = accept;
        if (accept) s.production_decision = (failed || marginal_warning) ? "accepted_with_warnings" : "accepted";
        else if (!targeted) s.production_decision = "failed";
        else if (invalid) s.production_decision = "invalid";
        else if (clipped) s.production_decision = "review_range";
        // Moving chains can continue to improve across many checkpoints.
        // An elevated target R-hat requests retuning only at the cap.
        else if (stuck) s.production_decision = "retune";
        else if (canExtend) s.production_decision = "continue";
        else s.production_decision = high_rhat ? "retune" : "limit_reached";
        s.posterior_convergence_assessed = s.production_decision != "continue";
        s.posterior_convergence_passed = s.posterior_convergence_assessed && !failed && stable;
    } else {
        s.settling_check_assessed = true;
        s.settling_check_passed = accept;
        if (!accept) {
            s.stage = "failed";
            s.stop_reason = "settling_check_failed";
            if (targeted) s.production_decision = invalid ? "invalid" : "retune";
        }
    }

    std::ostringstream rows;
    rows.imbue(std::locale::classic());
    rows << std::setprecision(17);
    const bool interim = production && !s.posterior_convergence_assessed;
    for (const auto& item : results) {
        const auto& name = item.first;
        const auto& d = item.second;
        rows << (interim ? "checkpoint" : phase) << ',' << csvName(name) << ',' << chains << ',' << buffer.kept
             << ',' << GetNLag() << ',' << buffer.stride << ',' << d.rhat << ',' << d.ess_bulk << ',' << d.ess_tail
             << ',' << rhat_limit << ',' << double(chains)*fWarmup.ess_per_chain << ','
             << d.Passed() << ',' << d.reason;
        if (targeted) {
            rows << ',' << targets.count(name) << ',' << s.production_checks << ',' << s.production_decision;
            const auto found = scores.find(name);
            if (found != scores.end()) {
                const auto& z = found->second;
                const auto& h = histograms.at(name);
                rows << ',' << z.passed() << ',' << z.gap68 << ',' << z.gap95 << ',' << z.scale_gap
                     << ',' << z.topology << ',' << z.outside << ',' << csvName(z.worst)
                     << ',' << z.zero_changed << ',' << z.clipped << ',' << z.incompatible
                     << ',' << h.lower << ',' << h.lower + h.width*h.pooled.size() << ',' << h.pooled.size()
                     << ',' << z.zeroWarning() << ',' << csvName(z.zero_split)
                     << ',' << z.partitions << ',' << z.failed_partitions << ',' << z.confirmation << ',';
                for (std::size_t i = 0; i < z.isolated.size(); ++i)
                    rows << (i == 0 ? "" : i == z.isolated.size()/2 ? " / " : " ") << z.isolated[i];
                BCLog::OutSummary(Form(" --> Check %u at %u sweeps: %s, R-hat %.6g, bulk/tail ESS %.5g/%.5g, "
                    "HPD gaps %.4g/%.4g, scale gap %.4g, worst split %s.",
                    s.production_checks, s.production_sweeps, name.c_str(), d.rhat, d.ess_bulk, d.ess_tail,
                    z.gap68, z.gap95, z.scale_gap, z.worst.c_str()));
            } else rows << std::string(19, ',');
        }
        rows << '\n';
    }
    BCLog::OutSummary(Form(" --> %s diagnostics: %s (%u of %zu failed rank or ESS checks, rank split R-hat < %.3g, bulk and tail ESS >= %.0f).",
        phase, production ? s.production_decision.c_str() : (accept ? "passed" : "FAILED"),
        failed, results.size(), rhat_limit, double(chains)*fWarmup.ess_per_chain));
    if (!fWarmup.convergence_output.empty()) {
        std::string header = "phase,parameter,chains,draws_per_chain,lag,stride,rhat,ess_bulk,ess_tail,rhat_limit,min_ess,passed,reason";
        if (targeted) header += ",target,check,decision,stable,gap68,gap95,scale_gap,topology_changed,outside,worst_split,zero95_changed,clipped,incompatible_regions,axis_min,axis_max,axis_bins"
                               ",zero95_warning,zero95_split,partitions,failed_partitions,nuisance_confirmation,isolated_chains";
        // Keep only the settling rows and the latest complete production snapshot.
        // This bounds memory and avoids quadratic log growth on long runs.
        if (!production) fWarmup.settling_rows = rows.str();
        WriteStatusFile(fWarmup.convergence_output, header + "\n" + fWarmup.settling_rows + (production ? rows.str() : ""));
    }
    if (production) UpdatePreRunStatusOutput();
    if (production && targeted) {
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
        BCLog::OutSummary(Form(" --> Check %u took %.3f s for %zu parameters and %zu retained draws each.",
                               s.production_checks, elapsed.count(), results.size(), total));
    }
}

void BCEngineMCMC::WriteFailedSettling(const DiagnosticDraws& buffer) const
{
    // Settling never spills to disk. Preserve exactly the cold draws used by
    // the check, without calling the model or touching the production tree.
    const unsigned chains = GetNColdChains();
    if (buffer.empty() || buffer.kept != buffer.capacity || buffer.draws.size() != GetNParameters())
        throw std::logic_error("Incomplete settling buffer");
    std::string path = fMCMCOutputFilename;
    if (path.size() >= 5 && path.compare(path.size()-5, 5, ".root") == 0)
        path.resize(path.size()-5);
    path += "_failed_settling.root";
    // Publish only a closed, complete file. An interrupted or failed write
    // must not replace a previous diagnostic file with a partial tree.
    const std::string temporary = path + ".tmp." + TUUID().AsString();
    TDirectory::TContext context;
    TFile file(temporary.c_str(), "CREATE", "Failed settling - diagnostics only");
    if (file.IsZombie() || !file.IsWritable()) throw std::runtime_error("Cannot create " + temporary);
    try {
        TNamed status("fit_status", "settling_check_failed");
        if (status.Write() <= 0) throw std::runtime_error("Cannot write status to " + path);
        unsigned chain = 0, iteration = 0;
        Values row(GetNParameters());
        TTree tree("failed_settling", "Failed fixed-proposal settling - diagnostics only");
        if (!tree.Branch("Chain", &chain, "chain/i") ||
            !tree.Branch("Iteration", &iteration, "iteration/i"))
            throw std::runtime_error("Cannot create identifiers in " + path);
        std::set<std::string> names{"Chain", "Iteration", tree.GetName(), status.GetName()};
        for (unsigned p = 0; p < GetNParameters(); ++p) {
            const auto& parameter = GetParameter(p);
            if (parameter.Fixed()) continue;
            const auto& values = buffer.draws[p];
            if (values.size() != size_t(chains)*buffer.kept)
                throw std::logic_error("Incomplete draw column for " + parameter.GetName());
            std::string name = parameter.GetSafeName();
            while (name.empty() || !names.insert(name).second) name = "parameter_" + name;
            if (!tree.Branch(name.c_str(), &row[p], (name + "/D").c_str()))
                throw std::runtime_error("Cannot create branch " + name);

            // Use the full observed range, even when the chain is stuck or a
            // reporting range would clip the tails. Keep nonfinite draws in
            // the tree but exclude them from the histogram.
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (double x : values) {
                if (!std::isfinite(x)) continue;
                lo = std::min(lo, x);
                hi = std::max(hi, x);
            }
            if (lo > hi) lo = hi = 0.;
            const double scale = std::max(std::abs(lo), std::abs(hi));
            const double pad = lo < hi ? std::max(0.01*(hi-lo), std::numeric_limits<double>::epsilon()*scale)
                                       : 0.01*(scale > 0. ? scale : 1.);
            const std::string title = "Failed settling (diagnostics only);" + parameter.GetName() + ";Draws";
            TH1D marginal(name.c_str(), title.c_str(), parameter.GetNbins(), lo-pad, hi+pad);
            marginal.SetDirectory(nullptr);
            for (double x : values)
                if (std::isfinite(x)) marginal.Fill(x);
            if (marginal.Write() <= 0) throw std::runtime_error("Cannot write marginal " + name);
        }
        const unsigned start = fWarmup.status.settling_sweeps - fWarmup.convergence_window;
        for (unsigned i = 0; i < buffer.kept; ++i) {
            // Invert RecordDiagnosticDraws, including its initial offset.
            iteration = start + (buffer.offset + (i+1)*buffer.stride)*GetNLag();
            for (chain = 0; chain < chains; ++chain) {
                const size_t index = size_t(chain)*buffer.kept + i;
                for (unsigned p = 0; p < row.size(); ++p)
                    if (!buffer.draws[p].empty()) row[p] = buffer.draws[p][index];
                if (tree.Fill() < 0) throw std::runtime_error("Cannot fill " + path);
            }
        }
        if (tree.Write("", TObject::kOverwrite) <= 0)
            throw std::runtime_error("Cannot write tree to " + path);
    } catch (...) {
        file.Close();
        std::remove(temporary.c_str());
        throw;
    }
    file.Close();
    if (file.TestBit(TFile::kWriteError) || std::rename(temporary.c_str(), path.c_str()) != 0) {
        const int error = file.TestBit(TFile::kWriteError) ? EIO : errno;
        std::remove(temporary.c_str());
        throw std::system_error(error, std::generic_category(), "Cannot save " + path);
    }
    BCLog::OutWarning(Form("Failed settling: saved %u draws per cold chain in %s for diagnostics only.",
                           buffer.kept, path.c_str()));
}

void BCEngineMCMC::CheckSettlingResult() const
{
    if (fWarmup.convergence_window && !fWarmup.status.settling_check_passed)
        throw std::runtime_error("Fixed-proposal settling failed the convergence checks. Production was not started.");
}
