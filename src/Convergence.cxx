// Rank-normalized split diagnostics for independent cold chains.
// Vehtari et al. (2021), doi:10.1214/20-BA1221. The ESS truncation follows
// the initial positive/monotone sequence convention used by ArviZ.
#include "BCEngineMCMC.h"
#include <Math/QuantFuncMathCore.h>
#include <TBranch.h>
#include <TFile.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>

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
    if (buffer.spool && (index + 1 == buffer.capacity || retained + 1 == buffer.kept)) {
        // Each block contains one contiguous run of chains per free parameter.
        // The last block can be short. Do not write stale entries from the preceding block.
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
    for (size_t start = 0; start < kept; start += capacity) {
        const size_t count = std::min<size_t>(capacity, kept - start);
        const size_t offset = (start * free_parameters + count * index) * chains;
        if (std::fseek(spool.get(), long(offset * sizeof(double)), SEEK_SET) != 0)
            throw std::runtime_error("Cannot seek to temporary production draws");
        for (unsigned c = 0; c < chains; ++c)
            if (std::fread(column.data() + size_t(c)*kept + start, sizeof(double), count, spool.get()) != count)
                throw std::runtime_error("Cannot read temporary production draws");
    }
}

void BCEngineMCMC::AssessDiagnosticDraws(DiagnosticDraws& buffer, bool production)
{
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
        buffer.draws.clear();
        column.resize(total);
    }
    std::ostringstream rows;
    rows.imbue(std::locale::classic());
    rows << std::setprecision(17);
    unsigned failed = 0, checked = 0;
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
            buffer.ReadSpoolColumn(column, chains, GetNFreeParameters(), checked);
        }
        const auto d = DiagnoseChains(column.empty() ? buffer.draws[p] : column, chains, fWarmup.ess_per_chain);
        ++checked;
        if (!d.Passed()) {
            ++failed;
            BCLog::OutWarning(Form("%s: %s failed %s (rank split R-hat %.7g, bulk ESS %.6g, tail ESS %.6g)",
                phase, name.c_str(), d.reason.c_str(), d.rhat, d.ess_bulk, d.ess_tail));
        }
        rows << phase << ',' << csvName(name) << ',' << chains << ',' << buffer.kept
             << ',' << GetNLag() << ',' << buffer.stride << ',' << d.rhat << ',' << d.ess_bulk << ',' << d.ess_tail
             << ',' << rhat_limit << ',' << double(chains)*fWarmup.ess_per_chain << ','
             << d.Passed() << ',' << d.reason << '\n';
    }
    if (!checked) throw std::logic_error("No free parameter was checked");
    BCLog::OutSummary(Form(" --> %s diagnostics: %s (%u of %u failed, rank split R-hat < %.3g, bulk and tail ESS >= %.0f).",
        phase, failed ? "FAILED" : "passed", failed, checked, rhat_limit, double(chains)*fWarmup.ess_per_chain));
    if (!production) fWarmup.settling_rows = rows.str();
    if (!fWarmup.convergence_output.empty()) {
        const std::string header = "phase,parameter,chains,draws_per_chain,lag,stride,rhat,ess_bulk,ess_tail,rhat_limit,min_ess,passed,reason\n";
        WriteStatusFile(fWarmup.convergence_output, header + fWarmup.settling_rows + (production ? rows.str() : ""));
    }
    auto& s = fWarmup.status;
    if (production) {
        s.posterior_convergence_assessed = true;
        s.posterior_convergence_passed = !failed;
        UpdatePreRunStatusOutput();
    } else {
        s.settling_check_assessed = true;
        s.settling_check_passed = !failed;
        if (failed) {
            s.stage = "failed";
            s.stop_reason = "settling_check_failed";
        }
    }
}

void BCEngineMCMC::CheckSettlingResult() const
{
    if (fWarmup.convergence_window && !fWarmup.status.settling_check_passed)
        throw std::runtime_error("Fixed-proposal settling did not pass the rank R-hat and ESS checks. Production was not started.");
}
