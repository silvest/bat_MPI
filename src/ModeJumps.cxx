// Mode-jump ("darting") Metropolis move between the modes of a library.
//
// Parallel tempering, interval jumps and gap filling move a replica between separated
// modes only if some temperature connects them. When modes differ jointly in many
// parameters (signs of a block of coefficients together with continuous parameters
// that set their scale), no temperature of a practical ladder may do so, and every
// cold chain keeps the mode it started in. This move proposes the corresponding point
// of another known mode directly.
//
// Detailed balance. Mode k has a center m_k and a lower-triangular Cholesky factor L_k
// over the library parameters S; its dart is D_k = {x : |z_k(x)| < r}, with the
// whitened coordinate z_k(x) = L_k^{-1} (x_S - m_k). Let A_k be the part of D_k that
// lies in no other dart. From x in A_i (and only from there) the move draws j != i
// uniformly and proposes T_ij(x), which replaces x_S by m_j + L_j z_i(x). T_ij keeps z,
// so it maps D_i onto D_j, and T_ji inverts it; the proposal is kept only if T_ij(x)
// lies in A_j, so T_ij restricted to A_i n T_ij^{-1}(A_j) is a bijection whose inverse
// is the restriction of T_ji. Its Jacobian is |det L_j| / |det L_i|. With the uniform
// choice of j in both directions, the Metropolis ratio
//   pi(T_ij(x)) |det L_j| / (pi(x) |det L_i|)
// satisfies detailed balance for the replica's tempered target pi, for any library.
// States outside every A_k do not move. Any partition of the darts into disjoint regions
// A_k inside D_k serves: with SetModeJumpRegions(kModeJumpNearest), A_k holds the states
// of D_k closer to m_k, in |z_k|, than to the center of every other dart containing them;
// the argument above holds unchanged. Attempting the move with a fixed probability
// per sweep is a state-independent mixture with the identity, and the composition with
// local moves, interval jumps and exchanges preserves every tempered target.
//
// Gap-free coordinates. A library parameter with a disjoint flat prior may be described
// by its gap-free coordinate u = G(x), the allowed width below x: G is a bijection from
// the union of the intervals onto [0, total width], a translation on each interval, so
// the Jacobian of the move is still |det L_j| / |det L_i|. Every x_S above is then
// G(x_S); a state inside a gap (a hot replica with gap filling) lies in no dart, and a
// proposal with u outside [0, total width] is rejected without evaluation.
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
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
std::string quote(const std::string& value)
{
    std::string result = "\"";
    for (char c : value) { if (c == '"') result += '"'; result += c; }
    return result + '"';
}

// Read a double-quoted token (a doubled quote stands for one quote).
bool readQuoted(std::istream& in, std::string& value)
{
    value.clear();
    char c;
    if (!(in >> c) || c != '"') return false;
    while (in.get(c)) {
        if (c != '"') { value += c; continue; }
        if (in.peek() == '"') { in.get(c); value += '"'; continue; }
        return true;
    }
    return false;
}

// Gap-free coordinate of x: the allowed width below it. False if x lies in no interval.
bool toGapFree(const BCEngineMCMC::ModeJumpIntervals& intervals, double x, double& u)
{
    double below = 0.;
    for (const auto& interval : intervals) {
        if (x < interval.first) return false;
        if (x <= interval.second) { u = below + (x - interval.first); return true; }
        below += interval.second - interval.first;
    }
    return false;
}

// Inverse of toGapFree; false if u lies outside [0, total width]. A u at the joint of two
// intervals maps to the upper end of the lower one, as BCDisjointFlatPrior does.
bool fromGapFree(const BCEngineMCMC::ModeJumpIntervals& intervals, double u, double& x)
{
    if (!(u >= 0.)) return false;
    double below = 0.;
    for (const auto& interval : intervals) {
        const double width = interval.second - interval.first;
        if (u <= below + width) { x = std::min(interval.first + (u - below), interval.second); return true; }
        below += width;
    }
    return false;
}

// Whitened coordinate z = L^{-1} (y - m) by forward substitution; returns |z|^2, or
// stops early (returning a value above limit2) once the partial sum exceeds limit2.
double whiten(const BCEngineMCMC::ModeJump& mode, const std::vector<double>& y, double limit2, std::vector<double>& z)
{
    const size_t d = y.size();
    z.resize(d);
    double norm2 = 0.;
    for (size_t i = 0; i < d; ++i) {
        double v = y[i] - mode.mean[i];
        const double* row = &mode.cholesky[i * d];
        for (size_t l = 0; l < i; ++l) v -= row[l] * z[l];
        z[i] = v / row[i];
        norm2 += z[i] * z[i];
        if (!(norm2 < limit2)) return std::numeric_limits<double>::infinity();
    }
    return norm2;
}
}

std::vector<double> BCEngineMCMC::CheckModeJumpLibrary(const std::vector<std::string>& parameters,
        const std::vector<ModeJump>& modes, double radius, const std::vector<ModeJumpIntervals>& intervals)
{
    const size_t d = parameters.size();
    if (!d)
        throw std::invalid_argument("Mode jumps need at least one parameter");
    std::set<std::string> names;
    for (const std::string& name : parameters)
        if (name.empty() || !names.insert(name).second)
            throw std::invalid_argument("Mode-jump parameters must be nonempty and distinct; got \"" + name + "\" twice or empty");
    if (!intervals.empty() && intervals.size() != d)
        throw std::invalid_argument(Form("Mode jumps need intervals for none or all %u parameters (empty for a parameter "
                                         "without gaps); got %u", unsigned(d), unsigned(intervals.size())));
    for (size_t q = 0; q < intervals.size(); ++q) {
        const ModeJumpIntervals& iv = intervals[q];
        if (iv.size() == 1)
            throw std::invalid_argument("Mode-jump parameter " + parameters[q] + " needs at least two intervals, or none");
        for (size_t k = 0; k < iv.size(); ++k)
            if (!std::isfinite(iv[k].first) || !std::isfinite(iv[k].second) || !(iv[k].first < iv[k].second) ||
                (k && !(iv[k - 1].second < iv[k].first)))
                throw std::invalid_argument("The intervals of mode-jump parameter " + parameters[q]
                                            + " must be finite, increasing and separated by gaps");
    }
    if (modes.size() < 2)
        throw std::invalid_argument("Mode jumps need at least two modes");
    if (!std::isfinite(radius) || radius <= 0.)
        throw std::invalid_argument("Mode jumps need a finite dart radius above 0");
    std::set<std::string> labels;
    std::vector<double> log_det;
    for (const ModeJump& mode : modes) {
        if (mode.label.empty() || !labels.insert(mode.label).second)
            throw std::invalid_argument("Mode labels must be nonempty and distinct; got \"" + mode.label + "\" twice or empty");
        if (mode.mean.size() != d || mode.cholesky.size() != d * d)
            throw std::invalid_argument(Form("Mode %s needs %u center values and %u Cholesky entries; it has %u and %u",
                mode.label.data(), unsigned(d), unsigned(d * d), unsigned(mode.mean.size()), unsigned(mode.cholesky.size())));
        double sum = 0.;
        for (size_t i = 0; i < d; ++i) {
            if (!std::isfinite(mode.mean[i]))
                throw std::invalid_argument("Mode " + mode.label + " has a non-finite center");
            for (size_t l = 0; l < d; ++l) {
                const double v = mode.cholesky[i * d + l];
                if (!std::isfinite(v) || (l > i && v != 0.))
                    throw std::invalid_argument("The Cholesky factor of mode " + mode.label
                                                + " must be finite and lower triangular");
            }
            const double diag = mode.cholesky[i * d + i];
            if (!(diag > 0.))
                throw std::invalid_argument("The Cholesky factor of mode " + mode.label + " needs a positive diagonal");
            sum += std::log(diag);
        }
        log_det.push_back(sum);
    }
    return log_det;
}

std::vector<unsigned> BCEngineMCMC::FindModeJumpParameters(const std::vector<std::string>& names,
        const std::vector<ModeJumpIntervals>& intervals) const
{
    std::vector<unsigned> indices;
    for (size_t q = 0; q < names.size(); ++q) {
        const std::string& name = names[q];
        unsigned p = 0;
        while (p < GetNParameters() && GetParameter(p).GetName() != name) ++p;
        if (p == GetNParameters())
            throw std::invalid_argument("Mode jumps: unknown parameter " + name);
        if (GetParameter(p).Fixed())
            throw std::invalid_argument("Mode jumps: parameter " + name + " is fixed");
        if (q < intervals.size() && !intervals[q].empty()) {
            // The gap-free coordinate must be that of the parameter's own prior.
            const BCDisjointFlatPrior* prior = dynamic_cast<const BCDisjointFlatPrior*>(GetParameter(p).GetPrior().get());
            ModeJumpIntervals own;
            if (prior) own = prior->GetIntervals();
            std::sort(own.begin(), own.end());
            bool same = own.size() == intervals[q].size();
            for (size_t k = 0; same && k < own.size(); ++k) {
                const double tolerance = 1e-12 * (1. + std::abs(own[k].first) + std::abs(own[k].second));
                same = std::abs(own[k].first - intervals[q][k].first) <= tolerance &&
                       std::abs(own[k].second - intervals[q][k].second) <= tolerance;
            }
            if (!same)
                throw std::invalid_argument("Mode jumps: the intervals of parameter " + name +
                                            (prior ? " differ from those of its disjoint flat prior"
                                                   : " need a disjoint flat prior (BCDisjointFlatPrior)"));
        }
        indices.push_back(p);
    }
    return indices;
}

bool BCEngineMCMC::ModeJumpCoordinates(const std::vector<double>& x, std::vector<double>& y) const
{
    const ModeJumping& M = fModeJumps;
    const size_t d = M.parameters.size();
    y.resize(d);
    for (size_t q = 0; q < d; ++q) {
        const double v = x[M.parameters[q]];
        if (q < M.intervals.size() && !M.intervals[q].empty()) {
            if (!toGapFree(M.intervals[q], v, y[q])) return false;
        } else
            y[q] = v;
    }
    return true;
}

void BCEngineMCMC::SetModeJumps(const std::vector<std::string>& parameters, const std::vector<ModeJump>& modes,
                                double radius, double probability, const std::vector<ModeJumpIntervals>& intervals)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure mode jumps before MCMC initialization");
    // Probability 1 is excluded for the reason given at SetIntervalJumps().
    if (!std::isfinite(probability) || probability <= 0. || probability >= 1.)
        throw std::invalid_argument("Mode jumps need a probability per sweep in (0, 1)");
    std::vector<double> log_det = CheckModeJumpLibrary(parameters, modes, radius, intervals);
    // Check the names now if the parameters already exist; MCMC initialization checks again.
    std::vector<unsigned> indices;
    if (GetNParameters()) indices = FindModeJumpParameters(parameters, intervals);
    ModeJumping& M = fModeJumps;
    M.enabled = true;
    M.probability = probability;
    M.radius = radius;
    M.names = parameters;
    M.modes = modes;
    M.intervals = intervals;
    M.log_det.swap(log_det);
    M.parameters.swap(indices);
}

void BCEngineMCMC::SetModeJumps(const std::string& library, double probability)
{
    std::vector<std::string> parameters;
    std::vector<ModeJump> modes;
    std::vector<ModeJumpIntervals> intervals;
    double radius = 0.;
    ReadModeJumpLibrary(library, parameters, modes, radius, &intervals);
    SetModeJumps(parameters, modes, radius, probability, intervals);
}

void BCEngineMCMC::DisableModeJumps()
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure mode jumps before MCMC initialization");
    ModeJumping& M = fModeJumps;
    M.enabled = false;
    M.names.clear();
    M.modes.clear();
    M.intervals.clear();
    M.log_det.clear();
    M.parameters.clear();
}

void BCEngineMCMC::ReadModeJumpLibrary(const std::string& filename, std::vector<std::string>& parameters,
                                       std::vector<ModeJump>& modes, double& radius,
                                       std::vector<ModeJumpIntervals>* intervals)
{
    std::ifstream in(filename.c_str());
    if (!in) throw std::runtime_error("Cannot open mode-jump library: " + filename);
    in.imbue(std::locale::classic());
    const std::string where = "Mode-jump library " + filename + ": ";
    auto expect = [&](const char* keyword) {
        std::string word;
        if (!(in >> word) || word != keyword)
            throw std::invalid_argument(where + "expected " + keyword + (word.empty() ? std::string() : ", found " + word));
    };
    expect("BAT_MODE_JUMPS");
    unsigned version = 0;
    if (!(in >> version) || (version != 1 && version != 2))
        throw std::invalid_argument(where + "unsupported version (expected 1 or 2)");
    expect("PARAMETERS");
    unsigned d = 0;
    if (!(in >> d) || !d) throw std::invalid_argument(where + "bad parameter count");
    std::vector<std::string> names(d);
    std::vector<ModeJumpIntervals> gaps;
    bool any = false;
    for (std::string& name : names) {
        if (!readQuoted(in, name)) throw std::invalid_argument(where + "bad parameter name");
        if (version < 2) continue;
        unsigned n = 0;
        if (!(in >> n)) throw std::invalid_argument(where + "bad interval count of parameter " + name);
        gaps.emplace_back(n);
        for (auto& interval : gaps.back())
            if (!(in >> interval.first >> interval.second))
                throw std::invalid_argument(where + "bad intervals of parameter " + name);
        any |= n > 0;
    }
    if (!any) gaps.clear();
    if (any && !intervals)
        throw std::invalid_argument(where + "describes parameters in their gap-free coordinate; read it with intervals");
    expect("RADIUS");
    double r = 0.;
    if (!(in >> r)) throw std::invalid_argument(where + "bad radius");
    expect("MODES");
    unsigned K = 0;
    if (!(in >> K)) throw std::invalid_argument(where + "bad mode count");
    std::vector<ModeJump> library(K);
    for (ModeJump& mode : library) {
        expect("MODE");
        if (!readQuoted(in, mode.label)) throw std::invalid_argument(where + "bad mode label");
        mode.mean.resize(d);
        mode.cholesky.assign(size_t(d) * d, 0.);
        for (double& v : mode.mean)
            if (!(in >> v)) throw std::invalid_argument(where + "bad center of mode " + mode.label);
        for (unsigned i = 0; i < d; ++i)
            for (unsigned l = 0; l <= i; ++l)
                if (!(in >> mode.cholesky[size_t(i) * d + l]))
                    throw std::invalid_argument(where + "bad Cholesky factor of mode " + mode.label);
    }
    expect("END");
    try {
        CheckModeJumpLibrary(names, library, r, gaps);
    } catch (const std::invalid_argument& e) {
        throw std::invalid_argument(where + e.what());
    }
    parameters.swap(names);
    modes.swap(library);
    radius = r;
    if (intervals) intervals->swap(gaps);
}

void BCEngineMCMC::WriteModeJumpLibrary(const std::string& filename, const std::vector<std::string>& parameters,
                                        const std::vector<ModeJump>& modes, double radius,
                                        const std::vector<ModeJumpIntervals>& intervals)
{
    CheckModeJumpLibrary(parameters, modes, radius, intervals);
    bool any = false;
    for (const auto& iv : intervals) any |= !iv.empty();
    std::ofstream out(filename.c_str(), std::ios::trunc);
    if (!out) throw std::runtime_error("Cannot open mode-jump library: " + filename);
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    const size_t d = parameters.size();
    out << "BAT_MODE_JUMPS " << (any ? 2 : 1) << "\nPARAMETERS " << d << '\n';
    for (size_t q = 0; q < d; ++q) {
        out << quote(parameters[q]);
        if (any) {
            out << ' ' << intervals[q].size();
            for (const auto& interval : intervals[q]) out << ' ' << interval.first << ' ' << interval.second;
        }
        out << '\n';
    }
    out << "RADIUS " << radius << "\nMODES " << modes.size() << '\n';
    for (const ModeJump& mode : modes) {
        out << "MODE " << quote(mode.label) << '\n';
        for (size_t i = 0; i < d; ++i) out << (i ? " " : "") << mode.mean[i];
        out << '\n';
        for (size_t i = 0; i < d; ++i) {
            for (size_t l = 0; l <= i; ++l) out << (l ? " " : "") << mode.cholesky[i * d + l];
            out << '\n';
        }
    }
    out << "END\n";
    out.flush();
    if (!out) throw std::runtime_error("Cannot write mode-jump library: " + filename);
}

void BCEngineMCMC::SetModeJumpRegions(ModeJumpRegions regions)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure mode-jump regions before MCMC initialization");
    if (regions != kModeJumpExclusive && regions != kModeJumpNearest)
        throw std::invalid_argument("Unknown mode-jump regions");
    fModeJumps.regions = regions;
}

void BCEngineMCMC::SetModeJumpOutput(const std::string& jumps, const std::string& occupancy)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("Configure mode-jump output before MCMC initialization");
    fModeJumps.output = jumps;
    fModeJumps.occupancy_output = occupancy;
    fModeJumps.output_set = true;
}

unsigned BCEngineMCMC::ClassifyModeJumpPoint(const std::vector<double>& x, std::vector<double>* z) const
{
    const ModeJumping& M = fModeJumps;
    const unsigned K = M.modes.size();
    if (M.parameters.empty() || M.parameters.size() != M.names.size()) return K;
    const double r2 = M.radius * M.radius;
    std::vector<double> y, w;
    if (!ModeJumpCoordinates(x, y)) return K; // inside a gap
    const bool nearest = M.regions == kModeJumpNearest;
    unsigned found = K;
    double best = r2;
    for (unsigned k = 0; k < K; ++k) {
        // Nearest: only a dart closer than the best so far can win (ties keep the lower index).
        const double norm2 = whiten(M.modes[k], y, nearest ? best : r2, w);
        if (!(norm2 < (nearest ? best : r2))) continue;
        if (!nearest && found != K) return K + 1;
        found = k;
        best = norm2;
        if (z) *z = w;
    }
    return found;
}

void BCEngineMCMC::InitializeModeJumps()
{
    ModeJumping& M = fModeJumps;
    M.phases.clear();
    M.active = false;
    M.path.clear();
    M.occupancy_path.clear();
    const std::string prefix = fPTDiagnostics.prefix;
    if (!M.enabled) {
        M.parameters.clear();
        // Do not leave a previous run's statistics next to this run's diagnostics.
        if (!prefix.empty()) {
            std::remove((prefix + "pt_mode_jumps.csv").c_str());
            std::remove((prefix + "pt_mode_occupancy.csv").c_str());
        }
        return;
    }
    M.parameters = FindModeJumpParameters(M.names, M.intervals);
    for (unsigned p : M.parameters)
        if (GetResolvedProposalTransform(p) != kProposalLinear)
            throw std::invalid_argument("Mode jumps: library parameter '" + GetParameter(p).GetName() +
                                        "' has a proposal transform (SetProposalTransform), which mode jumps do not support");
    unsigned gapfree = 0;
    for (const auto& iv : M.intervals) gapfree += !iv.empty();
    if (M.output_set) {
        M.path = M.output;
        M.occupancy_path = M.occupancy_output;
    } else if (!prefix.empty()) {
        M.path = prefix + "pt_mode_jumps.csv";
        M.occupancy_path = prefix + "pt_mode_occupancy.csv";
    }
    BCLog::OutSummary(Form(" --> Mode jumps: probability %g per sweep and replica, %u modes over %u parameters (%u in the gap-free coordinate), dart radius %g, %s regions%s%s%s%s.",
        M.probability, unsigned(M.modes.size()), unsigned(M.parameters.size()), gapfree, M.radius,
        M.regions == kModeJumpNearest ? "nearest" : "exclusive",
        M.path.empty() && M.occupancy_path.empty() ? "" : "; statistics in ", M.path.data(),
        !M.path.empty() && !M.occupancy_path.empty() ? " and " : "", M.occupancy_path.data()));
}

void BCEngineMCMC::BeginModeJumpPhase(const std::string& phase)
{
    ModeJumping& M = fModeJumps;
    if (!M.enabled || M.parameters.empty()) return;
    if (M.active) EndModeJumpPhase();
    const size_t slots = fPT.temperatures.empty() ? 1 : fPT.temperatures.size(), K = M.modes.size();
    for (auto it = M.phases.begin(); it != M.phases.end(); ++it)
        if (it->name == phase) { M.phases.erase(it); break; }
    ModeJumpPhase record;
    record.name = phase;
    record.counts.assign(slots * K * K, ModeJumpCounts());
    record.occupancy.assign(slots * (K + 2), ModeOccupancyCounts());
    M.phases.push_back(record);
    M.active = true;
}

void BCEngineMCMC::EndModeJumpPhase()
{
    ModeJumping& M = fModeJumps;
    if (!M.active) return;
    M.active = false;
    const ModeJumpPhase& phase = M.phases.back();
    const size_t K = M.modes.size();
    unsigned long long attempts = 0, accepted = 0, cold_attempts = 0, cold_accepted = 0;
    for (size_t i = 0; i < phase.counts.size(); ++i) {
        attempts += phase.counts[i].attempts;
        accepted += phase.counts[i].accepted;
        if (i < K * K) {
            cold_attempts += phase.counts[i].attempts;
            cold_accepted += phase.counts[i].accepted;
        }
    }
    unsigned long long cold = 0;
    for (size_t k = 0; k < K + 2; ++k) cold += phase.occupancy[k].replica_sweeps;
    std::string shares;
    for (size_t k = 0; k < K + 2 && cold; ++k) {
        const double f = double(phase.occupancy[k].replica_sweeps) / cold;
        if (f > 0.) shares += Form("%s%s %.3g", shares.empty() ? "" : ", ",
                                   k < K ? M.modes[k].label.data() : (k == K ? "(none)" : "(several)"), f);
    }
    BCLog::OutSummary(Form(" --> Mode jumps (%s): %llu proposals, %llu accepted (%.3g%%); at T=1: %llu, %llu accepted (%.3g%%).",
        phase.name.data(), attempts, accepted, attempts ? 100. * accepted / attempts : 0.,
        cold_attempts, cold_accepted, cold_attempts ? 100. * cold_accepted / cold_attempts : 0.));
    if (!shares.empty())
        BCLog::OutSummary(" --> Mode occupancy at T=1 (" + phase.name + "): " + shares + ".");
    WriteModeJumpStatistics(M.path, M.occupancy_path);
}

std::vector<BCEngineMCMC::ModeJumpCounts> BCEngineMCMC::GetModeJumpStatistics(const std::string& phase) const
{
    for (const auto& record : fModeJumps.phases)
        if (record.name == phase) return record.counts;
    return std::vector<ModeJumpCounts>();
}

std::vector<BCEngineMCMC::ModeOccupancyCounts> BCEngineMCMC::GetModeOccupancy(const std::string& phase) const
{
    for (const auto& record : fModeJumps.phases)
        if (record.name == phase) return record.occupancy;
    return std::vector<ModeOccupancyCounts>();
}

void BCEngineMCMC::WriteModeJumpStatistics(const std::string& jumps, const std::string& occupancy) const
{
    const ModeJumping& M = fModeJumps;
    const size_t K = M.modes.size();
    auto temperature = [&](size_t t) { return t < fPT.temperatures.size() ? fPT.temperatures[t] : 1.; };
    auto label = [&](size_t k) { return k < K ? M.modes[k].label : std::string(k == K ? "none" : "several"); };
    auto write = [&](const std::string& filename, const char* what, const std::function<void(std::ostream&)>& body) {
        if (filename.empty()) return;
        const std::string tmp = filename + ".tmp";
        {
            std::ofstream out(tmp.c_str(), std::ios::trunc);
            if (!out) throw std::runtime_error(std::string("Cannot open mode-jump ") + what + ": " + tmp);
            out.imbue(std::locale::classic());
            out << std::setprecision(17);
            body(out);
            out.flush();
            if (!out) throw std::runtime_error(std::string("Cannot write mode-jump ") + what + ": " + tmp);
        }
        if (std::rename(tmp.c_str(), filename.c_str()) != 0)
            throw std::runtime_error(std::string("Cannot replace mode-jump ") + what + ": " + filename);
    };
    write(jumps, "statistics", [&](std::ostream& out) {
        out << "phase,sweeps,temperature_index,temperature,from_mode,from_label,to_mode,to_label,attempts,accepted,"
               "acceptance_rate,invalid_proposals,nonfinite_evaluations,log_jacobian,mean_log_ratio,max_log_ratio\n";
        for (const auto& phase : M.phases) {
            const size_t slots = K ? phase.counts.size() / (K * K) : 0;
            for (size_t t = 0; t < slots; ++t)
                for (size_t i = 0; i < K; ++i)
                    for (size_t j = 0; j < K; ++j) {
                        if (i == j) continue;
                        const ModeJumpCounts& n = phase.counts[(t * K + i) * K + j];
                        out << phase.name << ',' << phase.sweeps << ',' << t << ',' << temperature(t) << ',' << i << ','
                            << quote(label(i)) << ',' << j << ',' << quote(label(j)) << ',' << n.attempts << ','
                            << n.accepted << ',';
                        if (n.attempts) out << double(n.accepted) / n.attempts;
                        else out << "nan";
                        out << ',' << n.invalid << ',' << n.nonfinite << ',' << M.log_det[j] - M.log_det[i] << ',';
                        const unsigned long long evaluated = n.attempts - n.invalid - n.nonfinite;
                        if (evaluated) out << n.sum_log_ratio / evaluated << ',' << n.max_log_ratio << '\n';
                        else out << "nan,nan\n";
                    }
        }
    });
    write(occupancy, "occupancy", [&](std::ostream& out) {
        out << "phase,sweeps,temperature_index,temperature,mode,label,replica_sweeps,fraction,attempts,accepted\n";
        for (const auto& phase : M.phases) {
            const size_t slots = phase.occupancy.size() / (K + 2);
            for (size_t t = 0; t < slots; ++t) {
                unsigned long long total = 0;
                for (size_t k = 0; k < K + 2; ++k) total += phase.occupancy[t * (K + 2) + k].replica_sweeps;
                for (size_t k = 0; k < K + 2; ++k) {
                    const ModeOccupancyCounts& n = phase.occupancy[t * (K + 2) + k];
                    out << phase.name << ',' << phase.sweeps << ',' << t << ',' << temperature(t) << ','
                        << (k < K ? long(k) : (k == K ? -1L : -2L)) << ',' << quote(label(k)) << ','
                        << n.replica_sweeps << ',';
                    if (total) out << double(n.replica_sweeps) / total;
                    else out << "nan";
                    out << ',' << n.attempts << ',' << n.accepted << '\n';
                }
            }
        }
    });
}

void BCEngineMCMC::ProposeModeJumps()
{
    ModeJumping& M = fModeJumps;
    if (!M.enabled || M.parameters.empty()) return;
    if (!M.active) // a sampling loop outside the named phases
        BeginModeJumpPhase(fMCMCPhase == kMainRun ? "production" : "prerun");
    ModeJumpPhase& phase = M.phases.back();
    ++phase.sweeps;
    ProposeModeJumpsInPhase(phase);
    const unsigned every = fPTDiagnostics.prefix.empty() ? 1000u : fPTDiagnostics.checkpoint_sweeps;
    if (phase.sweeps % every == 0)
        WriteModeJumpStatistics(M.path, M.occupancy_path);
}

void BCEngineMCMC::ProposeModeJumpsInPhase(ModeJumpPhase& phase)
{
    ModeJumping& M = fModeJumps;
    const unsigned K = M.modes.size(), d = M.parameters.size(), group = GetNColdChains();
    std::vector<unsigned> pending;
    std::vector<double> code(fMCMCNChains, 0.), log_jacobian(fMCMCNChains, 0.);
    std::vector<unsigned> from(fMCMCNChains, K), to(fMCMCNChains, K);
    std::vector<double> z;
    for (unsigned c = 0; c < fMCMCNChains; ++c) {
        const size_t slot = c / group;
        // Classify every replica at every sweep, so the occupancy is not tied to attempts.
        const unsigned i = ClassifyModeJumpPoint(fMCMCStates[c].parameters, &z);
        ModeOccupancyCounts& occupancy = phase.occupancy[slot * (K + 2) + i];
        ++occupancy.replica_sweeps;
        ThreadLocalStorage& tls = fMCMCThreadLocalStorage[c];
        if (tls.rng->Rndm() >= M.probability)
            continue;
        // Draw the target even from outside the darts, so random-number use does not depend on the state.
        const unsigned draw = tls.rng->Integer(K - 1);
        ++occupancy.attempts;
        if (i >= K) continue; // in no dart, or in several: no move
        const unsigned j = draw < i ? draw : draw + 1;
        std::vector<double>& x = tls.parameters;
        x = fMCMCStates[c].parameters;
        const ModeJump& target = M.modes[j];
        bool valid = true;
        for (unsigned q = 0; q < d; ++q) {
            double v = target.mean[q];
            const double* row = &target.cholesky[size_t(q) * d];
            for (unsigned l = 0; l <= q; ++l) v += row[l] * z[l];
            const unsigned p = M.parameters[q];
            if (q < M.intervals.size() && !M.intervals[q].empty()) {
                double u = v;
                valid &= fromGapFree(M.intervals[q], u, v); // never inside a gap
            }
            x[p] = v;
            valid &= std::isfinite(v) && GetParameter(p).IsWithinLimits(v);
        }
        // The proposal must lie in the dart of j alone, else the reverse move would not start from it.
        if (valid) valid = ClassifyModeJumpPoint(x) == j;
        // Zero prior, inside a gap at weight 0 included: reject without evaluation. Hot
        // replicas inside a filled gap are evaluated with the likelihood alone.
        if (valid && (code[c] = GapFillEvaluationCode(c, x)) == 0.)
            valid = false;
        if (valid && code[c] == 1.) {
            UpdateChainIndex(c); // the prior may depend on GetCurrentChain()
            valid = std::isfinite(LogAPrioriProbability(x));
        }
        ModeJumpCounts& n = phase.counts[(slot * K + i) * K + j];
        ++n.attempts;
        if (!valid) {
            ++n.invalid;
            // Rejected without evaluation; notify the model as for an invalid local proposal.
            UpdateChainIndex(c);
            MCMCCurrentPointInterface(x, c, false);
            continue;
        }
        from[c] = i;
        to[c] = j;
        log_jacobian[c] = M.log_det[j] - M.log_det[i];
        pending.push_back(c);
    }
    EvaluateJumpProposals(pending, code, log_jacobian, [&](unsigned c, bool finite, bool accept, double log_ratio) {
        const size_t slot = c / group;
        ModeJumpCounts& n = phase.counts[(slot * K + from[c]) * K + to[c]];
        if (!finite) ++n.nonfinite;
        else {
            n.sum_log_ratio += log_ratio;
            n.max_log_ratio = std::max(n.max_log_ratio, log_ratio);
        }
        if (accept) {
            ++n.accepted;
            ++phase.occupancy[slot * (K + 2) + from[c]].accepted;
        }
    });
}
