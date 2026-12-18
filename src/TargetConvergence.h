// Private helpers for checks on selected one-dimensional marginals.
#ifndef BAT_TARGET_CONVERGENCE_H
#define BAT_TARGET_CONVERGENCE_H
#include <BAT/BCEngineMCMC.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <limits>
#include <stdexcept>

namespace BATTarget {
using Counts = std::vector<std::size_t>;
using Values = std::vector<double>;
using Policy = BCEngineMCMC::ProductionPolicy;
using Target = BCEngineMCMC::ConvergenceTarget;
using Partition = std::vector<unsigned>;
using Partitions = std::map<Partition, std::string>;

// Each key holds two sorted halves with the smaller first ID on the left.
// Thus reversed rankings give the same comparison, including for odd
// chain counts where the two groups also identify the omitted chain.
inline Partitions nuisancePartitions(const std::map<std::string, Values>& slow)
{
    Partitions groups;
    for (const auto& pair : slow) {
        const auto& means = pair.second;
        Partition ids(means.size());
        std::iota(ids.begin(), ids.end(), 0);
        std::stable_sort(ids.begin(), ids.end(), [&](unsigned i, unsigned j) {
            return means[i] < means[j];
        });
        if (ids.size() % 2) ids.erase(ids.begin() + ids.size()/2);
        if (ids.empty()) throw std::invalid_argument("Need at least two cold chains");
        const auto middle = ids.begin() + ids.size()/2;
        std::sort(ids.begin(), middle);
        std::sort(middle, ids.end());
        if (ids.front() > *middle) std::rotate(ids.begin(), middle, ids.end());
        groups.emplace(std::move(ids), pair.first);
    }
    return groups;
}

inline void add(Counts& dest, const Counts& source)
{
    for (std::size_t i = 0; i < dest.size(); ++i) dest[i] += source[i];
}

// Equal-width bins. Keep all ties at the density cutoff and every connected
// component, as in BCH1D::GetSmallestIntervals with overcoverage.
inline Values endpoints(const Counts& counts, double lower, double width, double mass)
{
    Counts sorted(counts);
    std::sort(sorted.rbegin(), sorted.rend());
    const double need = mass * std::accumulate(sorted.begin(), sorted.end(), std::size_t(0));
    if (!(need > 0.)) return {};
    std::size_t cutoff = 0, sum = 0;
    for (auto v : sorted) {
        sum += v;
        if (sum >= need) { cutoff = v; break; }
    }
    Values out;
    bool inside = false;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        if ((counts[i] >= cutoff) != inside) {
            out.push_back(lower + i * width);
            inside = !inside;
        }
    }
    if (inside) out.push_back(lower + counts.size() * width);
    return out;
}

struct Regions {
    Values one, two;
    double width;
    Regions(const Counts& h, double lo, double step) :
        one(endpoints(h, lo, step, 0.682689492137)),
        two(endpoints(h, lo, step, 0.954499736104)), width(step) {}
    // Common Lambda cancels in the relative difference between scale bounds.
    double scale() const {
        return two.empty() ? 0. : 1. / std::sqrt(std::max(std::abs(two.front()), std::abs(two.back())));
    }
    bool includesZero() const {
        for (std::size_t i = 0; i < two.size(); i += 2)
            if (two[i] <= 0. && two[i+1] >= 0.) return true;
        return false;
    }
    bool zeroNearBoundary() const {
        return std::any_of(two.begin(), two.end(), [&](double edge) {
            return std::abs(edge) <= width * (1. + 1.e-10);
        });
    }
};

struct Stability {
    double gap68 = 0., gap95 = 0., scale_gap = 0.;
    std::size_t outside = 0;
    bool topology = false, incompatible = false, zero_changed = false, clipped = false, invalid = false;
    std::string worst, zero_split;
    std::size_t partitions = 0, failed_partitions = 0;
    Partition isolated;
    std::string confirmation = "none";
    double largest = -1.;
    void note(const std::string& split, double ratio) {
        if (ratio > largest) { largest = ratio; worst = split; }
    }
    void compare(const Regions& pooled, const Regions& a, const Regions& b,
                 const Policy& policy, const std::string& split)
    {
        auto compareBounds = [&](const Values& ref, const Values& x, const Values& y, double& gap) {
            if (ref.empty() || x.empty() || y.empty() || !(ref.back() > ref.front())) {
                invalid = true;
                note(split, std::numeric_limits<double>::infinity());
                return;
            }
            std::size_t count = ref.size();
            if (count != x.size() || count != y.size()) {
                topology = true;
                // A bin just below the density cutoff can fragment one half of
                // a connected HPD. Only tolerate a single one-bin hole within
                // the endpoint tolerance. Never join a published component or
                // change the raw zero-inclusion test.
                const double limit = policy.interval_tolerance * (ref.back() - ref.front());
                const auto compatible = [&](const Values& v) {
                    if (v.size() == 2) return true;
                    return v.size() == 4 && v[2]-v[1] <= std::min(pooled.width, limit) * (1. + 1.e-10);
                };
                if (count != 2 || !compatible(x) || !compatible(y)) {
                    incompatible = true;
                    note(split, std::numeric_limits<double>::infinity());
                }
                count = 2;
            }
            double distance = 0.;
            for (std::size_t i = 0; i < count; ++i) {
                const auto edge = [&](const Values& v) { return i+1 == count ? v.back() : v[i]; };
                distance = std::max(distance, std::max(std::abs(edge(x)-edge(y)),
                    std::max(std::abs(edge(x)-edge(ref)), std::abs(edge(y)-edge(ref)))));
            }
            distance /= ref.back()-ref.front();
            gap = std::max(gap, distance);
            note(split, distance / policy.interval_tolerance);
        };
        compareBounds(pooled.one, a.one, b.one, gap68);
        compareBounds(pooled.two, a.two, b.two, gap95);
        if (pooled.includesZero() != a.includesZero() || pooled.includesZero() != b.includesZero()) {
            zero_changed = true;
            if (zero_split.empty()) zero_split = split;
            // A change at histogram resolution leaves the exclusion of zero
            // unresolved. Keep every other endpoint, region and scale test.
            if (!pooled.zeroNearBoundary()) note(split, std::numeric_limits<double>::infinity());
        }
        if (!policy.scale_tolerance || invalid) return;
        const double ref = pooled.scale(), x = a.scale(), y = b.scale();
        const double gap = std::max(std::abs(x-y), std::max(std::abs(ref-x),std::abs(ref-y)))/ref;
        if (!std::isfinite(gap)) invalid = true;
        scale_gap = std::max(scale_gap, gap);
        note(split, gap / policy.scale_tolerance);
    }
    bool passed() const { return !invalid && !clipped && !incompatible && largest <= 1. + 1.e-10; }
    bool zeroWarning() const { return zero_changed && passed(); }
    void include(const Stability& s) {
        gap68 = std::max(gap68, s.gap68);
        gap95 = std::max(gap95, s.gap95);
        scale_gap = std::max(scale_gap, s.scale_gap);
        invalid |= s.invalid;
        topology |= s.topology;
        incompatible |= s.incompatible;
        zero_changed |= s.zero_changed;
        if (zero_split.empty()) zero_split = s.zero_split;
        note(s.worst, s.largest);
    }
};

// One column at a time. Only small per-chain histograms survive the read.
// Every split uses the same edges, including when a histogram has no preset range.
struct Histograms {
    double lower, width;
    Counts pooled, first, last;
    std::vector<Counts> chain;
    std::size_t outside = 0;
    std::map<double,std::size_t> flow;
    Histograms(const Values& draws, unsigned chains, const Target& target) :
        pooled(target.bins), first(target.bins), last(target.bins), chain(chains, pooled)
    {
        const auto bounds = std::minmax_element(draws.begin(), draws.end());
        const bool fixed = target.upper > target.lower;
        lower = fixed ? target.lower : *bounds.first;
        const double upper = fixed ? target.upper : *bounds.second;
        width = (upper-lower)/target.bins;
        if (!(width > 0.) || !std::isfinite(width)) throw std::runtime_error("Invalid marginal histogram width");
        const std::size_t n = draws.size()/chains;
        for (unsigned c = 0; c < chains; ++c) {
            for (std::size_t j = 0; j < n; ++j) {
                const double x = draws[n*c+j];
                if (x < lower || (fixed && x >= upper)) {
                    ++outside;
                    ++flow[std::floor((x-lower)/width)];
                    continue;
                }
                const auto k = std::min<std::size_t>(target.bins-1, std::size_t((x-lower)/width));
                ++pooled[k];
                ++chain[c][k];
                if (j < n/2) ++first[k];
                if (j >= n-n/2) ++last[k];
            }
        }
    }
    Regions regions(const Counts& h) const { return Regions(h,lower,width); }

    Stability assess(const Policy& policy, const Partitions& groups, const Partition& previous = {}) const
    {
        Stability result;
        result.outside = outside;
        const auto ref = regions(pooled);
        if (outside) {
            // Include the omitted mass in the cutoffs. The order of these
            // extra counts is immaterial: if *any* reaches the 95% set the
            // reporting axis clips that set and must be reviewed.
            Counts complete = pooled;
            for (const auto& bin : flow) complete.push_back(bin.second);
            const auto full = regions(complete);
            if (full.two.empty() || full.two.back() > lower + pooled.size()*width) {
                result.clipped = true;
                result.note("histogram_range",std::numeric_limits<double>::infinity());
            } else result.compare(ref,ref,full,policy,"histogram_range");
        }
        result.compare(ref, regions(first), regions(last), policy, "time");
        const bool timeAndRangePassed = result.passed();
        auto check = [&](const Partition& ids, const std::string& name) {
            Counts low(pooled.size()), high(pooled.size());
            const auto half = ids.size()/2;
            for (std::size_t i = 0; i < half; ++i) {
                add(low, chain.at(ids[i]));
                add(high, chain.at(ids[i+half]));
            }
            Stability split;
            split.compare(ref, regions(low), regions(high), policy, name);
            result.include(split);
            ++result.partitions;
            if (ids == previous) result.confirmation = split.passed() ? "cleared" : "confirmed";
            if (!split.passed()) {
                ++result.failed_partitions;
                if (timeAndRangePassed && result.failed_partitions == 1) result.isolated = ids;
                else result.isolated.clear();
            }
        };
        for (const auto& group : groups) check(group.first, group.second);
        // Re-evaluate the exact split even if the nuisance has recovered or
        // its chain ordering changed since the preceding checkpoint.
        if (!previous.empty() && !groups.count(previous)) check(previous, "previous_partition");
        if (!result.isolated.empty() && result.isolated != previous) {
            result.confirmation = "pending";
        }
        return result;
    }
};
}
#endif
