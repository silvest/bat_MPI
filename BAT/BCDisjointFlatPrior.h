#ifndef BCDISJOINTFLATPRIOR_H
#define BCDISJOINTFLATPRIOR_H

#include "BCPrior.h"

#include <utility>
#include <vector>

/** Defined when the MCMC proposes moves of disjoint-flat-prior parameters in the
 * gap-free (contiguous) coordinate, so that chains can cross the gaps. */
#define BAT_HAS_CONTIGUOUS_DISJOINT_PROPOSALS 1

/** \ingroup Priors
 * Uniform probability density on a union of disjoint, closed intervals.
 * Each interval's probability is its width divided by the total allowed width.
 *
 * The contiguous coordinate u removes the gaps: u is the allowed width below
 * x, so it runs over [0, total width] and each interval is a translation of a
 * piece of that range. Starting at 0 keeps its resolution set by the widths,
 * however far from the origin the intervals lie. The map has unit Jacobian, so a flat
 * density in u is this prior, and a symmetric random walk in u is a symmetric
 * proposal on the union. The MCMC uses it to step across the gaps.
 */
class BCDisjointFlatPrior : public BCPrior
{
public:
    using Interval = std::pair<double, double>;

    /** Accept intervals in any order. Throws std::invalid_argument for an empty
     * union, nonfinite bounds, nonpositive widths, touching or overlapping intervals. */
    explicit BCDisjointFlatPrior(std::vector<Interval> intervals);
    BCDisjointFlatPrior(const BCDisjointFlatPrior& other);
    BCDisjointFlatPrior& operator=(const BCDisjointFlatPrior&) = delete;

    BCDisjointFlatPrior* Clone() const { return new BCDisjointFlatPrior(*this); }
    const std::vector<Interval>& GetIntervals() const { return fIntervals; }
    bool IsValid() const override { return true; }
    double GetLogPrior(double x) override;

    double GetIntegral(double xmin = -INFINITY, double xmax = INFINITY) override;
    double GetMode(double xmin = -INFINITY, double xmax = INFINITY) override;
    double GetRawMoment(unsigned n, double xmin = -INFINITY, double xmax = INFINITY) override;
    double GetCentralMoment(unsigned n, double xmin = -INFINITY, double xmax = INFINITY) override;
    double GetRandomValue(double xmin, double xmax, TRandom* const random = nullptr) override;
    BCH1D GetBCH1D(TH1* bins, const std::string& name = "prior") override;

    /** Contiguous coordinate of x. A point in a gap or outside the union is
     * first moved to the nearest endpoint below it (the lowest endpoint if none). */
    double ToContiguous(double x) const;
    /** Inverse of ToContiguous, clamped to the union. A u exactly at the joint of
     * two intervals maps to the upper end of the lower one. */
    double FromContiguous(double u) const;
    /** Range of the contiguous coordinate: [0, total width]. */
    double GetContiguousLower() const { return 0.; }
    double GetContiguousUpper() const { return static_cast<double>(fTotalWidth); }
    /** Total allowed width (the length of the contiguous range). */
    double GetSupportWidth() const { return static_cast<double>(fTotalWidth); }

private:
    long double Width(double xmin, double xmax) const;
    long double Moment(unsigned n, double xmin, double xmax, long double center) const;

    std::vector<Interval> fIntervals;
    long double fTotalWidth;
    double fLogDensity;
};

#endif
