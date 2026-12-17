// Proposal transforms: local Metropolis moves that step in t(x) (log or logit) rather
// than in x, with the Jacobian dx/dt in the acceptance (see SetProposalTransform).
#include "BCEngineMCMC.h"
#include "BCDisjointFlatPrior.h"

#include <cmath>
#include <stdexcept>

void BCEngineMCMC::SetProposalTransform(const std::string& parameter, ProposalTransform transform)
{
    if (fMCMCPhase != kUnsetPhase || !fMCMCStates.empty())
        throw std::logic_error("SetProposalTransform: configure the proposal transforms before MCMC initialization");
    if (parameter.empty())
        throw std::invalid_argument("SetProposalTransform: empty parameter name");
    if (transform != kProposalLinear && transform != kProposalLog && transform != kProposalLogit)
        throw std::invalid_argument("SetProposalTransform: unknown transform for parameter '" + parameter + "'");
    if (transform == kProposalLinear)
        fProposalTransformNames.erase(parameter);
    else
        fProposalTransformNames[parameter] = transform;
}

BCEngineMCMC::ProposalTransform BCEngineMCMC::GetProposalTransform(const std::string& parameter) const
{
    const auto it = fProposalTransformNames.find(parameter);
    return it == fProposalTransformNames.end() ? kProposalLinear : it->second;
}

BCEngineMCMC::ProposalTransform BCEngineMCMC::GetResolvedProposalTransform(unsigned parameter) const
{
    return parameter < fProposalTransforms.size() ? fProposalTransforms[parameter] : kProposalLinear;
}

void BCEngineMCMC::InitializeProposalTransforms()
{
    std::vector<ProposalTransform> resolved;
    for (const auto& entry : fProposalTransformNames) {
        const std::string& name = entry.first;
        unsigned p = GetNParameters();
        for (unsigned i = 0; i < GetNParameters(); ++i)
            if (GetParameter(i).GetName() == name) {
                p = i;
                break;
            }
        if (p == GetNParameters())
            throw std::invalid_argument("SetProposalTransform: no parameter named '" + name + "'");
        const BCParameter& par = GetParameter(p);
        if (par.Fixed())
            continue;
        if (dynamic_cast<const BCDisjointFlatPrior*>(par.GetPrior().get()))
            throw std::invalid_argument("SetProposalTransform: parameter '" + name + "' has a disjoint flat prior, "
                                        "whose proposals step in its gap-free coordinate");
        const double lo = par.GetLowerLimit(), hi = par.GetUpperLimit();
        if (!std::isfinite(lo) || !std::isfinite(hi) || !(lo < hi))
            throw std::invalid_argument("SetProposalTransform: parameter '" + name + "' needs finite limits, the lower below the upper");
        if (entry.second == kProposalLog && lo < 0.)
            throw std::invalid_argument("SetProposalTransform: the log coordinate of parameter '" + name +
                                        "' needs a lower limit >= 0");
        if (resolved.empty())
            resolved.assign(GetNParameters(), kProposalLinear);
        resolved[p] = entry.second;
    }
    fProposalTransforms.swap(resolved);
}

bool BCEngineMCMC::HasProposalCoordinates() const
{
    for (ProposalTransform transform : fProposalTransforms)
        if (transform != kProposalLinear)
            return true;
    return HasContiguousProposals();
}

double BCEngineMCMC::ToProposalTransform(unsigned parameter, double x) const
{
    const BCParameter& par = GetParameter(parameter);
    switch (GetResolvedProposalTransform(parameter)) {
        case kProposalLog:
            return std::log(x);
        case kProposalLogit: {
            const double lo = par.GetLowerLimit(), hi = par.GetUpperLimit();
            // Distances to each bound, rather than s and 1 - s, keep precision at both ends.
            return std::log(x - lo) - std::log(hi - x);
        }
        default:
            return x;
    }
}

bool BCEngineMCMC::FromProposalTransform(unsigned parameter, double t, double& x) const
{
    const BCParameter& par = GetParameter(parameter);
    const double lo = par.GetLowerLimit(), hi = par.GetUpperLimit();
    switch (GetResolvedProposalTransform(parameter)) {
        case kProposalLog:
            x = std::exp(t);
            return std::isfinite(t) && x > 0. && x >= lo && x <= hi;
        case kProposalLogit:
            // Measure from the nearer bound, where the logistic function is accurate.
            x = t > 0. ? hi - (hi - lo) / (1. + std::exp(t)) : lo + (hi - lo) / (1. + std::exp(-t));
            return std::isfinite(t) && x > lo && x < hi;
        default:
            x = t;
            return std::isfinite(x) && x >= lo && x <= hi;
    }
}

double BCEngineMCMC::ProposalLogJacobian(const std::vector<double>& x) const
{
    double sum = 0.;
    for (unsigned p = 0; p < fProposalTransforms.size(); ++p)
        switch (fProposalTransforms[p]) {
            case kProposalLog:
                sum += std::log(x[p]);
                break;
            case kProposalLogit: {
                const double lo = GetParameter(p).GetLowerLimit(), hi = GetParameter(p).GetUpperLimit();
                sum += std::log(x[p] - lo) + std::log(hi - x[p]) - std::log(hi - lo);
                break;
            }
            default:
                break;
        }
    return sum;
}

unsigned BCEngineMCMC::FindProposalTransformBound(const std::vector<double>& x) const
{
    for (unsigned p = 0; p < fProposalTransforms.size() && p < x.size(); ++p)
        if (fProposalTransforms[p] != kProposalLinear && !std::isfinite(ToProposalTransform(p, x[p])))
            return p;
    return GetNParameters();
}

double BCEngineMCMC::ProposalTransformWidth(unsigned parameter) const
{
    const BCParameter& par = GetParameter(parameter);
    // Work with fractions of the range: rounding the quantiles to x can put them on a bound.
    switch (GetResolvedProposalTransform(parameter)) {
        case kProposalLog: {
            const double hi = par.GetUpperLimit(), span = par.GetRangeWidth() / hi;
            return std::log1p(0.98 * span / (par.GetLowerLimit() / hi + 0.01 * span));
        }
        case kProposalLogit:
            return 2. * std::log(99.);
        default:
            return 0.98 * par.GetRangeWidth();
    }
}

double BCEngineMCMC::ProposalTransformVariance(unsigned parameter) const
{
    const BCParameter& par = GetParameter(parameter);
    const double a = par.GetLowerLimit(), b = par.GetUpperLimit();
    switch (GetResolvedProposalTransform(parameter)) {
        case kProposalLog: {
            // For x uniform on [a, b], Var(log x) = 1 - r * (log(r) / (1 - r))^2.
            const double r = a / b;
            if (r == 0.)
                return 1.; // includes a / b underflow
            if (r > 0.9) {
                // Near r = 1 the subtraction loses precision. Expand in log(b/a) through order 8.
                const double t = std::log1p((b - a) / a), z = t * t;
                return z * (1. / 12. - z * (1. / 240. - z * (1. / 6048. - z / 172800.)));
            }
            const double s = std::log(r) / (1. - r);
            return 1. - r * s * s;
        }
        case kProposalLogit:
            return M_PI * M_PI / 3.; // the standard logistic distribution
        default:
            return par.GetRangeWidth() * par.GetRangeWidth() / 12.;
    }
}
