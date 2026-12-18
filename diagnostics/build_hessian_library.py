#!/usr/bin/env python3
"""Build a mode-jump library (BCEngineMCMC::SetModeJumps) from Hessians at the modes.

Mode covariances estimated from chains need many independent samples per mode, more
than a poorly mixing high-dimensional fit provides (build_mode_library.py). This builds
each mode's shape from the curvature of the log posterior at one point of the mode
instead, in two steps:

  points   group the production samples of a BAT ROOT file into modes by the sign
           pattern of the --sectors parameters, as build_mode_library.py does, and write
           one point per mode, over every free parameter, as a CSV file for HEPfit's
           HessianPoints option (ComputeHessianOnly true): by default the mode's sample
           with the largest log posterior (moved off an end of its interval or range by
           --margin of its width, if it lies on one; HEPfit shrinks the finite-difference
           steps near an end, and a parameter pressing against a limit can make even a
           small move costly); with
           --point mean, the sample mean (within the interval holding most samples for a
           parameter with intervals), which in a curved mode can lie far below the
           samples' log posterior.
  library  read HEPfit's HessianPointsResults file (HEPFIT_HESSIANS 1) and build one
           Gaussian per mode, checked against the samples.

The Gaussian of a mode combines the quadratic expansion of the log posterior at its
point x (gradient g, Hessian -H) with the flat priors, which the Hessian does not see:
a parameter with a flat prior is given a Gaussian with the mean and variance of its
flat support (w^2/12 for a width w). With D the diagonal of those precisions and c the
centers,
    precision  P = H+ + D,     mean  m = P^-1 (H+ x + g+ + D c),
where H+ keeps the positive eigenvalues of H, and g+ the part of g along them (a
Newton step only where the expansion has curvature). A gradient element that HEPfit
could not resolve above the model noise (nan), or of an unusable parameter (status 3,
whose Hessian row and column are zero), counts as zero: no Newton step along it.

A parameter with a disjoint flat prior (flat_intervals) is described in its gap-free
coordinate, the allowed width below it, in which its support is the interval holding
the mode's point or, if the mode's samples spread over several intervals
(--span-fraction), the whole gap-free range. The library then lists the intervals
(version 2), and BAT maps it into that coordinate.

The library covers --parameters (default: every parameter of the Hessians file). For a
subset S, the shape is that of S with the other parameters fixed (the precision block
P_SS) and the center that of the full Gaussian. The dart radius holds the --coverage
quantile of a chi-square with |S| degrees of freedom, unless --radius is given.

The report compares every mode with its own samples (squared whitened norm per
dimension, about 1 for a matching shape, and the share inside its own dart), how the
samples classify (in one dart, none or several), and, for samples mapped to every other
mode, the share inside the support of the priors and alone in the target dart.

Example (HEPfit):
  build_hessian_library.py points MCout.root --sectors cHu,cHq3_u,cuu \\
      --intervals=-1.5,-0.5,0.5,1.5 --output points.csv
  mpiexec -n 12 analysis Model.conf Hessian.conf   # ComputeHessianOnly true, HessianPoints points.csv
  build_hessian_library.py library MCout.root --sectors cHu,cHq3_u,cuu \\
      --hessians HessianPointsResults.txt --output modes.txt
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_mode_library import quote  # noqa: E402


def read_root(path, tree, branches=None):
    """Return the MCMC tree name, {branch: array} (all branches if None) and the
    parameters tree as {name: (lower, upper, fixed)} in parameter order."""
    import uproot
    with uproot.open(path) as f:
        names = [k.split(';')[0] for k in f.keys()]
        if tree is None:
            candidates = [n for n in names if n.endswith('_mcmc')]
            if len(candidates) != 1:
                raise SystemExit(f"{path}: pass --tree, found {candidates}")
            tree = candidates[0]
        ptree = tree[:-len('_mcmc')] + '_parameters'
        if ptree not in names:
            raise SystemExit(f"{path}: no parameters tree {ptree}")
        p = f[ptree].arrays(['name', 'lower_limit', 'upper_limit', 'fixed'], library='np')
        info = {str(n): (float(lo), float(hi), bool(fx))
                for n, lo, hi, fx in zip(p['name'], p['lower_limit'], p['upper_limit'], p['fixed'])}
        data = f[tree].arrays(branches, library='np') if branches is not None else None
    return tree, data, info


def group_modes(data, sectors, chains, min_samples):
    keep = data['Phase'] == 1
    if chains:
        keep &= np.isin(data['Chain'], chains)
    S = np.column_stack([data[p][keep] for p in sectors])
    labels = np.array([''.join('+' if v > 0 else '-' for v in row) for row in S], dtype=object)
    uniq, counts = np.unique(labels, return_counts=True)
    order = np.argsort(-counts)
    modes = [uniq[i] for i in order if counts[i] >= min_samples]
    print(f"{keep.sum()} production samples, {len(uniq)} sign patterns, {len(modes)} with >= {min_samples} samples")
    return keep, labels, modes


class Coordinates:
    """Gap-free coordinate of a parameter with disjoint flat intervals."""

    def __init__(self, intervals):
        self.intervals = sorted(intervals)
        self.widths = np.array([b - a for a, b in self.intervals])
        self.below = np.concatenate([[0.], np.cumsum(self.widths)[:-1]])
        self.total = float(self.widths.sum())

    def index(self, x):
        """Interval of each x, -1 inside a gap or outside."""
        x = np.asarray(x, float)
        out = np.full(x.shape, -1)
        for k, (a, b) in enumerate(self.intervals):
            out[(x >= a) & (x <= b)] = k
        return out

    def to_u(self, x):
        k = self.index(x)
        if np.any(k < 0):
            raise ValueError('value inside a gap')
        a = np.array([iv[0] for iv in self.intervals])
        return self.below[k] + (np.asarray(x, float) - a[k])

    def from_u(self, u):
        """x, and False where u lies outside [0, total]."""
        u = np.asarray(u, float)
        ok = (u >= 0.) & (u <= self.total)
        k = np.clip(np.searchsorted(self.below + self.widths, u, side='left'), 0, len(self.intervals) - 1)
        a = np.array([iv[0] for iv in self.intervals])
        return a[k] + (u - self.below[k]), ok


def parse_intervals(text):
    v = [float(s) for s in text.split(',') if s]
    if len(v) < 4 or len(v) % 2 or any(v[i] >= v[i + 1] for i in range(len(v) - 1)):
        raise SystemExit('--intervals needs LO1,HI1,LO2,HI2,... increasing, with at least two intervals')
    return [(v[i], v[i + 1]) for i in range(0, len(v), 2)]


def cmd_points(a):
    tree, _, info = read_root(a.root, a.tree)
    free = [n for n, (_, _, fixed) in info.items() if not fixed]
    sectors = [s for s in a.sectors.split(',') if s]
    missing = [s for s in sectors if s not in free]
    if missing:
        raise SystemExit('unknown or fixed --sectors: ' + ','.join(missing))
    _, data, _ = read_root(a.root, tree, sorted(set(['Phase', 'Chain', 'LogLikelihood', 'LogPrior'] + free)))
    keep, labels, modes = group_modes(data, sectors, [int(c) for c in a.chains.split(',') if c], a.min_samples)
    if not modes:
        raise SystemExit('no mode has enough samples')
    gapped = {}
    if a.intervals:
        intervals = parse_intervals(a.intervals)
        coord = Coordinates(intervals)
        if a.interval_parameters == 'auto':
            # Limits equal to the envelope of the intervals and no sample in a gap.
            names = [n for n in free if abs(info[n][0] - intervals[0][0]) < 1e-9 * (1 + abs(intervals[0][0]))
                     and abs(info[n][1] - intervals[-1][1]) < 1e-9 * (1 + abs(intervals[-1][1]))
                     and np.all(coord.index(data[n][keep]) >= 0)]
        else:
            names = [s for s in a.interval_parameters.split(',') if s]
            bad = [n for n in names if n not in free]
            if bad:
                raise SystemExit('unknown or fixed --interval-parameters: ' + ','.join(bad))
        gapped = {n: coord for n in names}
        print(f"{len(gapped)} parameters with the intervals {intervals}")
    spanning = []
    rows = []
    logpost = (data['LogLikelihood'] + data['LogPrior'])[keep]
    for m in modes:
        sel = labels == m
        point = []
        nspan = 0
        if a.point == 'best':
            best_sample = np.flatnonzero(sel)[np.argmax(logpost[sel])]
            for n in free:
                v = float(data[n][keep][best_sample])
                if n in gapped:
                    c = gapped[n]
                    k = int(c.index(v))
                    lo, hi = c.intervals[k]
                    x = data[n][keep][sel]
                    kk = c.index(x)
                    nspan += np.mean(kk != k) >= a.span_fraction
                else:
                    lo, hi = info[n][0], info[n][1]
                w = hi - lo
                margin = max(a.margin, 1e-9) * w if a.point == 'best' else a.margin * w
                point.append(float(np.clip(v, lo + margin, hi - margin)))
            print(f"  {m}: best log posterior {logpost[best_sample]:.3f} (median {np.median(logpost[sel]):.3f})")
            spanning.append(nspan)
            rows.append(point)
            continue
        for n in free:
            x = data[n][keep][sel]
            lo, hi = info[n][0], info[n][1]
            if n in gapped:
                c = gapped[n]
                k = c.index(x)
                counts = np.bincount(k[k >= 0], minlength=len(c.intervals))
                best = int(np.argmax(counts))
                a_, b_ = c.intervals[best]
                if counts.sum() - counts[best] >= a.span_fraction * counts.sum():
                    v = 0.5 * (a_ + b_)  # spread over several intervals: the center of the most visited
                    nspan += 1
                else:
                    w = b_ - a_
                    v = float(np.clip(x[k == best].mean(), a_ + a.margin * w, b_ - a.margin * w))
            else:
                w = hi - lo
                v = float(np.clip(x.mean(), lo + a.margin * w, hi - a.margin * w))
            point.append(v)
        spanning.append(nspan)
        rows.append(point)
    with open(a.output, 'w') as out:
        out.write('label,' + ','.join(free) + '\n')
        for m, point in zip(modes, rows):
            out.write(m + ',' + ','.join(repr(float(v)) for v in point) + '\n')
    for m, ns in zip(modes, spanning):
        print(f"  {m}: {(labels == m).sum()} samples, {ns} interval parameters spread over several intervals")
    print(f"wrote {len(modes)} points over {len(free)} parameters to {a.output}")


def read_hessians(path):
    """Parse a HEPFIT_HESSIANS 1 file."""
    with open(path) as f:
        lines = iter(f.read().splitlines())
    if next(lines).split() != ['HEPFIT_HESSIANS', '1']:
        raise SystemExit(f"{path}: not a HEPFIT_HESSIANS 1 file")
    n = int(next(lines).split()[1])
    params = []
    for _ in range(n):
        line = next(lines)
        assert line.startswith('"')
        end = 1
        while True:
            end = line.index('"', end)
            if end + 1 < len(line) and line[end + 1] == '"':
                end += 2
                continue
            break
        name = line[1:end].replace('""', '"')
        f_ = line[end + 1:].split()
        kind = f_[2]
        iv = []
        if kind == 'INTERVALS':
            k = int(f_[3])
            v = [float(s) for s in f_[4:4 + 2 * k]]
            iv = [(v[2 * i], v[2 * i + 1]) for i in range(k)]
        params.append(dict(name=name, lo=float(f_[0]), hi=float(f_[1]), kind=kind, intervals=iv))
    head = next(lines).split()
    points = []
    for _ in range(int(head[1])):
        line = next(lines)
        label, value = line[len('POINT "'):].rsplit('" ', 1)
        vec = [np.array([float(s) for s in next(lines).split()]) for _ in range(3)]
        status = np.array([int(s) for s in next(lines).split()])
        H = np.array([[float(s) for s in next(lines).split()] for _ in range(n)])
        points.append(dict(label=label.replace('""', '"'), logpost=float(value), x=vec[0], gradient=vec[1],
                           step=vec[2], status=status, H=0.5 * (H + H.T)))
    if next(lines) != 'END':
        raise SystemExit(f"{path}: missing END")
    return params, points


def chi2_quantile(p, d):
    """Wilson-Hilferty approximation of the chi-square quantile."""
    from statistics import NormalDist
    z = NormalDist().inv_cdf(p)
    return d * (1. - 2. / (9. * d) + z * np.sqrt(2. / (9. * d))) ** 3


def cmd_library(a):
    params, points = read_hessians(a.hessians)
    names = [p['name'] for p in params]
    n = len(names)
    sel_names = [s for s in a.parameters.split(',') if s] if a.parameters else names
    bad = [s for s in sel_names if s not in names]
    if bad:
        raise SystemExit('--parameters not in the Hessians file: ' + ','.join(bad))
    S = np.array([names.index(s) for s in sel_names])
    d = len(S)
    coords = [Coordinates(p['intervals']) if p['kind'] == 'INTERVALS' else None for p in params]
    sectors = [s for s in a.sectors.split(',') if s]
    tree, _, info = read_root(a.root, a.tree)
    _, data, _ = read_root(a.root, tree, sorted(set(['Phase', 'Chain'] + names + sectors)))
    keep, labels, modes = group_modes(data, sectors, [int(c) for c in a.chains.split(',') if c], a.min_samples)
    by_label = {p['label']: p for p in points}
    use = [m for m in modes if m in by_label] + [p['label'] for p in points if p['label'] not in modes]
    if len(use) < 2:
        raise SystemExit('need Hessians at two modes at least')
    print(f"{len(use)} modes with Hessians ({sum(m in modes for m in use)} with samples)")

    X = np.column_stack([data[nm][keep] for nm in names]).astype(float)

    def to_u(Xs):
        U = np.array(Xs, float, copy=True)
        for i, c in enumerate(coords):
            if c is not None:
                U[..., i] = c.to_u(U[..., i])
        return U

    U = to_u(X)
    means, chols, precs, info_rows = [], [], [], []
    for m in use:
        pt = by_label[m]
        u0 = to_u(pt['x'][None, :])[0]
        own = labels == m
        Dd = np.zeros(n)
        c = np.zeros(n)
        nspan = 0
        for i, p in enumerate(params):
            if p['kind'] == 'FLAT':
                lo, hi = p['lo'], p['hi']
            elif p['kind'] == 'INTERVALS':
                co = coords[i]
                k0 = int(co.index(pt['x'][i]))
                spread = False
                if own.any():
                    k = co.index(X[own, i])
                    spread = np.mean(k != k0) >= a.span_fraction
                if spread:
                    lo, hi = 0., co.total
                    nspan += 1
                else:
                    lo = co.below[k0]
                    hi = lo + co.widths[k0]
            else:
                continue
            Dd[i] = 12. / (hi - lo) ** 2
            c[i] = 0.5 * (lo + hi)
        lam, V = np.linalg.eigh(pt['H'])
        top = max(lam.max(), 0.)
        pos = lam > a.eigen_floor * top
        Hp = (V[:, pos] * lam[pos]) @ V[:, pos].T
        unresolved = ~np.isfinite(pt['gradient'])
        unusable = pt['status'] == 3
        if unresolved.any() or unusable.any():
            print(f"  {m}: no Newton step along {int(unusable.sum())} unusable parameters (status 3) and "
                  f"{int((unresolved & ~unusable).sum())} unresolved gradient elements")
        grad = np.where(unresolved | unusable, 0., pt['gradient'])
        g = V[:, pos] @ (V[:, pos].T @ grad) if not a.no_gradient else np.zeros(n)
        P = Hp + np.diag(Dd)
        w = np.linalg.eigvalsh(P)
        if w.min() <= 1e-12 * w.max():
            # Directions with neither curvature nor a flat prior: the range of the parameter.
            floor = np.array([12. / (p['hi'] - p['lo']) ** 2 if Dd[i] == 0. else 0. for i, p in enumerate(params)])
            P = P + np.diag(floor)
            print(f"  {m}: {int((w <= 1e-12 * w.max()).sum())} directions without curvature: range of the parameters added")
        Sigma = np.linalg.inv(P)
        mu = Sigma @ (Hp @ u0 + g + Dd * c)
        Lfull = np.linalg.cholesky(Sigma)
        step = np.linalg.norm(np.linalg.solve(Lfull, mu - u0))
        # The library: shape of S with the rest fixed, center of the full Gaussian.
        PSS = P[np.ix_(S, S)]
        L = np.linalg.cholesky(np.linalg.inv(PSS)) * a.inflate
        means.append(mu[S])
        chols.append(L)
        precs.append(P)
        info_rows.append((m, own.sum(), nspan, int((~pos).sum()), step, np.log(np.diag(L)).sum()))

    K = len(use)
    r = a.radius if a.radius else float(np.sqrt(chi2_quantile(a.coverage, d)))
    print(f"library: {d} parameters, {K} modes, dart radius {r:.4g} (chi-square quantile {a.coverage} with {d} d.o.f.)"
          if not a.radius else f"library: {d} parameters, {K} modes, dart radius {r:.4g}")
    inv = [np.linalg.inv(L) for L in chols]

    def norms(Us, k):
        return np.linalg.norm((Us - means[k]) @ inv[k].T, axis=-1)

    US = U[:, S]
    Z = np.column_stack([norms(US, k) for k in range(K)])
    inside = Z < r
    nin = inside.sum(1)
    nearest = np.argmin(Z, axis=1)
    print(f"{'mode':<16} {'samples':>7} {'spread':>6} {'flat dirs':>9} {'Newton |z|':>10} {'log|det L|':>10} "
          f"{'|z|^2/d':>8} {'own dart':>8} {'alone':>6} {'nearest':>7}")
    for k, (m, ns, nspan, nneg, step, ld) in enumerate(info_rows):
        own = labels == m
        if own.any():
            z2 = np.mean(Z[own, k] ** 2) / d
            od = np.mean(inside[own, k])
            al = np.mean(inside[own, k] & (nin[own] == 1))
            ne = np.mean(nearest[own] == k)
            print(f"{m:<16} {ns:7d} {nspan:6d} {nneg:9d} {step:10.3g} {ld:10.2f} {z2:8.3g} {od:8.3f} {al:6.3f} {ne:7.3f}")
        else:
            print(f"{m:<16} {0:7d} {nspan:6d} {nneg:9d} {step:10.3g} {ld:10.2f}")
    print(f"samples of the library modes: in one dart {np.mean(nin == 1):.3f}, in none {np.mean(nin == 0):.3f}, "
          f"in several {np.mean(nin > 1):.3f}")

    # Mapped points: inside the prior supports (gap-free range, limits) and alone in, or
    # nearest to, the target dart.
    rng = np.random.default_rng(a.seed)
    lo_u = np.array([0. if c is not None else p['lo'] for c, p in zip(coords, params)])[S]
    hi_u = np.array([c.total if c is not None else p['hi'] for c, p in zip(coords, params)])[S]
    print("mapped samples, from each mode to every other: inside the supports / alone in the target dart / nearest to it")
    for i, m in enumerate(use):
        own = np.flatnonzero((labels == m) & (nin == 1) & inside[:, i])
        if not len(own):
            continue
        pick = rng.choice(own, min(a.samples, len(own)), replace=False)
        zi = (US[pick] - means[i]) @ inv[i].T
        ok = al = ne = 0
        tot = 0
        for j in range(K):
            if j == i:
                continue
            Y = means[j] + zi @ chols[j].T
            sup = np.all((Y >= lo_u) & (Y <= hi_u), axis=1)
            Zy = np.column_stack([norms(Y, q) for q in range(K)])
            alone = (Zy < r).sum(1) == 1
            ok += sup.sum()
            al += (sup & alone).sum()
            ne += (sup & (np.argmin(Zy, axis=1) == j)).sum()
            tot += len(Y)
        print(f"  {m:<16} {ok / tot:.3f} / {al / tot:.3f} / {ne / tot:.3f}")

    intervals = [params[s]['intervals'] if coords[s] is not None else [] for s in S]
    gap = any(intervals)
    with open(a.output, 'w') as out:
        out.write(f"BAT_MODE_JUMPS {2 if gap else 1}\nPARAMETERS {d}\n")
        for s, iv in zip(S, intervals):
            out.write(quote(names[s]))
            if gap:
                out.write(f" {len(iv)}" + ''.join(f" {lo!r} {hi!r}" for lo, hi in iv))
            out.write('\n')
        out.write(f"RADIUS {r!r}\nMODES {K}\n")
        for m, mu, L in zip(use, means, chols):
            out.write(f"MODE {quote(m)}\n")
            out.write(' '.join(repr(float(v)) for v in mu) + '\n')
            for i in range(d):
                out.write(' '.join(repr(float(L[i, l])) for l in range(i + 1)) + '\n')
        out.write("END\n")
    print(f"wrote {a.output}")
    if a.covariances:
        np.savez(a.covariances, labels=np.array(use, dtype=object), names=np.array(names, dtype=object),
                 means=np.array([to_u(by_label[m]['x'][None, :])[0] for m in use]),
                 precisions=np.array(precs), coordinates=np.array([c is not None for c in coords]))
        print(f"wrote the full precisions to {a.covariances}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='command', required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument('root', help='BAT ROOT file with the MCMC and parameters trees')
    common.add_argument('--tree', help='MCMC tree (default: the only one named *_mcmc)')
    common.add_argument('--sectors', required=True, help='comma-separated parameters whose sign pattern labels a mode')
    common.add_argument('--chains', default='', help='comma-separated chains to use (default: all)')
    common.add_argument('--min-samples', type=int, default=1000, help='smallest mode kept (default 1000)')
    common.add_argument('--span-fraction', type=float, default=0.05,
                        help='a parameter with intervals whose samples in a mode lie outside the main interval at '
                        'least this often spans the whole gap-free range in that mode (default 0.05)')
    p = sub.add_parser('points', parents=[common], help='write the HessianPoints CSV')
    p.add_argument('--intervals', default='', help='LO1,HI1,LO2,HI2,...: the disjoint flat intervals')
    p.add_argument('--interval-parameters', default='auto',
                   help="comma-separated parameters with --intervals, or 'auto': those whose limits are the "
                   "envelope of the intervals and whose samples never lie in a gap (default)")
    p.add_argument('--point', choices=['best', 'mean'], default='best',
                   help='the sample with the largest log posterior (default), or the sample mean')
    p.add_argument('--margin', type=float, default=None,
                   help='keep points this fraction of the interval (or range) away from its ends (default 0 '
                   'with --point best, 0.1 with --point mean)')
    p.add_argument('--output', default='points.csv')
    p.set_defaults(func=cmd_points)
    q = sub.add_parser('library', parents=[common], help='build the library from HEPfit Hessians')
    q.add_argument('--hessians', required=True, help='HessianPointsResults file of HEPfit')
    q.add_argument('--parameters', default='', help='comma-separated library parameters (default: all)')
    q.add_argument('--coverage', type=float, default=0.95, help='chi-square quantile of the dart radius (default 0.95)')
    q.add_argument('--radius', type=float, help='dart radius (overrides --coverage)')
    q.add_argument('--inflate', type=float, default=1., help='scale every Cholesky factor by this factor (default 1)')
    q.add_argument('--eigen-floor', type=float, default=1e-10,
                   help='eigenvalues of the Hessian below this fraction of the largest count as flat (default 1e-10)')
    q.add_argument('--no-gradient', action='store_true', help='center the Gaussians without the Newton step')
    q.add_argument('--samples', type=int, default=2000, help='samples per mode mapped in the report (default 2000)')
    q.add_argument('--covariances', default='', help='also save the full precisions (numpy .npz)')
    q.add_argument('--output', default='modes.txt')
    q.add_argument('--seed', type=int, default=1)
    q.set_defaults(func=cmd_library)
    a = ap.parse_args()
    if a.command == 'points' and a.margin is None:
        a.margin = 0. if a.point == 'best' else 0.1
    if not (0. < a.span_fraction < 1.):
        raise SystemExit('--span-fraction must lie in (0, 1)')
    a.func(a)


if __name__ == '__main__':
    sys.exit(main())
