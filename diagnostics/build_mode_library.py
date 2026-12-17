#!/usr/bin/env python3
"""Build a mode-jump library (BCEngineMCMC::SetModeJumps) from earlier MCMC output.

Modes are groups of production samples of a BAT ROOT file: by the sign pattern of
the --sectors parameters, by chain (--by-chain), or both. Every group with at least
--min-samples samples becomes a mode with the sample mean and the Cholesky factor of
the sample covariance of the --parameters (the parameters the jump moves). The dart
radius is the smallest one that holds the --coverage fraction of every mode's own
samples, unless --radius is given.

Any library keeps the sampler exact; a good one only makes jumps succeed. Chains that
mixed poorly within a mode underestimate its widths; --shrink (blend with the pooled
within-mode covariance) and --inflate widen them. The report lists, per mode, its
samples, chains and log |det L|, how many samples lie in no dart or in several, and
how many mapped points stay within the parameter limits (from the parameters tree).

Example:
  build_mode_library.py MCout.root --parameters cHu,cHq3_u,mstar,gstar \
      --sectors cHu,cHq3_u --min-samples 1000 --coverage 0.97 --output modes.txt
"""
import argparse
import sys

import numpy as np


def read_tree(path, tree, branches):
    """Return {branch: numpy array} for the requested branches, and the parameter limits."""
    try:
        import uproot
        with uproot.open(path) as f:
            names = [k.split(';')[0] for k in f.keys()]
            if tree is None:
                candidates = [n for n in names if n.endswith('_mcmc')]
                if len(candidates) != 1:
                    raise SystemExit(f"{path}: pass --tree, found {candidates}")
                tree = candidates[0]
            data = f[tree].arrays(branches, library='np')
            limits = {}
            ptree = tree[:-len('_mcmc')] + '_parameters'
            if ptree in names:
                p = f[ptree].arrays(['name', 'lower_limit', 'upper_limit'], library='np')
                limits = {str(n): (lo, hi) for n, lo, hi in zip(p['name'], p['lower_limit'], p['upper_limit'])}
            return data, limits
    except ImportError:
        pass
    import ROOT
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie():
        raise SystemExit(f"cannot open {path}")
    names = [k.GetName() for k in f.GetListOfKeys()]
    if tree is None:
        candidates = [n for n in names if n.endswith('_mcmc')]
        if len(candidates) != 1:
            raise SystemExit(f"{path}: pass --tree, found {candidates}")
        tree = candidates[0]
    data = {k: np.asarray(v, float) for k, v in ROOT.RDataFrame(tree, path).AsNumpy(branches).items()}
    limits = {}
    ptree = tree[:-len('_mcmc')] + '_parameters'
    if ptree in names:
        for e in f.Get(ptree):
            limits[str(e.name)] = (float(e.lower_limit), float(e.upper_limit))
    return data, limits


def quote(s):
    return '"' + s.replace('"', '""') + '"'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('root', help='BAT ROOT file with the MCMC tree')
    ap.add_argument('--tree', help='MCMC tree (default: the only one named *_mcmc)')
    ap.add_argument('--parameters', required=True, help='comma-separated parameters the jump moves')
    ap.add_argument('--sectors', default='', help='comma-separated parameters whose sign pattern labels a mode')
    ap.add_argument('--by-chain', action='store_true', help='also label modes by chain')
    ap.add_argument('--chains', default='', help='comma-separated chains to use (default: all)')
    ap.add_argument('--min-samples', type=int, default=1000, help='smallest mode kept (default 1000)')
    ap.add_argument('--coverage', type=float, default=0.95, help='fraction of own samples every dart holds (default 0.95)')
    ap.add_argument('--radius', type=float, help='dart radius (overrides --coverage)')
    ap.add_argument('--shrink', type=float, default=0., help='blend weight of the pooled within-mode covariance, in [0,1]')
    ap.add_argument('--inflate', type=float, default=1., help='scale every Cholesky factor by this factor (default 1)')
    ap.add_argument('--forbid', default='', help='LO,HI: values strictly between them have zero prior for the '
                    '--forbid-parameters (a sign gap), used only in the report')
    ap.add_argument('--forbid-parameters', default='', help='comma-separated parameters with the --forbid gap '
                    '(default: the --sectors parameters)')
    ap.add_argument('--output', default='modes.txt', help='library file (default modes.txt)')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()

    par = [s for s in a.parameters.split(',') if s]
    sec = [s for s in a.sectors.split(',') if s]
    if not sec and not a.by_chain:
        raise SystemExit('pass --sectors and/or --by-chain to say what separates the modes')
    if len(set(par)) != len(par):
        raise SystemExit('duplicate --parameters')
    if not (0. <= a.shrink <= 1.) or not a.inflate > 0. or not (0. < a.coverage <= 1.):
        raise SystemExit('need 0 <= --shrink <= 1, --inflate > 0 and 0 < --coverage <= 1')
    forbid = None
    if a.forbid:
        forbid = tuple(float(v) for v in a.forbid.split(','))
        if len(forbid) != 2 or not forbid[0] < forbid[1]:
            raise SystemExit('--forbid needs LO,HI with LO < HI')
    branches = sorted(set(['Chain', 'Phase'] + par + sec))
    data, limits = read_tree(a.root, a.tree, branches)
    keep = data['Phase'] == 1
    if a.chains:
        keep &= np.isin(data['Chain'], [int(c) for c in a.chains.split(',')])
    X = np.column_stack([data[p][keep] for p in par]).astype(float)
    chain = data['Chain'][keep].astype(int)
    labels = np.array([''] * len(X), dtype=object)
    if sec:
        S = np.column_stack([data[p][keep] for p in sec])
        labels = np.array([''.join('+' if v > 0 else '-' for v in row) for row in S], dtype=object)
    if a.by_chain:
        labels = np.array([(l + ' ' if l else '') + f'chain{c}' for l, c in zip(labels, chain)], dtype=object)
    uniq, counts = np.unique(labels, return_counts=True)
    order = np.argsort(-counts)
    modes = [uniq[i] for i in order if counts[i] >= a.min_samples]
    print(f"{len(X)} production samples, {len(uniq)} groups, {len(modes)} with >= {a.min_samples} samples")
    if len(modes) < 2:
        raise SystemExit('need at least two modes')
    d = len(par)
    means, covs = [], []
    for m in modes:
        Y = X[labels == m]
        means.append(Y.mean(0))
        covs.append(np.cov(Y.T).reshape(d, d))
    pooled = sum(c * (labels == m).sum() for c, m in zip(covs, modes)) / sum((labels == m).sum() for m in modes)
    chol, inv = [], []
    for c in covs:
        L = np.linalg.cholesky((1. - a.shrink) * c + a.shrink * pooled) * a.inflate
        chol.append(L)
        inv.append(np.linalg.inv(L))

    def radii(Y, k):
        return np.linalg.norm((Y - means[k]) @ inv[k].T, axis=1)

    own = [radii(X[labels == m], k) for k, m in enumerate(modes)]
    r = a.radius if a.radius else max(np.quantile(z, a.coverage) for z in own)
    inside = np.column_stack([radii(X, k) < r for k in range(len(modes))])
    n = inside.sum(1)
    print(f"dart radius {r:.4g}: samples in exactly one dart {np.mean(n == 1):.3f}, in none {np.mean(n == 0):.3f}, "
          f"in several {np.mean(n > 1):.4f}")
    lo = np.array([limits.get(p, (-np.inf, np.inf))[0] for p in par])
    hi = np.array([limits.get(p, (-np.inf, np.inf))[1] for p in par])
    gapped = set(a.forbid_parameters.split(',')) - {''} if a.forbid_parameters else set(sec)
    if a.forbid_parameters and not forbid:
        raise SystemExit('--forbid-parameters requires --forbid')
    if gapped - set(par):
        raise SystemExit('--forbid-parameters must be library parameters: ' + ','.join(sorted(gapped - set(par))))
    gap = np.array([p in gapped for p in par]) if forbid else np.zeros(d, bool)
    rng = np.random.default_rng(a.seed)
    print(f"{'mode':<24} {'samples':>8} {'own dart':>8} {'log|det L|':>10}  chains")
    for k, m in enumerate(modes):
        sel = labels == m
        ch, cn = np.unique(chain[sel], return_counts=True)
        print(f"{m:<24} {sel.sum():8d} {np.mean(own[k] < r):8.3f} {np.log(np.diag(chol[k])).sum():10.3f}  "
              + ' '.join(f"{c}:{v}" for c, v in zip(ch, cn)))
    # Mapped points of samples in one dart: share within the limits and alone in the target dart.
    one = np.flatnonzero(n == 1)
    pick = rng.choice(one, min(3000, len(one)), replace=False) if len(one) else one
    ok = alone = tot = 0
    for i in pick:
        k = int(np.argmax(inside[i]))
        z = inv[k] @ (X[i] - means[k])
        for j in range(len(modes)):
            if j == k:
                continue
            y = means[j] + chol[j] @ z
            tot += 1
            single = sum(np.linalg.norm(inv[q] @ (y - means[q])) < r for q in range(len(modes))) == 1
            alone += single
            ok += single and bool(np.all(y >= lo) and np.all(y <= hi)) and not (
                forbid and np.any((y[gap] > forbid[0]) & (y[gap] < forbid[1])))
    if tot:
        print(f"mapped points: alone in their target dart {alone / tot:.3f}, and within the limits"
              + (' outside --forbid' if forbid else '') + f" {ok / tot:.3f}"
              + ('' if limits else ' (no parameters tree: limits unknown)'))

    with open(a.output, 'w') as out:
        out.write(f"BAT_MODE_JUMPS 1\nPARAMETERS {d}\n")
        for p in par:
            out.write(quote(p) + '\n')
        out.write(f"RADIUS {float(r)!r}\nMODES {len(modes)}\n")
        for m, mu, L in zip(modes, means, chol):
            out.write(f"MODE {quote(m)}\n")
            out.write(' '.join(repr(float(v)) for v in mu) + '\n')
            for i in range(d):
                out.write(' '.join(repr(float(L[i, l])) for l in range(i + 1)) + '\n')
        out.write("END\n")
    print(f"wrote {a.output}")


if __name__ == '__main__':
    sys.exit(main())
