"""Checks 4 and 5 of PRESPEC. Seed 7100.
(5a) expected raw p<0.05 discoveries and true discoveries by numerical integration vs the grid;
(5b) BH and Holm re-implemented on p-values vs the engine's z^2 implementation;
(4)  permutation: truth labels shuffled against the estimates."""
import csv, math, random
from math import erfc, sqrt, exp, log
import simcore as S

out = open('check_independent.txt', 'w')


def say(*a):
    print(*a)
    print(*a, file=out)


Z = 1.959963984540054
Phi = lambda x: 0.5 * erfc(-x / sqrt(2))
ses = [exp(log(0.03) + log(0.2 / 0.03) * (j + .5) / 60) for j in range(60)]


def expected_raw(N, pi, tau, sd=0.25):
    fp = td = 0.0
    nb = 400
    betas = [sd * 6 * (j + .5) / nb for j in range(nb)]  # positive half
    wts = [2 * exp(-0.5 * (b / sd) ** 2) / (sd * sqrt(2 * math.pi)) * sd * 6 / nb for b in betas]
    anyt = 0.0
    for s in ses:
        v = sqrt(tau * tau + s * s)
        fp += 2 * Phi(-Z * s / v)
        anyt += 2 * Phi(-Z * s / sqrt(v * v + sd * sd))
        td += sum(w * Phi((b - Z * s) / v) for b, w in zip(betas, wts))
    fp, anyt, td = fp / len(ses), anyt / len(ses), td / len(ses)
    return N * ((1 - pi) * fp + pi * anyt), N * pi * td


say('5a. raw p<0.05: numerical integration vs simulation (grid_N2000, rho=0.3)')
grid = {(float(r['pi']), float(r['tau']), float(r['rho']), r['design']): r for r in csv.DictReader(open('grid_N2000_rho0-0.3-0.6.csv'))}
worst = 0.0
for pi in (0.001, 0.003, 0.01, 0.03):
    for tau in (0.0, 0.1, 0.17, 0.3):
        D, TD = expected_raw(2000, pi, tau)
        r = grid[(pi, tau, 0.3, 'a_raw')]
        sD, sTD = float(r['D']), float(r['TD'])
        worst = max(worst, abs(sD / D - 1))
        zt = (sTD - TD) / float(r['TD_se']) if float(r['TD_se']) else 0
        say('pi=%g tau=%g  D exact %.2f sim %.2f | TD exact %.3f sim %.3f (z=%.1f)' % (pi, tau, D, sD, TD, sTD, zt))
say('largest relative difference in D: %.4f' % worst)


def bh_p(p, alpha=0.05):
    n = len(p)
    k = 0
    for i, v in enumerate(sorted(p), 1):
        if v <= alpha * i / n:
            k = i
    return k


def holm_p(p, alpha=0.05):
    n = len(p)
    k = 0
    for i, v in enumerate(sorted(p)):
        if v <= alpha / (n - i):
            k += 1
        else:
            break
    return k


rng = random.Random(7100)
bad = 0
total = 0
nonzero = 0
for t in range(600):
    N = rng.choice((20, 500, 2000))
    th = S.Thresholds(N)
    frac = rng.choice((0, 0.01, 0.2))
    z = [rng.gauss(0, 1) + (rng.gauss(0, 5) if rng.random() < frac else 0) for _ in range(N)]
    cand = sorted(((v * v, i) for i, v in enumerate(z) if v * v >= S.Q05), reverse=True)
    p = [erfc(abs(v) / sqrt(2)) for v in z]
    a, b = S.bh_k(cand, th), bh_p(p)
    c, d = S.holm_k(cand, th), holm_p(p)
    bad += (a != b) + (c != d)
    total += 2
    nonzero += (b > 0) + (d > 0)
say('5b. BH/Holm second implementation: %d disagreements in %d comparisons (%d with at least one rejection)' % (bad, total, nonzero))

# 4. permutation
say('4. permutation of truth labels (N=2000, pi=0.03, tau=0.17, rho=0.3, 600 worlds)')
N, pi, tau, rho = 2000, 0.03, 0.17, 0.3
th = S.Thresholds(N)
res = {}
for w in range(600):
    rng = random.Random('7100-%d' % w)
    cls, ncls = S.draw_classes(rng, N)
    se = [exp(log(0.03) + log(0.2 / 0.03) * rng.random()) for _ in range(N)]
    beta = [rng.gauss(0, 0.25) if rng.random() < pi else 0.0 for _ in range(N)]
    unit = S.systematic_unit(rng, cls, ncls, rho, [rng.gauss(0, 1) for _ in range(ncls)], [rng.gauss(0, 1) for _ in range(N)])
    y = [b + tau * u + s * rng.gauss(0, 1) for b, u, s in zip(beta, unit, se)]
    perm = beta[:]
    rng.shuffle(perm)
    for name, t2 in (('raw_BH', 0.0), ('oracle_BH', tau * tau)):
        cand = sorted((((v * v) / (s * s + t2), i) for i, (v, s) in enumerate(zip(y, se)) if v * v >= S.Q05 * (s * s + t2)), reverse=True)
        k = S.bh_k(cand, th)
        r = res.setdefault(name, [0, 0, 0, 0, 0])
        for _, i in cand[:k]:
            r[0] += 1
            r[1] += beta[i] * y[i] > 0
            r[2] += perm[i] * y[i] > 0
            r[3] += beta[i] != 0
            r[4] += perm[i] != 0
for name, r in res.items():
    D = r[0]
    say('%s: discoveries %d | PPV real %.4f, permuted %.4f (expected pi/2=%.4f) | ignoring sign: real %.4f, permuted %.4f (expected pi=%.4f)'
        % (name, D, r[1] / D, r[2] / D, pi / 2, r[3] / D, r[4] / D, pi))
out.close()
