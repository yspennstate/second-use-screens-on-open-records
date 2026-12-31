"""Engine for the screen simulation (standard library only). See PRESPEC.md.
All tests are done on q = z^2 (equivalent to two-sided p). Common random numbers across tau / rho / pi within a world."""
import csv, math, random
from math import sqrt, erfc
from statistics import NormalDist, median

ND = NormalDist()
ALPHA = 0.05
Q05 = ND.inv_cdf(1 - ALPHA / 2) ** 2
TRUNC_C = 2.0
KAPPA = 1 - 2 * TRUNC_C * ND.pdf(TRUNC_C) / (2 * ND.cdf(TRUNC_C) - 1)  # variance of N(0,1) truncated at +-2
MS = (10, 30, 100, 300)
EFFECTS = (0.1, 0.2, 0.4)
NPROBE = 20


def qcrit(p):
    """z^2 critical value for a two-sided p."""
    return ND.inv_cdf(p / 2) ** 2


class Thresholds:
    def __init__(self, N):
        self.N = N
        # index k = 1..N ; element 0 unused
        self.bh = [0.0] + [qcrit(ALPHA * k / N) for k in range(1, N + 1)]
        self.holm = [0.0] + [qcrit(ALPHA / (N - k + 1)) for k in range(1, N + 1)]
        self.rep = [0.0] + [qcrit(ALPHA / k) for k in range(1, N + 1)]  # Bonferroni across k hits taken forward


def bh_k(cand, th):
    """cand: (q, i) sorted descending, all q >= Q05. Number rejected by Benjamini-Hochberg."""
    c = th.bh
    k = len(cand)
    while k and cand[k - 1][0] < c[k]:
        k -= 1
    return k


def holm_k(cand, th):
    c = th.holm
    k, n = 0, len(cand)
    while k < n and cand[k][0] >= c[k + 1]:
        k += 1
    return k


def fit_controls(y, se2):
    """Maximum likelihood (mu, tau^2) for y ~ N(mu, tau^2 + se^2)."""
    t2 = 0.02
    mu = 0.0
    for _ in range(200):
        w = [1.0 / (t2 + b) for b in se2]
        sw = sum(w)
        mu = sum(a * v for a, v in zip(y, w)) / sw
        num = sum(v * v * ((a - mu) * (a - mu) - b) for a, b, v in zip(y, se2, w))
        den = sum(v * v for v in w)
        new = max(0.0, num / den)
        done = abs(new - t2) < 1e-6
        t2 = new
        if done:
            break
    return mu, t2


def fit_bulk(y, se2):
    """Empirical null from the bulk: estimating equations of a normal truncated at |r| < 2, iterated."""
    mu = median(y)
    mad = median([abs(a - mu) for a in y]) * 1.4826
    t2 = max(0.0, mad * mad - median(se2))
    c2 = TRUNC_C * TRUNC_C
    ik = 1.0 / KAPPA
    for _ in range(40):
        sw = swy = num = den = 0.0
        for a, b in zip(y, se2):
            s2 = t2 + b
            d = a - mu
            d2 = d * d
            if d2 < c2 * s2:
                w = 1.0 / s2
                ww = w * w
                sw += w
                swy += w * a
                num += ww * (d2 * ik - b)
                den += ww
        newmu = swy / sw
        new = max(0.0, num / den)
        done = abs(new - t2) < 2e-6 and abs(newmu - mu) < 1e-4
        mu, t2 = newmu, new
        if done:
            break
    return mu, t2


def fit_bulk_z(z):
    """Efron-type: one normal fitted to the centre of the z-scores (ignores that se differs). sigma floored at 1."""
    mu = median(z)
    sig = max(1.0, median([abs(a - mu) for a in z]) * 1.4826)
    for _ in range(40):
        lim = TRUNC_C * sig
        lo, hi = mu - lim, mu + lim
        sel = [a for a in z if lo < a < hi]
        n = len(sel)
        newmu = sum(sel) / n
        var = sum((a - newmu) * (a - newmu) for a in sel) / n / KAPPA
        new = max(1.0, sqrt(var))
        done = abs(new - sig) < 1e-3 and abs(newmu - mu) < 1e-3
        mu, sig = newmu, new
        if done:
            break
    return mu, sig


class Acc:
    """Per setting and design: per-world records."""

    def __init__(self):
        self.D, self.TD, self.TDb = [], [], []
        self.pw = [0.0, 0.0, 0.0]
        self.npw = 0
        self.top = []
        self.mu = []
        self.tau = []

    def add(self, D, TD, TDb):
        self.D.append(D)
        self.TD.append(TD)
        self.TDb.append(TDb)


def mean_se(x):
    n = len(x)
    m = sum(x) / n
    v = sum((a - m) * (a - m) for a in x) / (n - 1) if n > 1 else 0.0
    return m, sqrt(v / n)


def pct(sx, p):
    return sx[min(len(sx) - 1, max(0, int(round(p * (len(sx) - 1)))))]


FIELDS = ['N', 'pi', 'tau', 'rho', 'design', 'worlds', 'TD', 'TD_se', 'TD_p2.5', 'TD_p97.5', 'FD', 'FD_se', 'FD_p2.5', 'FD_p97.5',
          'D', 'TD_benefit', 'FDR', 'FDR_se', 'FDP_p97.5', 'PPV', 'PPV_se', 'P_anyD', 'P_anyTD', 'power_0.1', 'power_0.2', 'power_0.4',
          'top20_TD', 'top20_TD_se', 'P_top20_any', 'mu_hat', 'tau_hat']


def summarise(key, a):
    N, pi, tau, rho, design = key
    n = len(a.D)
    fd = [d - t for d, t in zip(a.D, a.TD)]
    fdp = [f / d if d else 0.0 for f, d in zip(fd, a.D)]
    td_m, td_se = mean_se(a.TD)
    fd_m, fd_se = mean_se(fd)
    d_m, _ = mean_se(a.D)
    fdr, fdr_se = mean_se(fdp)
    if d_m > 0:
        ppv = td_m / d_m
        _, rse = mean_se([t - ppv * d for t, d in zip(a.TD, a.D)])
        ppv_se = rse / d_m
    else:
        ppv = ppv_se = ''
    st, sf, sp = sorted(a.TD), sorted(fd), sorted(fdp)
    row = dict(N=N, pi=pi, tau=tau, rho=rho, design=design, worlds=n, TD=td_m, TD_se=td_se, FD=fd_m, FD_se=fd_se, D=d_m,
               TD_benefit=sum(a.TDb) / n, FDR=fdr, FDR_se=fdr_se, PPV=ppv, PPV_se=ppv_se,
               P_anyD=sum(1 for d in a.D if d) / n, P_anyTD=sum(1 for t in a.TD if t) / n)
    row.update({'TD_p2.5': pct(st, .025), 'TD_p97.5': pct(st, .975), 'FD_p2.5': pct(sf, .025), 'FD_p97.5': pct(sf, .975),
                'FDP_p97.5': pct(sp, .975)})
    if a.npw:
        row.update({'power_0.1': a.pw[0] / a.npw, 'power_0.2': a.pw[1] / a.npw, 'power_0.4': a.pw[2] / a.npw})
    if a.top:
        m, s = mean_se(a.top)
        row.update(top20_TD=m, top20_TD_se=s, P_top20_any=sum(1 for t in a.top if t) / n)
    if a.mu:
        row.update(mu_hat=sum(a.mu) / len(a.mu), tau_hat=sum(a.tau) / len(a.tau))
    for k, v in row.items():
        if isinstance(v, float):
            row[k] = float('%.6g' % v)
    return row


def write_csv(path, store):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        for key, a in store.items():
            w.writerow(summarise(key, a))


def draw_classes(rng, n):
    cls = []
    c = 0
    while len(cls) < n:
        cls.extend([c] * rng.randint(5, 20))
        c += 1
    return cls[:n], c


def systematic_unit(rng, cls, ncls, rho, zc, zi):
    a, b = sqrt(rho), sqrt(1 - rho)
    return [a * zc[c] + b * x for c, x in zip(cls, zi)]


def run(N, worlds, seed, taus, rhos, pis, store, *, bias=0.0, sd_true=0.25, se_lo=0.03, se_hi=0.2, heavy=False, benefit_only=False,
        ctrl_tau_mult=1.0, ctrl_shift=0.0, ctrl_cluster=False, ms=MS, two_stage=True, bulk=True, power=True, tag=''):
    th = Thresholds(N)
    lo, lr = math.log(se_lo), math.log(se_hi / se_lo)
    step = max(1, N // 4000)  # bulk fits on every step-th candidate (N=20,000 -> 4,000)
    # se quadrature for closed-form power (midpoints of the log-uniform)
    seq = [math.exp(lo + lr * (j + .5) / 12) for j in range(12)]
    ncp = max(ms) if ms else 0

    def acc(pi, tau, rho, design):
        key = (N, pi, tau, rho, design + tag)
        a = store.get(key)
        if a is None:
            a = store[key] = Acc()
        return a

    for w in range(worlds):
        rng = random.Random('%d-%d-%d' % (seed, N, w))
        g, U = rng.gauss, rng.random
        cls, ncls = draw_classes(rng, N)
        se = [math.exp(lo + lr * U()) for _ in range(N)]
        se2 = [s * s for s in se]
        noise = [s * g(0, 1) for s in se]
        u = [U() for _ in range(N)]
        truths = {}
        maxpi = max(pis)
        idx_all = [i for i in range(N) if u[i] < maxpi]
        eff = {i: sd_true * g(0, 1) for i in idx_all}
        if benefit_only:
            eff = {i: -abs(v) for i, v in eff.items()}
        for pi in pis:
            truths[pi] = [(i, eff[i]) for i in idx_all if u[i] < pi]
        zc = [g(0, 1) for _ in range(ncls)]
        zi = [g(0, 1) for _ in range(N)]
        zc2 = [g(0, 1) for _ in range(ncls)]
        zi2 = [g(0, 1) for _ in range(N)]
        noise2 = [s * g(0, 1) for s in se]
        if heavy:  # t with 3 df, scaled to unit variance: z / sqrt(chi2_3)
            sc = [1 / sqrt(g(0, 1) ** 2 + g(0, 1) ** 2 + g(0, 1) ** 2) for _ in range(N)]
            sc2 = [1 / sqrt(g(0, 1) ** 2 + g(0, 1) ** 2 + g(0, 1) ** 2) for _ in range(N)]
        # negative controls: two independent sets (discovery source, second source)
        ctr = []
        for _ in range(2):
            cse = [math.exp(lo + lr * U()) for _ in range(ncp)]
            cn = [s * g(0, 1) for s in cse]
            if ctrl_cluster:
                ccls, cnc = draw_classes(rng, ncp)
                czc = [g(0, 1) for _ in range(cnc)]
            else:
                ccls, czc = None, None
            czi = [g(0, 1) for _ in range(ncp)]
            if heavy:
                csc = [1 / sqrt(g(0, 1) ** 2 + g(0, 1) ** 2 + g(0, 1) ** 2) for _ in range(ncp)]
            else:
                csc = None
            ctr.append(([s * s for s in cse], cn, ccls, czc, czi, csc))
        # probes for two-stage power: (se^2, noise1, sys1, noise2, sys_fresh)
        probes = []
        if power and two_stage:
            for _ in range(NPROBE):
                s = math.exp(lo + lr * U())
                probes.append((s * s, s * g(0, 1), g(0, 1), s * g(0, 1), g(0, 1)))

        for rho in rhos:
            unit = systematic_unit(rng, cls, ncls, rho, zc, zi)
            unit2 = systematic_unit(rng, cls, ncls, rho, zc2, zi2)
            if heavy:
                unit = [a * b for a, b in zip(unit, sc)]
                unit2 = [a * b for a, b in zip(unit2, sc2)]
            cunits = []
            for cse2, cn, ccls, czc, czi, csc in ctr:
                if ctrl_cluster:
                    cu = systematic_unit(rng, ccls, 0, rho, czc, czi)
                else:
                    cu = czi
                if heavy:
                    cu = [a * b for a, b in zip(cu, csc)]
                cunits.append(cu)
            for tau in taus:
                # control fits (do not depend on pi)
                fits = []
                for (cse2, cn, *_), cu in zip(ctr, cunits):
                    ct = tau * ctrl_tau_mult
                    cy = [n + bias + ctrl_shift + ct * s for n, s in zip(cn, cu)]
                    fits.append({m: fit_controls(cy[:m], cse2[:m]) for m in ms})
                y0 = [n + bias + tau * s for n, s in zip(noise, unit)]
                for pi in pis:
                    truth = truths[pi]
                    y = y0[:]
                    for i, b in truth:
                        y[i] += b

                    def candidates(mu, t2):
                        c = [(d * d / (v + t2), i) for i, (a, v) in enumerate(zip(y, se2)) if (d := a - mu) * d >= Q05 * (v + t2)]
                        c.sort(reverse=True)
                        return c

                    def score(mu, t2, qmin, yy=None):
                        """TD and TD with benefit (negative true effect) among candidates with q >= qmin."""
                        td = tdb = 0
                        for i, b in truth:
                            d = y[i] - mu
                            if d * d / (se2[i] + t2) >= qmin and d * b > 0:
                                td += 1
                                if b < 0:
                                    tdb += 1
                        return td, tdb

                    def record(name, mu, t2, cand, k):
                        a = acc(pi, tau, rho, name)
                        td, tdb = score(mu, t2, cand[k - 1][0]) if k else (0, 0)
                        D = k
                        if benefit_only:  # only protective hits are reported
                            D = sum(1 for q, i in cand[:k] if y[i] - mu < 0)
                        a.add(D, td, tdb)
                        return a

                    def add_power(a, mu, t2, qthr):
                        zt = sqrt(qthr)
                        r2 = sqrt(2)
                        for j, delta in enumerate(EFFECTS):
                            tot = 0.0
                            if benefit_only:
                                delta = -delta
                            for s in seq:
                                sd = sqrt(tau * tau + s * s)
                                cut = zt * sqrt(s * s + t2)
                                if delta > 0:
                                    tot += 0.5 * erfc((mu + cut - delta - bias) / sd / r2)
                                else:
                                    tot += 0.5 * erfc(-(mu - cut - delta - bias) / sd / r2)
                            a.pw[j] += tot / len(seq)
                        a.npw += 1

                    def top20(a, mu, t2, cand):
                        top = cand[:20]
                        if len(top) < 20:
                            top = sorted(((((v0 - mu) ** 2) / (v + t2), i) for i, (v0, v) in enumerate(zip(y, se2))), reverse=True)[:20]
                        tset = dict(truth)
                        a.top.append(sum(1 for q, i in top if i in tset and (y[i] - mu) * tset[i] > 0))

                    def single(name, mu, t2, *, est=False, bonf=False, want_top=False):
                        cand = candidates(mu, t2)
                        k = bh_k(cand, th)
                        a = record(name, mu, t2, cand, k)
                        if power:
                            add_power(a, mu, t2, th.bh[min(N, k + 1)])
                        if want_top:
                            top20(a, mu, t2, cand)
                        if est:
                            a.mu.append(mu)
                            a.tau.append(sqrt(t2))
                        if bonf:
                            kb = 0
                            while kb < len(cand) and cand[kb][0] >= th.bh[1]:
                                kb += 1
                            b = record(name + '_bonf', mu, t2, cand, kb)
                            if power:
                                add_power(b, mu, t2, th.bh[1])
                        return cand, k

                    # a, b, c on raw p
                    raw = candidates(0.0, 0.0)
                    a = record('a_raw', 0.0, 0.0, raw, len(raw))
                    if power:
                        add_power(a, 0.0, 0.0, Q05)
                    kb = 0
                    while kb < len(raw) and raw[kb][0] >= th.bh[1]:
                        kb += 1
                    a = record('b_bonferroni', 0.0, 0.0, raw, kb)
                    if power:
                        add_power(a, 0.0, 0.0, th.bh[1])
                    kh = holm_k(raw, th)
                    a = record('b_holm', 0.0, 0.0, raw, kh)
                    if power:
                        add_power(a, 0.0, 0.0, th.holm[min(N, kh + 1)])
                    kc = bh_k(raw, th)
                    a = record('c_BH', 0.0, 0.0, raw, kc)
                    if power:
                        add_power(a, 0.0, 0.0, th.bh[min(N, kc + 1)])
                    top20(a, 0.0, 0.0, raw)
                    # d empirical null
                    if bulk:
                        mu, t2 = fit_bulk(y[::step], se2[::step])
                        single('d_bulk', mu, t2, est=True)
                        z = [v / s for v, s in zip(y, se)]
                        mz, sz = fit_bulk_z(z[::step])
                        cand = [(q, i) for i, v in enumerate(z) if (q := ((v - mz) / sz) ** 2) >= Q05]
                        cand.sort(reverse=True)
                        k = bh_k(cand, th)
                        a = acc(pi, tau, rho, 'd_z_efron')
                        td = tdb = 0
                        if k:
                            qm = cand[k - 1][0]
                            for i, b in truth:
                                d = z[i] - mz
                                if (d / sz) ** 2 >= qm and d * b > 0:
                                    td += 1
                                    tdb += b < 0
                        D = k if not benefit_only else sum(1 for q, i in cand[:k] if z[i] < mz)
                        a.add(D, td, tdb)
                        a.mu.append(mz)
                        a.tau.append(sz)  # for this design the column holds sigma of the z-scores
                    # e controls
                    kept = {}
                    for m in ms:
                        mu, t2 = fits[0][m]
                        kept[m] = single('e_m%d' % m, mu, t2, est=True, bonf=True, want_top=(m == 30)) + (mu, t2)
                    single('e_fixed0.17', 0.0, 0.17 ** 2)
                    single('oracle', bias, tau * tau, bonf=True, want_top=True)

                    if not two_stage:
                        continue
                    # f two stages
                    s_half = None
                    for src in ('shared', 'half', 'fresh'):
                        def y2_of(i, b):
                            if src == 'shared':
                                s = unit[i]
                            elif src == 'fresh':
                                s = unit2[i]
                            else:
                                s = 0.5 * unit[i] + 0.8660254 * unit2[i]
                            return b + bias + tau * s + noise2[i]

                        bdict = dict(truth)
                        stages = [('f_' + src, raw, kc, (0.0, 0.0), (0.0, 0.0))]
                        if 30 in kept:
                            cand30, k30, mu1, t21 = kept[30]
                            second = (mu1, t21) if src == 'shared' else fits[1][30]
                            stages.append(('fcal_' + src, cand30, k30, (mu1, t21), second))
                        for name, cand, k, (mu1, t21), (mu2, t22) in stages:
                            D = TD = TDb = Dn = TDn = TDnb = 0
                            if k:
                                crit = th.rep[k]
                                for _, i in cand[:k]:
                                    b = bdict.get(i, 0.0)
                                    d1 = y[i] - mu1
                                    d2 = y2_of(i, b) - mu2
                                    if d1 * d2 <= 0:
                                        continue
                                    q2 = d2 * d2 / (se2[i] + t22)
                                    if q2 < Q05:
                                        continue
                                    ok = d1 * b > 0
                                    prot = (not benefit_only) or d1 < 0
                                    if prot:
                                        Dn += 1
                                        TDn += ok
                                        TDnb += ok and b < 0
                                        if q2 >= crit:
                                            D += 1
                                            TD += ok
                                            TDb += ok and b < 0
                            a = acc(pi, tau, rho, name)
                            a.add(D, TD, TDb)
                            acc(pi, tau, rho, name + '_nominal').add(Dn, TDn, TDnb)
                            if power and not benefit_only:
                                q1 = th.bh[min(N, k + 1)]
                                crit = th.rep[min(N, k + 1)]
                                an = acc(pi, tau, rho, name + '_nominal')
                                for j, delta in enumerate(EFFECTS):
                                    hit = hitn = 0
                                    for v, n1, z1, n2, z2 in probes:
                                        d1 = delta + bias + tau * z1 + n1 - mu1
                                        if d1 <= 0 or d1 * d1 < q1 * (v + t21):
                                            continue
                                        s = z1 if src == 'shared' else z2 if src == 'fresh' else 0.5 * z1 + 0.8660254 * z2
                                        d2 = delta + bias + tau * s + n2 - mu2
                                        if d2 <= 0 or d2 * d2 < Q05 * (v + t22):
                                            continue
                                        hitn += 1
                                        hit += d2 * d2 >= crit * (v + t22)
                                    a.pw[j] += hit / NPROBE
                                    an.pw[j] += hitn / NPROBE
                                a.npw += 1
                                an.npw += 1
