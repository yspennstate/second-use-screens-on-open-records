"""Shared code. Standard library only."""
import gzip, math, random, bisect
from statistics import NormalDist

ND = NormalDist()
COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}


def opn(fn):
    return gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn)


def load_ldl(fn):
    out = []
    with opn(fn) as f:
        f.readline()
        for line in f:
            c, pos, ref, alt, n, af, b, se, p, rsid = line.rstrip('\n').split('\t')
            b, se = float(b), float(se)
            if se <= 0:
                continue
            out.append(dict(c=c, pos=int(pos), ref=ref, alt=alt, n=int(n), af=float(af), bx=b, sx=se,
                            zx=abs(b / se), p=p, rsid=rsid))
    return out


def load_cad(fn):
    d = {}
    with opn(fn) as f:
        f.readline()
        for line in f:
            c, pos, ea, oa, b, se, p, n, af = line.rstrip('\n').split('\t')[:9]
            try:
                b, se = float(b), float(se)
            except ValueError:
                continue
            try:
                af = float(af)
            except ValueError:
                af = None
            if se > 0:
                d.setdefault((c, int(pos)), []).append((ea, oa, b, se, af, p))
    return d


def align(v, cad, stats=None):
    """Return (CAD beta for the LDL ALT allele, se, CAD frequency of LDL ALT, how) or (None, reason)."""
    rows = cad.get((v['c'], v['pos']))
    if not rows:
        return None, 'no_position'
    ref, alt, f = v['ref'], v['alt'], v['af']
    pal = COMP[ref] == alt
    reason = 'alleles_differ'
    for ea, oa, b, se, caf, p in rows:
        ea, oa = ea.upper(), oa.upper()
        if ea not in COMP or oa not in COMP:
            continue
        direct = {ea, oa} == {ref, alt}
        flipped = {COMP[ea], COMP[oa]} == {ref, alt}
        if not (direct or flipped):
            continue
        if pal:
            if 0.42 <= f <= 0.58:
                return None, 'palindromic_ambiguous'
            if caf is None or 0.42 <= caf <= 0.58:
                reason = 'palindromic_no_cad_freq'
                continue
            s = 1 if abs(caf - f) < abs((1 - caf) - f) else -1
            how = 'pal_by_freq'
        elif direct:
            s = 1 if ea == alt else -1
            how = 'direct' if ea == alt else 'swapped'
        else:
            s = 1 if COMP[ea] == alt else -1
            how = 'strand_flip'
        cf = None if caf is None else (caf if s == 1 else 1 - caf)
        return (s * b, se, cf, how), None
    return None, reason


def thin(vs, window):
    """Strongest first; keep if no kept variant on the chromosome within `window` bp."""
    kept, at = [], {}
    for v in sorted(vs, key=lambda v: (-v['zx'], int(v['c']), v['pos'])):
        L = at.setdefault(v['c'], [])
        i = bisect.bisect_left(L, v['pos'])
        if (i > 0 and v['pos'] - L[i - 1] <= window) or (i < len(L) and L[i] - v['pos'] <= window):
            continue
        L.insert(i, v['pos'])
        kept.append(v)
    return kept


def attach(vs, cad):
    """Match to CAD and orient so that the exposure-raising allele is the effect allele."""
    out, why = [], {}
    for v in vs:
        m, r = align(v, cad)
        if m is None:
            why[r] = why.get(r, 0) + 1
            continue
        by, sy, cf, how = m
        s = 1 if v['bx'] >= 0 else -1
        u = dict(v)
        u.update(x=s * v['bx'], y=s * by, sy=sy, cf=cf, how=how, eaf=v['af'] if s == 1 else 1 - v['af'],
                 ea=v['alt'] if s == 1 else v['ref'])
        out.append(u)
    return out, why


def p2(z):
    return math.erfc(abs(z) / math.sqrt(2))


def ivw(x, y, sy):
    Sxx = Sxy = Syy = 0.0
    for a, b, s in zip(x, y, sy):
        w = 1.0 / (s * s)
        Sxx += w * a * a
        Sxy += w * a * b
        Syy += w * b * b
    k = len(x)
    beta = Sxy / Sxx
    Q = max(0.0, Syy - Sxy * Sxy / Sxx)
    phi = math.sqrt(max(1.0, Q / (k - 1))) if k > 1 else 1.0
    se = phi / math.sqrt(Sxx)
    return dict(beta=beta, se=se, se_fixed=1 / math.sqrt(Sxx), Q=Q, k=k, phi=phi, p=p2(beta / se),
                Sxx=Sxx, Sxy=Sxy, Syy=Syy)


def wmedian_point(r, w):
    o = sorted(range(len(r)), key=r.__getitem__)
    tot = sum(w)
    cum = 0.0
    prev_s = prev_r = None
    for i in o:
        s = (cum + w[i] / 2) / tot
        cum += w[i]
        if s >= 0.5:
            if prev_s is None:
                return r[i]
            return prev_r + (r[i] - prev_r) * (0.5 - prev_s) / (s - prev_s)
        prev_s, prev_r = s, r[i]
    return r[o[-1]]


def wmedian(x, sx, y, sy, nboot=1000, seed=1):
    w = [(a / s) ** 2 for a, s in zip(x, sy)]
    est = wmedian_point([b / a for a, b in zip(x, y)], w)
    rng = random.Random(seed)
    bs = []
    for _ in range(nboot):
        r = [rng.gauss(b, t) / rng.gauss(a, u) for a, u, b, t in zip(x, sx, y, sy)]
        bs.append(wmedian_point(r, w))
    m = sum(bs) / len(bs)
    se = math.sqrt(sum((b - m) ** 2 for b in bs) / (len(bs) - 1))
    return dict(beta=est, se=se, p=p2(est / se))


def egger(x, y, sy):
    w = [1 / (s * s) for s in sy]
    W = sum(w)
    mx = sum(a * b for a, b in zip(w, x)) / W
    my = sum(a * b for a, b in zip(w, y)) / W
    Sxx = sum(a * (b - mx) ** 2 for a, b in zip(w, x))
    b1 = sum(a * (b - mx) * (c - my) for a, b, c in zip(w, x, y)) / Sxx
    b0 = my - b1 * mx
    k = len(x)
    s2 = sum(a * (c - b0 - b1 * b) ** 2 for a, b, c in zip(w, x, y)) / (k - 2)
    f = max(1.0, s2)
    se1 = math.sqrt(f / Sxx)
    se0 = math.sqrt(f * (1 / W + mx * mx / Sxx))
    return dict(beta=b1, se=se1, p=p2(b1 / se1), int=b0, int_se=se0, int_p=p2(b0 / se0))


def i2gx(x, sx, sy):
    z = [a / s for a, s in zip(x, sy)]
    w = [(t / s) ** 2 for s, t in zip(sx, sy)]
    W = sum(w)
    m = sum(a * b for a, b in zip(w, z)) / W
    Q = sum(a * (b - m) ** 2 for a, b in zip(w, z))
    return max(0.0, (Q - (len(x) - 1)) / Q)


def orstr(beta, se):
    return 'OR %.3f (95%% CI %.3f-%.3f)' % (math.exp(beta), math.exp(beta - 1.95996 * se), math.exp(beta + 1.95996 * se))


def pstr(beta, se):
    z = abs(beta / se)
    p = p2(z)
    if p > 1e-300:
        return 'p=%.3g' % p
    return 'p=1e%d' % int((math.log(2) - z * z / 2 - math.log(z * math.sqrt(2 * math.pi))) / math.log(10))


def cols(u):
    return ([v['x'] for v in u], [v['sx'] for v in u], [v['y'] for v in u], [v['sy'] for v in u])


def corr(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sab = sum((i - ma) * (j - mb) for i, j in zip(a, b))
    return sab / math.sqrt(sum((i - ma) ** 2 for i in a) * sum((j - mb) ** 2 for j in b))
