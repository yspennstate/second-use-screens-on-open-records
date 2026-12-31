"""Match to CAD, lead-variant Wald ratios, top five, heterogeneity, pass rule, power, random-window control.
Follows PRESPEC.md. Reads only the files written by s1_extract.py and the CAD file."""
import gzip, math, os, random
from common import *
from mrlib import align, p2

ND_Z80 = 0.8416212
L12, L25 = math.log(1.2), math.log(2.5)


def chi2sf3(x):
    return math.erfc(math.sqrt(x / 2)) + math.sqrt(2 * x / math.pi) * math.exp(-x / 2)


def var(rsid, c, pos, ref, alt, af, b, se):
    return dict(rsid=rsid, c=c, pos=pos, ref=ref, alt=alt, af=af, bx=b, sx=se, z=abs(b / se))


# ---- LDL candidates
wins = {}
for g in GENES:
    vs, nall = [], 0
    with open('window_%s.tsv' % g) as f:
        f.readline()
        for line in f:
            rsid, c, pos, ref, alt, n, af, b, se, lp = line.rstrip('\n').split('\t')
            nall += 1
            af, b, se = float(af), float(b), float(se)
            if eligible(ref, alt, af, se):
                v = var(rsid, c, int(pos), ref, alt, af, b, se)
                v['n'] = int(n)
                vs.append(v)
    vs.sort(key=lambda v: (-v['z'], v['pos']))
    wins[g] = vs
    print('%s: %d rows in window, %d eligible' % (g, nall, len(vs)))

bins = {}
with open('ldl_bins.tsv') as f:
    f.readline()
    for line in f:
        c, k, pos, ref, alt, af, b, se, z, rsid = line.rstrip('\n').split('\t')
        bins.setdefault((c, int(k)), []).append(var(rsid, c, int(pos), ref, alt, float(af), float(b), float(se)))
nelig, gws = {}, {}
with open('ldl_bin_info.tsv') as f:
    f.readline()
    for line in f:
        c, k, n, h = line.split('\t')
        nelig[(c, int(k))] = int(n)
        if int(h):
            gws.setdefault(c, []).append(int(k))

# ---- CAD, only the positions needed
need = {(v['c'], v['pos']) for vs in wins.values() for v in vs}
need |= {(v['c'], v['pos']) for vs in bins.values() for v in vs}
cad, cadn = {}, {}
fn = os.environ['MEDDATA'] + '/lipid_cad/CAD_vanderHarst2018_GCST005195_build37.f.tsv.gz'
with gzip.open(fn, 'rt') as f:
    head = f.readline().rstrip('\n').split('\t')
    assert head[1:10] == ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta',
                          'standard_error', 'p_value', 'n', 'af'], head
    nrows = 0
    for line in f:
        nrows += 1
        x = line.split('\t', 10)
        cadn[x[8]] = cadn.get(x[8], 0) + 1
        try:
            key = (x[1], int(x[2]))
        except ValueError:
            continue
        if key not in need:
            continue
        try:
            b, se = float(x[5]), float(x[6])
        except ValueError:
            continue
        try:
            af = float(x[9])
        except ValueError:
            af = None
        if se > 0:
            cad.setdefault(key, []).append((x[3], x[4], b, se, af, x[7]))
print('CAD rows %d; positions kept %d of %d wanted' % (nrows, len(cad), len(need)))
top_n = sorted(cadn.items(), key=lambda t: -t[1])[:3]
print('CAD n column, most common values:', top_n)
print('UK Biobank stage in the abstract: 34541 + 261984 = %d; both stages: %d' % (34541 + 261984, 34541 + 261984 + 88192 + 162544))


def match(v):
    m, why = align(v, cad)
    if m is None:
        return None, why
    by, sy, cf, how = m
    s = 1 if v['bx'] >= 0 else -1          # orient to the LDL-raising allele
    u = dict(v)
    u.update(x=abs(v['bx']), y=s * by, sy=sy, how=how, cf=cf,
             ea=v['alt'] if s == 1 else v['ref'], eaf=v['af'] if s == 1 else 1 - v['af'])
    u['r'] = u['y'] / u['x']
    u['se1'] = sy / u['x']                                        # ignores exposure error
    u['se'] = math.sqrt(sy ** 2 / u['x'] ** 2 + u['y'] ** 2 * u['sx'] ** 2 / u['x'] ** 4)   # delta method
    return u, None


# allele-frequency check: LDL ALT frequency against CAD frequency after orientation, non-palindromic only
pairs = []
for vs in wins.values():
    for v in vs:
        m, why = align(v, cad)
        if m and m[3] != 'pal_by_freq' and m[2] is not None:
            pairs.append((v['af'], m[2]))
ma, mb = (sum(t) / len(pairs) for t in zip(*pairs))
r = sum((a - ma) * (b - mb) for a, b in pairs) / math.sqrt(
    sum((a - ma) ** 2 for a, _ in pairs) * sum((b - mb) ** 2 for _, b in pairs))
print('allele frequency check, %d matched non-palindromic window variants: r=%.4f, differ by >0.2: %d'
      % (len(pairs), r, sum(abs(a - b) > 0.2 for a, b in pairs)))


def OR(b, se):
    return '%.3f (%.3f-%.3f)' % (math.exp(b), math.exp(b - 1.959964 * se), math.exp(b + 1.959964 * se))


# ---- primary: lead variant
lead, five = {}, {}
for g, vs in wins.items():
    skipped, kept = [], []
    for v in vs:
        u, why = match(v)
        if u is None:
            if not kept:
                skipped.append((v['rsid'], v['pos'], round(v['z'], 1), why))
            continue
        if all(abs(u['pos'] - k['pos']) > 10000 for k in kept):
            kept.append(u)
        if len(kept) == 5:
            break
    lead[g], five[g] = kept[0], kept
    print('%s: higher-ranked variants that could not be matched: %d %s' % (g, len(skipped), skipped[:5]))


def qtest(vals, ses):
    w = [1 / s ** 2 for s in ses]
    m = sum(a * b for a, b in zip(w, vals)) / sum(w)
    Q = sum(a * (b - m) ** 2 for a, b in zip(w, vals))
    return m, math.sqrt(1 / sum(w)), Q


print('\n== PRIMARY: lead variant per window ==')
cols_ = ('gene rsid chr pos kb_from_gene ldl_raising_allele eaf ldl_beta ldl_se F var_explained ldl_n cad_beta cad_se '
         'match OR_per_SD_95CI log_or se_delta p p_first_order in_1.2_2.5').split()
with open('lead_variants.tsv', 'w') as o:
    o.write('\t'.join(cols_) + '\n')
    for g, u in lead.items():
        c, s, e = GENES[g]
        d = max(s - u['pos'], u['pos'] - e, 0) / 1000
        row = [g, u['rsid'], c, u['pos'], '%.1f' % d, u['ea'], '%.4f' % u['eaf'], '%.5f' % u['x'], '%.5f' % u['sx'],
               '%.0f' % u['z'] ** 2, '%.5f' % (2 * u['eaf'] * (1 - u['eaf']) * u['x'] ** 2), u['n'], '%.5f' % u['y'],
               '%.5f' % u['sy'], u['how'], OR(u['r'], u['se']), '%.4f' % u['r'], '%.4f' % u['se'],
               '%.3g' % p2(u['r'] / u['se']), '%.3g' % p2(u['r'] / u['se1']), 'yes' if L12 <= u['r'] <= L25 else 'NO']
        o.write('\t'.join(map(str, row)) + '\n')
        print('  '.join('%s=%s' % t for t in zip(cols_, row)))

print('\n== SECOND VERSION: best five matched, 10 kb apart. CORRELATED, no LD panel, not a proper estimate ==')
with open('top5_variants.tsv', 'w') as o:
    o.write('gene\trank\trsid\tpos\tbp_from_lead\tF\tldl_beta\tcad_beta\tcad_se\tOR_per_SD_95CI\n')
    for g, k in five.items():
        for i, u in enumerate(k):
            row = [g, i + 1, u['rsid'], u['pos'], u['pos'] - k[0]['pos'], '%.0f' % u['z'] ** 2, '%.5f' % u['x'],
                   '%.5f' % u['y'], '%.5f' % u['sy'], OR(u['r'], u['se'])]
            o.write('\t'.join(map(str, row)) + '\n')
            print('  '.join(map(str, row)))
        rs = [math.exp(u['r']) for u in k]
        print('  %s: n=%d, OR range %.3f to %.3f, %d of %d in 1.2-2.5' % (
            g, len(k), min(rs), max(rs), sum(1.2 <= x <= 2.5 for x in rs), len(rs)))

print('\n== HETEROGENEITY across the four lead ratios ==')
R = [lead[g]['r'] for g in GENES]
for name, key in (('delta-method SE (pre-specified)', 'se'), ('first-order SE (for information)', 'se1')):
    m, sm, Q = qtest(R, [lead[g][key] for g in GENES])
    print('%s: Q=%.3f on 3 df, p=%.4g, I2=%.0f%%, fixed-effect pooled OR %s' % (
        name, Q, chi2sf3(Q), max(0, (Q - 3) / Q) * 100, OR(m, sm)))
m, sm, Q = qtest(R, [lead[g]['se'] for g in GENES])
c1 = all(L12 <= x <= L25 for x in R)
c2 = chi2sf3(Q) >= 0.05
print('rule 1 (all four in 1.2-2.5):', c1, ' rule 2 (heterogeneity p>=0.05):', c2)
print('VERDICT:', 'CONFIRMED_CONTROL' if c1 and c2 else 'FAILED_CONTROL')

print('\n== POWER: smallest OR per SD detectable at 80%, one lead variant ==')
alphas = [(0.05, 1.959964), (0.0125, 2.497705), (5e-5, 4.055627), (2.5e-6, 4.707884)]
for g, u in lead.items():
    print(g, ' '.join('alpha=%g: OR %.3f;' % (a, math.exp((z + ND_Z80) * u['sy'] / u['x'])) for a, z in alphas),
          'CAD se=%.5f, LDL beta=%.4f' % (u['sy'], u['x']))

# ---- negative control: random windows
allowed = []
for c in AUTOSOMES:
    ks = [k for (cc, k) in nelig if cc == c]
    bad = set()
    for h in gws.get(c, []):
        bad.update(range(h - 119, h + 101))      # start bins whose window, widened by 100 bins each side, holds h
    for s in range(min(ks), max(ks) - 18):
        if s in bad:
            continue
        if c == '6' and s * BIN < 34000000 and (s + 20) * BIN > 25000000:
            continue
        if sum(nelig.get((c, k), 0) > 0 for k in range(s, s + 20)) >= 15:
            allowed.append((c, s))
last, disjoint = {}, 0
for c, s in allowed:
    if c not in last or s >= last[c] + 20:
        disjoint += 1
        last[c] = s
print('\n== NEGATIVE CONTROL ==')
print('allowed window starts: %d (about %d non-overlapping windows)' % (len(allowed), disjoint))

cache = {}


def null_lead(w):
    if w not in cache:
        c, s = w
        cands = sorted((v for k in range(s, s + 20) for v in bins.get((c, k), [])), key=lambda v: (-v['z'], v['pos']))
        cache[w] = None
        for v in cands:
            u, _ = match(v)
            if u:
                cache[w] = u
                break
    return cache[w]


rng = random.Random(20261231)
draws = []
while len(draws) < 1000:
    d = []
    while len(d) < 4:
        w = allowed[rng.randrange(len(allowed))]
        if any(w[0] == x[0] and abs(w[1] - x[1]) < 20 for x in d) or null_lead(w) is None:
            continue
        d.append(w)
    draws.append(d)
U = [null_lead(w) for d in draws for w in d]
N = len(U)
with open('null_windows.tsv', 'w') as o:
    o.write('draw\tchr\tstart_bp\trsid\tpos\tldl_beta\tldl_se\tcad_beta\tcad_se\tlog_ratio\tse_delta\n')
    for i, d in enumerate(draws):
        for w in d:
            u = null_lead(w)
            o.write('%d\t%s\t%d\t%s\t%d\t%r\t%r\t%r\t%r\t%r\t%r\n' % (
                i, w[0], w[1] * BIN + 1, u['rsid'], u['pos'], u['x'], u['sx'], u['y'], u['sy'], u['r'], u['se']))
F = sorted(u['z'] ** 2 for u in U)
print('lead F in null windows: median %.1f, 10th %.1f, 90th %.1f; lowest real lead F %.0f'
      % (F[N // 2], F[N // 10], F[9 * N // 10], min(u['z'] ** 2 for u in lead.values())))
for name, key in (('delta-method SE', 'se'), ('plain CAD test (first-order SE)', 'se1')):
    k5 = sum(p2(u['r'] / u[key]) < 0.05 for u in U)
    k125 = sum(p2(u['r'] / u[key]) < 0.0125 for u in U)
    anyd = sum(any(p2(null_lead(w)['r'] / null_lead(w)[key]) < 0.05 for w in d) for d in draws)
    print('%s: p<0.05 in %d/%d = %.2f%%; p<0.0125 in %.2f%%; draws with >=1 of 4 at p<0.05: %.1f%% (19%% expected)'
          % (name, k5, N, 100 * k5 / N, 100 * k125 / N, anyd / 10))
zz = [u['y'] / u['sy'] for u in U]
mz = sum(zz) / N
sdz = math.sqrt(sum((z - mz) ** 2 for z in zz) / (N - 1))
print('CAD z of null lead variants (sign set by LDL-raising allele): mean %.3f (SE %.3f), SD %.3f' % (mz, sdz / math.sqrt(N), sdz))
inrange = passed = 0
single = sum(L12 <= u['r'] <= L25 for u in U)
for d in draws:
    us = [null_lead(w) for w in d]
    ok = all(L12 <= u['r'] <= L25 for u in us)
    inrange += ok
    if ok and chi2sf3(qtest([u['r'] for u in us], [u['se'] for u in us])[2]) >= 0.05:
        passed += 1
print('single random ratios inside 1.2-2.5: %.1f%%' % (100 * single / N))
print('draws with all four in 1.2-2.5: %d/1000; draws passing the whole rule: %d/1000' % (inrange, passed))
print('distinct windows used: %d' % len(cache))
print('placebo: share of null lead variants with CAD |z| at least as large as the real one')
for g, u in lead.items():
    z = abs(u['y'] / u['sy'])
    k = sum(abs(t) >= z for t in zz)
    print('  %s: |z|=%.2f, empirical p=%.4g ((%d+1)/(%d+1))' % (g, z, (k + 1) / (N + 1), k, N))
