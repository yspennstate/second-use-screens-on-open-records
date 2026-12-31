"""Tables: denominators and deaths (always); medicine use, deaths after use and power by class (if RXQ files exist).
Never compares users with non-users on an outcome: power uses only all deaths per stratum and the share of users."""
import csv, math, os
from collections import defaultdict
from common import *

ALPHA, ZPOW = 0.05, 0.8416212335729143
BIAS = (0.14, 0.20)
UNKNOWN_NAMES = {'', '55555', '77777', '99999'}


def zcrit(alpha):
    lo, hi = 0.0, 10.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if math.erfc(mid / math.sqrt(2)) > alpha else (lo, mid)
    return lo


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('wrote', name, len(rows), 'rows')


def cells(people, idx):
    """(band, sex) -> indexes, including the 'all' margins."""
    out = {(b, s): [] for b in ['all'] + BANDS for s in ['all', 'male', 'female']}
    for i in idx:
        p = people[i]
        for b in ('all', p['band']):
            for s in ('all', p['sex']):
                out[(b, s)].append(i)
    return out


def pick(cols, *names):
    for n in names:
        if n in cols:
            return n
    return None


# ---------------- denominators ----------------
data, present = {}, []
for cycle, demo, rx, mort in CYCLES:
    people, nall = load_demo(cycle, demo, mort)
    data[cycle] = people
    print(cycle, 'DEMO rows', nall, 'adults', len(people), 'linked', sum(p['linked'] for p in people),
          'deaths', sum(p['dead'] for p in people if p['linked']))
    if os.path.exists(rxpath(rx)):
        present.append(cycle)
print('cycles with a medicine file:', present)

rows = []
for cycle, *_ in CYCLES:
    c = cells(data[cycle], range(len(data[cycle])))
    for (b, s), idx in c.items():
        ps = [data[cycle][i] for i in idx]
        linked = [p for p in ps if p['linked']]
        has = cycle in LINKED
        rows.append([cycle, b, s, len(ps), len(linked) if has else '', sum(p['dead'] for p in linked) if has else '',
                     round(sum(p['months'] for p in linked) / 12) if has else ''])
write('sample_sizes.csv', ['cycle', 'age_band', 'sex', 'adults_in_demo', 'adults_linked', 'deaths', 'person_years'], rows)

# ---------------- generic power grid by number of users ----------------
pool = [p for c in LINKED for p in data[c] if p['linked']]
N_s, D_s = defaultdict(int), defaultdict(int)
for p in pool:
    k = (p['cycle'], p['band'], p['sex'])
    N_s[k] += 1
    D_s[k] += p['dead']
NT, DT = len(pool), sum(D_s.values())
print('linked adults', NT, 'deaths', DT)


def mdhr(se, alpha, b, mode):
    z = zcrit(alpha) + ZPOW
    if mode == 'shift':
        return math.exp(b + z * se)
    return math.exp(z * math.sqrt(se * se + b * b))


def info(n_by_stratum):
    return sum(D_s[k] * (n / N_s[k]) * (1 - n / N_s[k]) for k, n in n_by_stratum.items())


grid = []
for n in (300, 500, 1000, 2000, 5000, 10000, 20000):
    for profile, share in (('users_spread_like_all_adults', {k: n * N_s[k] / NT for k in N_s}),
                           ('users_spread_like_deaths', {k: n * D_s[k] / DT for k in N_s})):
        if any(share[k] > 0.95 * N_s[k] for k in N_s):
            continue
        se = 1 / math.sqrt(info(share))
        for label, b, mode in [('none', 0, 'shift'), ('shift', 0.14, 'shift'), ('shift', 0.20, 'shift'),
                               ('random', 0.14, 'random'), ('random', 0.20, 'random')]:
            h = mdhr(se, ALPHA, b, mode)
            grid.append([n, profile, label, b, round(se, 4), round(h, 3), round(1 / h, 3)])
write('power_grid_by_users.csv', ['users', 'age_profile', 'bias_model', 'bias', 'se_loghr', 'min_hr_above_1', 'max_hr_below_1'], grid)

if not present:
    print('NO MEDICINE FILES: class tables not produced.')
    raise SystemExit(0)

# ---------------- medicine files ----------------
drugpath = [f for f in sorted(os.listdir(os.path.join(NH, 'Questionnaire'))) if f.endswith('RXQ_DRUG.xpt.gz')]
if not drugpath:
    print('RXQ_DRUG NOT PRESENT: class tables not produced.')
    raise SystemExit(0)
dcols, drows = read_xpt(os.path.join(NH, 'Questionnaire', drugpath[-1]))
print('drug file', drugpath[-1], len(drows), 'rows; columns', dcols)
byid, byname = {}, {}
for r in drows:
    cats = set()
    for k in range(1, 5):
        a, b = r.get('RXDDCN%dA' % k, ''), r.get('RXDDCN%dB' % k, '')
        if a:
            cats.add(('group', a.upper()))
            cats.add(('class', (a + ' > ' + b if b else a).upper()))
    byid[r['RXDDRGID']] = frozenset(cats)
    byname[r['RXDDRUG'].upper()] = frozenset(cats)

flow = []
for cycle, demo, rx, mort in CYCLES:
    if cycle not in present:
        continue
    cols, rrows = read_xpt(rxpath(rx))
    use = pick(cols, 'RXDUSE', 'RXD030', 'RXQ033')
    gid = pick(cols, 'RXDDRGID', 'RXD240B')
    name = pick(cols, 'RXDDRUG', 'RXD240B')
    print(cycle, rx, 'rows', len(rrows), 'columns', cols, '| use', use, 'id', gid, 'name', name)
    if use is None:
        raise SystemExit('no use variable in ' + rx)
    status, cats, anyunk, unmatched = {}, defaultdict(set), set(), defaultdict(int)
    for r in rrows:
        s = int(r['SEQN'])
        u = r[use]
        status[s] = int(u) if u is not None else None
        nm = (r.get(name) or '').upper() if name else ''
        if status[s] == 1 and name:
            if nm in UNKNOWN_NAMES:
                anyunk.add(s)
                continue
            hit = byid.get(r.get(gid)) if gid else None
            if hit is None:
                hit = byname.get(nm)
            if not hit:
                unmatched[nm] += 1
                anyunk.add(s)
                continue
            cats[s] |= hit
    n_unknown = n_noclass = n_part = 0
    for p in data[cycle]:
        st = status.get(p['seqn'])
        p['use'] = st if st in (1, 2) else None
        p['cats'] = cats.get(p['seqn'], set())
        p['has_names'] = name is not None
        if p['use'] is None:
            n_unknown += 1
        elif p['use'] == 1:
            p['cats'] = p['cats'] | {('any', 'ANY PRESCRIPTION MEDICINE')}
            if p['seqn'] in anyunk:
                n_part += 1
                n_noclass += p['seqn'] not in cats
    flow.append([cycle, len(data[cycle]), n_unknown, sum(p['use'] == 1 for p in data[cycle]), n_part, n_noclass,
                 sum(unmatched.values()), name is not None])
    if unmatched:
        print('  unmatched drug names (records):', sorted(unmatched.items(), key=lambda x: -x[1])[:10])
write('flow.csv', ['cycle', 'adults', 'use_status_unknown_dropped', 'users_any', 'users_with_unclassified_drug',
                   'users_with_no_class_at_all', 'unmatched_records', 'file_has_drug_names'], flow)

named = [c for c in present if any(p['has_names'] for p in data[c])]
pooled_cycles = [c for c in LINKED if c in named]
print('cycles with drug names:', named, '| pooled:', pooled_cycles)
allcats = sorted(set().union(*(p['cats'] for c in present for p in data[c])))

use_rows = []


def use_table(label, people, wkey, cats_to_do):
    des = Design(people, wkey)
    valid = [i for i, p in enumerate(people) if p['use'] is not None]
    members = defaultdict(set)
    for i in valid:
        for c in people[i]['cats']:
            members[c].add(i)
    for (b, s), idx in cells(people, valid).items():
        dom, inside = des.domain(idx), set(idx)
        for c in cats_to_do:
            u = members.get(c, set()) & inside
            prop, se, lo, hi = des.share(dom, u)
            flag = int(len(u) < 30 or prop == 0 or se / prop > 0.30)
            use_rows.append([label, c[0], c[1], b, s, len(idx), len(u), round(100 * prop, 3), round(100 * se, 3),
                             '' if lo is None else round(100 * lo, 3), '' if hi is None else round(100 * hi, 3), flag])
    print('use table', label, 'design df', des.df, 'single-PSU strata', des.lonely)


for c in present:
    use_table(c, data[c], 'w', allcats if c in named else [('any', 'ANY PRESCRIPTION MEDICINE')])
use_table('pooled_%s_to_%s' % (pooled_cycles[0][:4], pooled_cycles[-1][-4:]),
          [p for c in pooled_cycles for p in data[c]], 'wpool', allcats)
if len(pooled_cycles) != 10:
    print('WARNING: pooled weights assume all ten cycles; present:', len(pooled_cycles))
write('use_by_class.csv', ['cycle', 'level', 'name', 'age_band', 'sex', 'n_adults_valid', 'n_users', 'share_pct_weighted',
                           'se_pct', 'ci_low', 'ci_high', 'unreliable'], use_rows)

# ---------------- deaths after use ----------------
pool = [p for c in pooled_cycles for p in data[c] if p['linked'] and p['use'] is not None]
members = defaultdict(list)
for p in pool:
    for c in p['cats']:
        members[c].append(p)
death_rows = []
for c in allcats:
    ps = members.get(c, [])
    for cyc in ['pooled'] + pooled_cycles:
        sub = [p for p in ps if cyc in ('pooled', p['cycle'])]
        death_rows.append([c[0], c[1], cyc, 'all', 'all', len(sub), sum(p['dead'] for p in sub),
                           round(sum(p['months'] for p in sub) / 12)])
    for b in BANDS:
        for s in ('male', 'female'):
            sub = [p for p in ps if p['band'] == b and p['sex'] == s]
            death_rows.append([c[0], c[1], 'pooled', b, s, len(sub), sum(p['dead'] for p in sub),
                               round(sum(p['months'] for p in sub) / 12)])
write('deaths_by_class.csv', ['level', 'name', 'cycle', 'age_band', 'sex', 'users_linked', 'deaths', 'person_years'], death_rows)

# ---------------- power ----------------
N_s, D_s = defaultdict(int), defaultdict(int)
for p in pool:
    k = (p['cycle'], p['band'], p['sex'])
    N_s[k] += 1
    D_s[k] += p['dead']
print('power analysis set: adults', len(pool), 'deaths', sum(D_s.values()), 'strata', len(N_s))
big = [c for c in allcats if len(members.get(c, [])) >= 300]
K = sum(c[0] != 'any' for c in big)
print('rows with >=300 users (classes + groups): K =', K, 'Bonferroni alpha', ALPHA / K)
power, strata_rows = [], []
for c in big:
    ps = members[c]
    n_s = defaultdict(int)
    for p in ps:
        n_s[(p['cycle'], p['band'], p['sex'])] += 1
    strata_rows += [[c[0], c[1], *k, n] for k, n in sorted(n_s.items())]
    se = 1 / math.sqrt(info(n_s))
    w = [p['wpool'] for p in ps]
    deff = len(w) * sum(x * x for x in w) / sum(w) ** 2
    row = [c[0], c[1], len(ps), sum(p['dead'] for p in ps), round(se, 4), round(deff, 2)]
    for alpha in (ALPHA, ALPHA / K):
        for scale in (1.0, math.sqrt(deff)):
            for b, mode in [(0, 'shift'), (0.14, 'shift'), (0.20, 'shift'), (0.14, 'random'), (0.20, 'random')]:
                row.append(round(mdhr(se * scale, alpha, b, mode), 3))
    power.append(row)
head = ['level', 'name', 'users_linked', 'deaths_among_users', 'se_loghr', 'weight_design_effect']
for a in ('a05', 'bonf'):
    for wt in ('unweighted', 'weighted'):
        head += ['%s_%s_%s' % (a, wt, m) for m in ('nobias', 'shift14', 'shift20', 'random14', 'random20')]
power.sort(key=lambda r: (r[0], -r[2]))
write('power_table.csv', head, power)
write('users_by_stratum.csv', ['level', 'name', 'cycle', 'age_band', 'sex', 'users'], strata_rows)
print('values are HR above 1; the HR below 1 is 1 / value')
