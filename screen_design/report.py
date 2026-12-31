"""Builds TABLES.md from the CSV files (no new simulation)."""
import csv

out = open('TABLES.md', 'w')


def say(s=''):
    print(s, file=out)


def load(*paths):
    d = {}
    for p in paths:
        for r in csv.DictReader(open(p)):
            d[(int(r['N']), float(r['pi']), float(r['tau']), float(r['rho']), r['design'])] = r
    return d


G = load('grid_N500_rho0-0.3-0.6.csv', 'grid_N2000_rho0-0.3-0.6.csv', 'grid_N20000_rho0.csv', 'grid_N20000_rho0.3.csv',
         'grid_N20000_rho0.6.csv')
C0 = load('check_fdr_tau0.csv')
PL = load('check_placebo.csv')
SE = load('sensitivity.csv')
say('# Tables (built by report.py from the CSV files)')
say('Central case: N=2,000, pi=0.3%, tau=0.17, rho=0.3, bias 0. TD = true discoveries per screen (mean over worlds).')


def f(x, n=3):
    if x == '' or x is None:
        return '-'
    x = float(x)
    if x == 0:
        return '0'
    if abs(x) >= 100:
        return '%.0f' % x
    if abs(x) >= 10:
        return '%.1f' % x
    return ('%.' + str(n) + 'f') % x


DES = ['a_raw', 'b_bonferroni', 'b_holm', 'c_BH', 'd_z_efron', 'd_bulk', 'e_m10', 'e_m30', 'e_m100', 'e_m300', 'e_m30_bonf',
       'e_m100_bonf', 'e_fixed0.17', 'oracle', 'oracle_bonf', 'f_shared', 'f_half', 'f_fresh', 'f_shared_nominal', 'f_fresh_nominal',
       'fcal_shared', 'fcal_half', 'fcal_fresh', 'fcal_shared_nominal', 'fcal_fresh_nominal']
HEAD = '| design | discoveries | TD (95% MC) | TD 2.5-97.5 pct | false | FDR | PPV | P(>=1 true) | power 0.1 / 0.2 / 0.4 |'
RULE = '|' + '---|' * 9


def row(r, name):
    td, se = float(r['TD']), float(r['TD_se'])
    pw = ' / '.join(f(r['power_%s' % e], 3) for e in ('0.1', '0.2', '0.4')) if r['power_0.1'] != '' else '-'
    return '| %s | %s | %s (%s-%s) | %s-%s | %s | %s | %s | %s | %s |' % (
        name, f(r['D']), f(td), f(max(0, td - 1.96 * se)), f(td + 1.96 * se), f(r['TD_p2.5'], 0), f(r['TD_p97.5'], 0), f(r['FD']),
        f(r['FDR']), f(r['PPV']), f(r['P_anyTD']), pw)


def table(title, rows):
    say()
    say('## ' + title)
    say(HEAD)
    say(RULE)
    for r in rows:
        say(r)


table('T1. All designs, central case', [row(G[(2000, .003, .17, .3, d)], d) for d in DES])
table('T1b. All designs, central but pi=3%', [row(G[(2000, .03, .17, .3, d)], d) for d in DES])

KEY = ['c_BH', 'd_bulk', 'e_m30', 'e_m100', 'oracle', 'f_shared', 'f_fresh', 'fcal_fresh']


def sweep(title, label, values, keyf, designs=KEY):
    say()
    say('## ' + title)
    say('cells: TD / false / PPV')
    say('| %s | %s |' % (label, ' | '.join(designs)))
    say('|' + '---|' * (len(designs) + 1))
    for v in values:
        cells = []
        for d in designs:
            r = G[keyf(v, d)]
            cells.append('%s / %s / %s' % (f(r['TD']), f(r['FD']), f(r['PPV'], 2)))
        say('| %s | %s |' % (v, ' | '.join(cells)))


sweep('T2. tau (N=2,000, pi=0.3%, rho=0.3)', 'tau', (0.0, 0.1, 0.14, 0.17, 0.2, 0.3), lambda v, d: (2000, .003, v, .3, d))
sweep('T3. rho (N=2,000, pi=0.3%, tau=0.17)', 'rho', (0.0, 0.3, 0.6), lambda v, d: (2000, .003, .17, v, d))
sweep('T4. pi (N=2,000, tau=0.17, rho=0.3)', 'pi', (0.001, 0.003, 0.01, 0.03), lambda v, d: (2000, v, .17, .3, d))
sweep('T5. N (pi=0.3%, tau=0.17, rho=0.3)', 'N', (500, 2000, 20000), lambda v, d: (v, .003, .17, .3, d))

say()
say('## T6. Number of negative controls (N=2,000, tau=0.17, rho=0.3)')
say('| m | pi | TD | TD / oracle | false | FDR | PPV | mean tau_hat | top-20 true (calibrated ranking) |')
say('|' + '---|' * 9)
for pi in (.003, .03):
    o = float(G[(2000, pi, .17, .3, 'oracle')]['TD'])
    for m, d in ((0, 'c_BH'), (10, 'e_m10'), (30, 'e_m30'), (100, 'e_m100'), (300, 'e_m300'), ('oracle', 'oracle')):
        r = G[(2000, pi, .17, .3, d)]
        say('| %s | %g | %s | %s | %s | %s | %s | %s | %s |' % (m, pi, f(r['TD']), f(float(r['TD']) / o, 2), f(r['FD']), f(r['FDR']), f(r['PPV']),
                                                        f(r['tau_hat']), f(r['top20_TD'])))
say()
say('Global null (placebo world, pi=0, tau=0.17, rho=0.3, 4,000 worlds): share of worlds with any discovery')
say('| design | ' + ' | '.join('tau=%g' % t for t in (0, .1, .17, .3)) + ' |')
say('|---|---|---|---|---|')
for d in ['c_BH', 'b_bonferroni', 'd_z_efron', 'd_bulk', 'e_m10', 'e_m30', 'e_m100', 'e_m300', 'oracle', 'f_shared', 'f_fresh',
          'fcal_shared', 'fcal_fresh']:
    say('| %s | %s |' % (d, ' | '.join('%.3f' % float(PL[(2000, 0.0, t, .3, d)]['P_anyD']) for t in (0.0, .1, .17, .3))))
say()
say('## T7. FDR check at tau=0, rho=0 (N=2,000, 8,000 worlds)')
say('| pi | c_BH FDR (se) | d_bulk | e_m10 | e_m30 | e_m100 | e_m300 |')
say('|---|---|---|---|---|---|---|')
for pi in (.001, .003, .01, .03):
    r = C0[(2000, pi, 0.0, 0.0, 'c_BH')]
    say('| %g | %.4f (%.4f) | %s |' % (pi, float(r['FDR']), float(r['FDR_se']), ' | '.join(
        '%.4f' % float(C0[(2000, pi, 0.0, 0.0, d)]['FDR']) for d in ('d_bulk', 'e_m10', 'e_m30', 'e_m100', 'e_m300'))))

say()
say('## T8. R5 gate: FDR over every N=2,000 setting with tau in {0.14, 0.17, 0.2} (36 settings: 4 pi x 3 rho x 3 tau)')
say('| design | max FDR | mean FDR | settings above 7.5% | central TD | central PPV |')
say('|---|---|---|---|---|---|')
for d in DES:
    v = [float(G[(2000, p, t, r, d)]['FDR']) for p in (.001, .003, .01, .03) for t in (.14, .17, .2) for r in (0.0, .3, .6)]
    c = G[(2000, .003, .17, .3, d)]
    say('| %s | %.3f | %.3f | %d | %s | %s |' % (d, max(v), sum(v) / len(v), sum(x > .075 for x in v), f(c['TD']), f(c['PPV'])))
say()
say('Same gate at N=500 and N=20,000 (max FDR over the same 36 settings)')
say('| design | N=500 | N=20,000 |')
say('|---|---|---|')
for d in DES:
    say('| %s | %s |' % (d, ' | '.join('%.3f' % max(float(G[(n, p, t, r, d)]['FDR']) for p in (.001, .003, .01, .03) for t in (.14, .17, .2)
                                                        for r in (0.0, .3, .6)) for n in (500, 20000))))

say()
say('## T9. Second uses = benefits only (N=2,000, pi=0.3%, tau=0.17, rho=0.3)')
say('| design | TD, both directions | of which benefit | TD when every true effect is a benefit | its PPV |')
say('|---|---|---|---|---|')
for d in ['a_raw', 'c_BH', 'd_bulk', 'e_m30', 'e_m100', 'oracle', 'f_shared', 'f_fresh', 'fcal_fresh']:
    r = G[(2000, .003, .17, .3, d)]
    b = SE.get((2000, .003, .17, .3, d + '|all_true_are_benefits'))
    say('| %s | %s | %s | %s | %s |' % (d, f(r['TD']), f(r['TD_benefit']), f(b['TD']), f(b['PPV'])))

say()
say('## T10. Top 20 by rank (no error control): mean true ones among 20, and P(at least one)')
say('| N | pi | tau | raw | calibrated m=30 | oracle |')
say('|---|---|---|---|---|---|')
for N, pi, tau in ((2000, .003, 0.0), (2000, .003, .17), (2000, .01, .17), (2000, .03, .17), (500, .003, .17), (20000, .003, .17)):
    cells = []
    for d in ('c_BH', 'e_m30', 'oracle'):
        r = G[(N, pi, tau, .3, d)]
        cells.append('%s (%s)' % (f(r['top20_TD']), f(r['P_top20_any'])))
    say('| %d | %g | %g | %s |' % (N, pi, tau, ' | '.join(cells)))

VN = ['base', 'ctrl_tau_half', 'ctrl_tau_1.5x', 'bias-0.1_controls_see_it', 'bias-0.1_controls_miss_it', 'heavy_tail_t3',
      'controls_clustered', 'sd_true_0.15', 'sd_true_0.40', 'sd_true_0.60', 'all_se_0.03', 'all_se_0.20', 'all_true_are_benefits']
for pi in (.003, .03):
    say()
    say('## T11. Attacks on assumptions, pi=%g (N=2,000, tau=0.17, rho=0.3, 2,000 worlds). cells: TD / false / FDR' % pi)
    ds = ['c_BH', 'd_bulk', 'e_m30', 'e_m100', 'oracle', 'f_fresh', 'fcal_fresh']
    say('| variant | ' + ' | '.join(ds) + ' |')
    say('|' + '---|' * (len(ds) + 1))
    for v in VN:
        say('| %s | %s |' % (v, ' | '.join('%s / %s / %s' % tuple(f(SE[(2000, pi, .17, .3, d + '|' + v)][k]) for k in ('TD', 'FD', 'FDR'))
                                          for d in ds)))
say()
say('## T12. Attacks, global null (pi=0): share of worlds with any discovery')
ds = ['c_BH', 'd_bulk', 'e_m30', 'e_m100', 'e_m300', 'oracle', 'f_fresh', 'fcal_fresh']
say('| variant | ' + ' | '.join(ds) + ' |')
say('|' + '---|' * (len(ds) + 1))
for v in VN[:-1]:
    say('| %s | %s |' % (v, ' | '.join('%.3f' % float(SE[(2000, 0.0, .17, .3, d + '|' + v)]['P_anyD']) for d in ds)))
say()
say('## T13. tau=0.05 (pi=0.3%), for how low systematic error must be')
table_rows = [row(SE[(2000, .003, .05, .3, d + '|tau_0.05')], d) for d in ('c_BH', 'd_bulk', 'e_m30', 'e_m100', 'oracle', 'f_fresh')]
say(HEAD)
say(RULE)
for r in table_rows:
    say(r)

say()
say('## T14. Power at the central case by design (effect size on the log scale)')
say('| design | 0.1 | 0.2 | 0.4 |')
say('|---|---|---|---|')
for d in DES:
    r = G[(2000, .003, .17, .3, d)]
    if r['power_0.1'] != '':
        say('| %s | %.4f | %.4f | %.4f |' % (d, *(float(r['power_%s' % e]) for e in ('0.1', '0.2', '0.4'))))
from math import exp, sqrt
from statistics import NormalDist

CE = load('central.csv')
say()
say('## T0. Central case, high precision (20,000 worlds, seed 9001). These are the headline numbers.')
say('| pi | design | discoveries | TD (95% MC) | of which benefit | false | FDR (se) | PPV (95% MC) | P(>=1 true) | top-20 true |')
say('|' + '---|' * 10)
for pi in (.003, .03):
    for d in ('c_BH', 'f_shared', 'f_fresh', 'd_bulk', 'e_m30', 'e_m100', 'e_m300', 'oracle', 'fcal_shared', 'fcal_half', 'fcal_fresh'):
        r = CE[(2000, pi, .17, .3, d)]
        td, se = float(r['TD']), float(r['TD_se'])
        ppv, pse = float(r['PPV']), float(r['PPV_se'])
        say('| %g | %s | %s | %s (%s-%s) | %s | %s | %.3f (%.4f) | %.3f (%.3f-%.3f) | %s | %s |' % (
            pi, d, f(r['D']), f(td), f(td - 1.96 * se), f(td + 1.96 * se), f(r['TD_benefit']), f(r['FD']), float(r['FDR']),
            float(r['FDR_se']), ppv, ppv - 1.96 * pse, ppv + 1.96 * pse, f(r['P_anyTD']), f(r['top20_TD'])))
say()
say('## T15. What the Bonferroni-level threshold means (N=2,000, tau=0.17): smallest estimate that can be declared')
nd = NormalDist()
z1 = nd.inv_cdf(1 - .05 / (2 * 2000))
say('two-sided p = 0.05/2000 is |z| = %.2f' % z1)
for s in (0.03, 0.1, 0.2):
    y = z1 * sqrt(0.17 ** 2 + s ** 2)
    say('se %.2f: |log ratio| >= %.2f, i.e. ratio <= %.2f or >= %.2f' % (s, y, exp(-y), exp(y)))
say('expected true candidates per screen at pi=0.3%%: %g of 2,000 (%g of them benefits under the symmetric effect distribution)'
    % (2000 * .003, 2000 * .003 / 2))
say()
say('## T16. Wider screen with a lower prior (tau=0.17, rho=0.3): TD / false / PPV')
say('| N, pi | d_bulk | e_m300 | oracle | fcal_fresh |')
say('|---|---|---|---|---|')
for N, pi in ((2000, .003), (20000, .003), (20000, .001), (20000, .01)):
    say('| %d, %g | %s |' % (N, pi, ' | '.join('%s / %s / %s' % (f(G[(N, pi, .17, .3, d)]['TD']), f(G[(N, pi, .17, .3, d)]['FD']),
                                                               f(G[(N, pi, .17, .3, d)]['PPV'], 2))
                                                for d in ('d_bulk', 'e_m300', 'oracle', 'fcal_fresh'))))
out.close()
print('ok')
