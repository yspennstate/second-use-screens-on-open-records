"""Check 6 of PRESPEC: attacks on the assumptions, around the central case (N=2000, tau=0.17, rho=0.3). Seed 8001.
Variant name is appended to the design name after '|'."""
import csv, time
import simcore as S

VARIANTS = [
    ('base', {}),
    ('ctrl_tau_half', dict(ctrl_tau_mult=0.5)),
    ('ctrl_tau_1.5x', dict(ctrl_tau_mult=1.5)),
    ('bias-0.1_controls_see_it', dict(bias=-0.1)),
    ('bias-0.1_controls_miss_it', dict(bias=-0.1, ctrl_shift=0.1)),
    ('heavy_tail_t3', dict(heavy=True)),
    ('controls_clustered', dict(ctrl_cluster=True)),
    ('sd_true_0.15', dict(sd_true=0.15)),
    ('sd_true_0.40', dict(sd_true=0.4)),
    ('sd_true_0.60', dict(sd_true=0.6)),
    ('all_se_0.03', dict(se_lo=0.03, se_hi=0.03)),
    ('all_se_0.20', dict(se_lo=0.2, se_hi=0.2)),
    ('all_true_are_benefits', dict(benefit_only=True)),
]

t0 = time.time()
store = {}
for name, kw in VARIANTS:
    S.run(2000, 2000, 8001, (0.17,), (0.3,), (0.0, 0.003, 0.03), store, tag='|' + name, **kw)
    S.write_csv('sensitivity.csv', store)
    print(name, 'done', round(time.time() - t0), flush=True)
S.run(2000, 2000, 8001, (0.05,), (0.3,), (0.003,), store, tag='|tau_0.05')
S.write_csv('sensitivity.csv', store)
print('done', round(time.time() - t0))
