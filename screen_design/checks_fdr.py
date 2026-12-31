"""Checks 1-3 of PRESPEC: FDR at tau=0/rho=0 with many worlds, and the placebo (global null) world. Seeds 7001, 7002."""
import time
import simcore as S

t0 = time.time()
store = {}
S.run(2000, 8000, 7001, (0.0,), (0.0,), (0.001, 0.003, 0.01, 0.03), store, two_stage=False, power=False)
S.write_csv('check_fdr_tau0.csv', store)
print('tau0 done', round(time.time() - t0), flush=True)
store = {}
S.run(2000, 4000, 7002, (0.0, 0.1, 0.17, 0.3), (0.0, 0.3, 0.6), (0.0,), store, two_stage=True, power=False)
S.write_csv('check_placebo.csv', store)
print('placebo done', round(time.time() - t0))
