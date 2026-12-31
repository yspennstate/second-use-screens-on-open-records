"""High-precision central case (PRESPEC: more worlds for the central case). N=2000, tau=0.17, rho=0.3, 20,000 worlds, seed 9001."""
import time
import simcore as S

t0 = time.time()
store = {}
S.run(2000, 20000, 9001, (0.17,), (0.3,), (0.003, 0.03), store)
S.write_csv('central.csv', store)
print('done', round(time.time() - t0), 'cpu', round(time.process_time()))
