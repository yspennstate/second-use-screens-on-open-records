import time
import simcore as S

for N in (500, 2000, 20000):
    store = {}
    t0 = time.process_time()
    w = 3
    S.run(N, w, 1, (0.0, 0.17), (0.3,), (0.003, 0.03), store)
    print(N, 'cpu per world-setting ms', round((time.process_time() - t0) / w / 4 * 1000, 1))
    for k, a in store.items():
        if N == 2000 and k[1] == 0.003:
            r = S.summarise(k, a)
            print(k[2], k[4], r['D'], r['TD'], r.get('mu_hat'), r.get('tau_hat'), r.get('power_0.4'))
