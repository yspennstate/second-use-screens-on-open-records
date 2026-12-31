"""Main grid. Usage: run_grid.py N rho [rho ...]   Writes grid_N<N>_rho<..>.csv . Seed 20261231."""
import sys, time
import simcore as S

SEED = 20261231
TAUS = (0.0, 0.1, 0.14, 0.17, 0.2, 0.3)
PIS = (0.001, 0.003, 0.01, 0.03)
N = int(sys.argv[1])
rhos = tuple(float(x) for x in sys.argv[2:])
worlds = {500: 2000, 2000: 1000, 20000: 500}[N]
t0 = time.time()
store = {}
name = 'grid_N%d_rho%s.csv' % (N, '-'.join(sys.argv[2:]))
if N == 20000:
    # one tau at a time so that finished settings are saved as we go (same seeds, so same worlds)
    for tau in TAUS:
        if time.process_time() > 19 * 60:
            print('STOPPED before tau', tau)
            break
        S.run(N, worlds, SEED, (tau,), rhos, PIS, store, ms=(10, 30, 100, 300), power=True)
        S.write_csv(name, store)
        print('tau', tau, 'done', round(time.time() - t0), 's', flush=True)
else:
    S.run(N, worlds, SEED, TAUS, rhos, PIS, store)
    S.write_csv(name, store)
print('rows', len(store), 'worlds', worlds, 'seconds', round(time.time() - t0), 'cpu', round(time.process_time()))
