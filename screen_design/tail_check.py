"""Post hoc explanation (not in PRESPEC): per-test false positive rate of a plug-in calibration from m controls,
at p<0.05 and at the screen level p<0.05/2000. tau=0.17, bias 0, se log-uniform 0.03-0.2. 20,000 control sets, seed 9100."""
import random
from math import erfc, sqrt, exp, log
from statistics import NormalDist
import simcore as S

tau = 0.17
ses = [exp(log(0.03) + log(0.2 / 0.03) * (j + .5) / 12) for j in range(12)]
levels = (0.05, 0.05 / 2000)
zs = [NormalDist().inv_cdf(1 - p / 2) for p in levels]
with open('tail_check.txt', 'w') as out:
    for m in (10, 30, 100, 300):
        rng = random.Random('9100-%d' % m)
        acc = [0.0, 0.0]
        reps = 20000
        for r in range(reps):
            se = [exp(log(0.03) + log(0.2 / 0.03) * rng.random()) for _ in range(m)]
            y = [rng.gauss(0, sqrt(tau * tau + s * s)) for s in se]
            mu, t2 = S.fit_controls(y, [s * s for s in se])
            for k, z in enumerate(zs):
                t = 0.0
                for s in ses:
                    sd = sqrt(tau * tau + s * s) * sqrt(2)
                    cut = z * sqrt(s * s + t2)
                    t += 0.5 * erfc((cut + mu) / sd) + 0.5 * erfc((cut - mu) / sd)
                acc[k] += t / len(ses)
        line = 'm=%d: false positive rate %.4f at nominal 0.05 (x%.1f); %.2e at nominal %.1e (x%.1f)' % (
            m, acc[0] / reps, acc[0] / reps / levels[0], acc[1] / reps, levels[1], acc[1] / reps / levels[1])
        print(line)
        print(line, file=out)
