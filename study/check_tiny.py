"""Two post hoc sub-ULP interval proofs for the represented PV spline.

Usage: python study/check_tiny.py RESULTS > RESULTS/tiny.json
Place next to check_faces.py. Requires the 45 primary files and prior
verification of their represented feature rows via study/independent.py.
Solves four small rational systems per query. The supplied basis indices
are proof data, not tolerances. Every inequality is checked independently
of the numerical search that identified the basis rows.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from check_faces import dot, dyad, exact, product

MODEL = 'solar_1_hinge_spline'
COMMON = [645, 1512, 1535, 1615, 2010, 2472, 3269, 4219]
BASE = COMMON + [13, 59, 241, 1642, 1703, 1905]
COUNTER = COMMON + [13, 16, 203, 492, 620]
EPS, LAM = F(1, 20), F(.001)


def verify(root):
    queries = json.loads((root/'windows'/f'{MODEL}.json').read_text())
    with np.load(root/'audits'/f'{MODEL}.npz', allow_pickle=False) as data:
        P, Q, b, y, a = [data[key] for key in ('P', 'Q', 'b', 'y', 'a')]
    n, p = P.shape
    assert (n, p, len(Q)) == (384, 13, 863)
    Pi, Qi = dyad(P), dyad(Q)
    beta = list(map(F, b))
    r = [v-F(u) for v, u in zip(product(Qi, beta), a, strict=True)]
    def ridge(u):
        e = [v-F(t) for v, t in zip(product(Pi, u), y, strict=True)]
        return dot(e, e)/n + LAM*dot(u, u)
    cap = F(101, 100)*ridge(beta)

    B = np.vstack((P, -P, Q, -Q))
    A = np.vstack((np.c_[B, np.zeros(len(B))], np.c_[Q, -np.ones(len(Q))],
                   np.c_[-Q, -np.ones(len(Q))]))
    Ai = dyad(A)
    rhs = [EPS]*len(B) + [-v for v in r] + r

    def slopes(x):
        return [b0+d for b0, d in zip(beta, x[:-1], strict=True)]

    def linear(x):
        return x[-1] >= 0 and all(v <= u for v, u in zip(product(Ai, x), rhs, strict=True))

    def vertex(ids, c=None):
        rows = [list(map(F, A[j])) for j in ids]
        h = [rhs[j] for j in ids]
        if c is not None:
            # Counterexample to a negative slope requires c'(beta+d) >= 0.
            rows.append([-v for v in c]+[F(0)])
            h.append(dot(c, beta))
        x = exact(rows, h)
        mu = exact(list(zip(*rows)), [F(0)]*p+[F(-1)])
        assert linear(x) and min(mu) > 0 and x[-1] == -dot(h, mu)
        return x

    base = vertex(BASE)
    assert ridge(slopes(base)) > cap  # only a lower bound on feasibility
    result = []
    for j, step in [(5, .10), (6, .25)]:
        q = queries[j]
        assert q['feature'] == 'ambient_degC' and q['anchor_type'] == 'low'
        assert q['supported'] and q['anchor_id'] == 574 and q['h'] == step
        c = [(F(v)-F(u))/F(step) for u, v in zip(q['phi0'], q['phi1'], strict=True)]
        assert len(c) == p
        loss = vertex(COUNTER, c)
        assert dot(c, slopes(loss)) == 0 and ridge(slopes(loss)) <= cap
        mix = [(u+3*v)/4 for u, v in zip(base, loss, strict=True)]
        assert linear(mix) and ridge(slopes(mix)) <= cap and dot(c, slopes(mix)) < 0
        lower = loss[-1]-mix[-1]
        upper = loss[-1]-base[-1]
        assert F('1.62e-18') < lower == upper/4 < upper < F('6.49e-18')
        # Check that no representable binary64 tolerance lies in the outer interval.
        nearest = float(base[-1])
        below = nearest if F(nearest)<base[-1] else np.nextafter(nearest, -np.inf)
        above = np.nextafter(below, np.inf)
        assert F(below) < base[-1] < loss[-1] < F(above)
        result.append(dict(query=j, step=step, sign=-1, feature=q['feature'],
                           f_lower=str(base[-1]), f_upper=str(mix[-1]),
                           loss_exact=str(loss[-1]), width_lower=str(lower),
                           width_upper=str(upper), binary64_in_interval=False,
                           lower_decimal=float(lower), upper_decimal=float(upper)))
    return dict(model=MODEL, queries=result, base_basis=BASE, loss_basis_before_sign=COUNTER)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions to verify exact rational certificates')
    print(json.dumps(verify(Path(sys.argv[1])), indent=2))
