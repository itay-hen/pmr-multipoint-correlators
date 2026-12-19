"""Worked example of the manuscript: one spin, H = -h Z - Gamma X, closed walks summed order by order.

Every estimator is evaluated from its explicit cut or hop sum and compared with dense linear algebra.
"""
import itertools, json, os
import numpy as np
from scipy.linalg import expm

h, g, beta = 0.5, 1.0, 2.0
Z2 = np.diag([1.0, -1.0]); X2 = np.array([[0, 1.0], [1.0, 0]])
H = -h * Z2 - g * X2
w = lambda n: 2 * np.pi * n / beta


def dd(nodes):
    """Divided difference of exp(-beta x): corner entry of the exponential of a bidiagonal matrix."""
    n = len(nodes)
    return expm(-beta * (np.diag(np.array(nodes, complex)) + np.diag(np.ones(n - 1), 1)))[0, n - 1]


def exact(ops, freqs):
    """Time-ordered G with the last operator at time zero, from block-triangular exponentials."""
    M, tot = len(ops), 0
    for perm in itertools.permutations(range(M - 1)):
        big = np.zeros((2 * M, 2 * M), complex)
        for r in range(M):
            om = sum(freqs[j] for j in perm[r:])
            big[2*r:2*r+2, 2*r:2*r+2] = -beta * H + 1j * beta * om * np.eye(2)
            if r < M - 1:
                big[2*r+2:2*r+4, 2*r:2*r+2] = beta * ops[perm[r]]
        tot += np.trace(ops[-1] @ expm(big)[-2:, :2])
    return tot / np.trace(expm(-beta * H))


def walk(z0, q):
    s = [(-1) ** k * z0 for k in range(q + 1)]      # spin values along the walk
    return s, [-h * x for x in s]


def diag_est(s, E, freqs):
    """Explicit sum over cuts and orderings, all insertions equal to Z."""
    q, M, tot = len(s) - 1, len(freqs) + 1, 0
    for perm in itertools.permutations(range(M - 1)):
        for cuts in itertools.combinations_with_replacement(range(q + 1), M - 1):
            c = (0,) + cuts + (q,)
            nodes = []
            for r in range(M):
                om = sum(freqs[j] for j in perm[r:])
                nodes += [E[k] - 1j * om for k in range(c[r], c[r + 1] + 1)]
            tot += np.prod([s[k] for k in cuts]) * dd(nodes)
    return (-1) ** (M - 1) * s[0] * tot / dd(E)


def run(qmax=16):
    f = {"ZZ(0)": [0], "ZZ(1)": [w(1)], "ZZZ(0,0)": [0, 0], "ZZZ(1,0)": [w(1), 0], "ZZZ(1,-1)": [w(1), w(-1)]}
    num = {k: 0 for k in f}; num["XX(0)"] = 0; num["XXX(0,0)"] = 0
    Zs, rows, maxmod, m2 = 0, [], {k: 0 for k in f}, 0
    for q in range(0, qmax + 1, 2):
        for z0 in (1, -1):
            s, E = walk(z0, q)
            W = (-g) ** q * dd(E).real
            Zs += W; m2 += W * q * (q - 1)
            for k, fr in f.items():
                e = diag_est(s, E, fr); num[k] += W * e; maxmod[k] = max(maxmod[k], abs(e))
            num["XX(0)"] += W * q * (q - 1) / (beta * g ** 2)
            num["XXX(0,0)"] += W * q * (q - 1) * (q - 2) / (beta * g ** 3)
        rows.append({"qmax": q, "Z": Zs, **{k: [complex(v / Zs).real, complex(v / Zs).imag] for k, v in num.items()}})
    ex = {k: exact([Z2] * (len(fr) + 1), fr) for k, fr in f.items()}
    ex["XX(0)"] = exact([X2] * 2, [0]); ex["XXX(0,0)"] = exact([X2] * 3, [0, 0])
    return rows, {k: [v.real, v.imag] for k, v in ex.items()}, maxmod, m2 / Zs


def distinct_checks(qmax=16):
    """Eqs. (two), (three) and (twotag) with different operators and nonzero frequencies, term by term as printed."""
    val = lambda A, s: A[0] if s == 1 else A[1]
    a1, a2, a3 = (1.0, -0.3), (0.4, 0.9), (-0.7, 1.2)
    t1, t2 = (1.0, 0.5), (0.3, -0.8)                  # tagged operators diag(t) X
    w1, w2 = w(1), w(-2)
    n2 = n3 = nt = Zs = 0
    for q in range(0, qmax + 1, 2):
        for z0 in (1, -1):
            s, E = walk(z0, q); E = np.array(E, complex); D = dd(list(E)); W = (-g) ** q * D.real; Zs += W
            n2 += -W * val(a2, s[0]) * sum(val(a1, s[c]) * dd([*(E[:c+1] - 1j*w1), *E[c:]]) for c in range(q+1)) / D
            for c in range(q + 1):
                for d in range(c, q + 1):
                    for (x, y, om) in ((a1, a2, w2), (a2, a1, w1)):
                        n3 += W * val(a3, s[0]) * val(x, s[c]) * val(y, s[d]) * dd(
                            [*(E[:c+1] - 1j*(w1+w2)), *(E[c:d+1] - 1j*om), *E[d:]]) / D
            for h1 in range(1, q + 1):
                for h2 in range(1, q + 1):
                    if h1 == h2: continue
                    # node k lies between hops k and k+1; shifted if, going forward, hop h1 comes before h2
                    sh = np.array([(h1 - k - 1) % q < (h2 - k - 1) % q for k in range(q + 1)])
                    nt += W / beta * val(t1, s[h1]) * val(t2, s[h2]) / g**2 * dd(list(E - 1j*w1*sh)) / D
    out = {"two": (n2 / Zs, exact([np.diag(a1), np.diag(a2)], [w1])),
           "three": (n3 / Zs, exact([np.diag(a1), np.diag(a2), np.diag(a3)], [w1, w2])),
           "tagged": (nt / Zs, exact([np.diag(t1) @ X2, np.diag(t2) @ X2], [w1]))}
    for k, (u, v) in out.items():
        print("distinct operators,", k, u, v, abs(u - v)); assert abs(u - v) < 1e-6
    return {k: {"walks": [u.real, u.imag], "exact": [v.real, v.imag]} for k, (u, v) in out.items()}


if __name__ == "__main__":
    distinct = distinct_checks()
    rows, ex, mm, m2 = run()
    Zex = np.trace(expm(-beta * H))
    for r in rows:
        print(r["qmax"], f"{r['Z']:.8f}", *(f"{k}={v[0]:.7f}{v[1]:+.1e}i" for k, v in r.items() if k not in ("qmax", "Z")))
    print("exact", f"{Zex:.8f}", *(f"{k}={v[0]:.7f}{v[1]:+.1e}i" for k, v in ex.items()))
    print("max modulus", mm, "<n(n-1)>", m2, "bound", (beta * g) ** 2)
    # statements made by hand in the text
    for q in (0, 2, 4):
        s, E = walk(1, q)
        hold = [-dd([E[k]] + E).real / dd(E).real for k in range(q + 1)]
        e = diag_est(s, E, [0]).real
        assert abs(sum(hold) - beta) < 1e-12 and abs(e - s[0] * np.dot(s, hold)) < 1e-12
        print("holding times", q, hold, "estimator", e)
    s, E = walk(1, 2)
    print("q=2 zero field estimator (expect beta/3):", (-(dd([0]*4)) / dd([0]*3)).real * (1 - 1 + 1), beta / 3)
    assert max(abs(rows[-1][k][0] - ex[k][0]) for k in ex) < 1e-5
    json.dump({"h": h, "Gamma": g, "beta": beta, "rows": rows, "exact": ex, "Z_exact": float(Zex), "max_modulus": mm, "distinct_operators": distinct},
              open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "worked_example.json"), "w"), indent=1)
