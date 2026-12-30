#!/usr/bin/env python3
"""
autotest_smith_2adico.py — validacion independiente del motor local 2-adico
sobre Z[phi] (smith_2adico.py) contra la SNF entera exacta de sympy de la
matriz embebida 2m x 2n (multiplicacion por a + b*phi en base (1, phi)).

Hecho: si alpha = a + b*phi tiene valoracion 2-adica v (alpha = 2^v * u,
u unidad del anillo local), como aplicacion Z_2-lineal sobre Z_2[phi] =
Z_2^2 tiene SNF entero Z_2 = diag(2^v, 2^v): cada valoracion v del perfil
sobre Z[phi] aparece con multiplicidad 2 en la SNF entera de la matriz
embebida.

Uso: python3 -B autotest_smith_2adico.py   (requiere sympy; ~10 s)
"""

import random
from collections import Counter

import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

from smith_2adico import perfil_local_2adico


def v2(x):
    x = abs(int(x))
    assert x != 0
    v = 0
    while x % 2 == 0:
        x //= 2
        v += 1
    return v


def rango_q_aprox(Aa, Ab, m, n, p=1000003, r=8):
    """Rango sobre Q[phi] via reduccion phi -> 8 mod 1000003."""
    base = {}
    for i in range(m):
        rr = {}
        for j in range(n):
            a = int(Aa[i, j])
            b = int(Ab[i, j])
            val = (a + b * r) % p
            if val:
                rr[j] = val
        while rr:
            c = min(rr)
            b0 = base.get(c)
            if b0 is None:
                inv = pow(rr[c], p - 2, p)
                base[c] = {cc: (vv * inv) % p for cc, vv in rr.items()}
                break
            f = rr[c]
            for cc, bv in b0.items():
                nv = (rr.get(cc, 0) - f * bv) % p
                if nv:
                    rr[cc] = nv
                elif cc in rr:
                    del rr[cc]
    return len(base)


def caso(seed, m, n, rng=7):
    rnd = random.Random(seed)
    A = [[(rnd.randint(-rng, rng), rnd.randint(-rng, rng))
          for _ in range(n)] for _ in range(m)]
    Aa = np.array([[x[0] for x in row] for row in A], dtype=np.int64)
    Ab = np.array([[x[1] for x in row] for row in A], dtype=np.int64)
    rq = rango_q_aprox(Aa, Ab, m, n)
    res = perfil_local_2adico(Aa, Ab, K=8, rankQ=rq)
    assert res["residual_ge_K"] == 0, (seed, m, n, res)
    co = Counter()
    for v, c in res["counts"].items():
        if int(c):
            co[int(v)] += int(c)
    # matriz entera embebida 2m x 2n
    M = [[0] * (2 * n) for _ in range(2 * m)]
    for i in range(m):
        for j in range(n):
            a = int(Aa[i, j])
            b = int(Ab[i, j])
            E = [[a, b], [b, a + b]]
            for r0 in range(2):
                for c0 in range(2):
                    M[2 * i + r0][2 * j + c0] = E[r0][c0]
    S = smith_normal_form(Matrix(M), domain=ZZ)
    vals = [v2(S[i, i]) for i in range(min(2 * m, 2 * n)) if S[i, i] != 0]
    ce = Counter(vals)
    exp = Counter()
    for k, v in co.items():
        exp[k] += 2 * v
    assert ce == exp, (seed, m, n, dict(ce), dict(co))


def main():
    print("autotest_smith_2adico.py — Z[phi] local 2-adico vs SNF entera exacta")
    ok = 0
    tot = 0
    for seed in range(25):
        for m, n in ((4, 5), (5, 4), (6, 6), (3, 6), (5, 5)):
            tot += 1
            caso(seed, m, n)
            ok += 1
    print("  %d/%d matrices aleatorias (entradas en [-7,7]^2): perfil 2-adico"
          " sobre Z[phi] = SNF entera embebida / 2 (cada valoracion dos veces)"
          % (ok, tot))
    print("TODO OK: autotest_smith_2adico.py")


if __name__ == "__main__":
    main()
