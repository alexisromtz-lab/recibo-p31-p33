#!/usr/bin/env python3
"""
geometria_pi.py — origen geometrico de la caida pi (5-adica) en 600 vs 120.

Sobre los testigos sellados de cruce_puentes v1.1.0 (corte t = 1/2):
  S  = pi * w    (30 aristas VF, 12 vertices de corte; w(c_u) = -2 V_u + phi V_0)
  S' = pi * w'   (57 aristas viejas, 21 vertices viejos de 119)

se calcula:
  [1] Grupo de simetria H_4 (orden 14400) generado por las 120 reflexiones
      en las raices (= vertices de la 600-celda).  Estabilizadores:
      Stab(V_0) = H_3 (orden 120, A_5 x C_2) en la 600;
      Stab(W_0) = S_4 (orden 24, tetraedrico) en la 120.
  [2] Testigos exactos S = pi w, S' = pi w' recomputados desde cero.
  [3] Accion de H_3 sobre los testigos (equivarianza exacta en Z[phi] de
      w; accion sobre la clase [w'] en T_base) y sobre sus soportes.
  [4] Geometria de los soportes: orbitas de H_3, estabilizador del soporte
      de w', distancias, subgrafo inducido y configuracion.
  [5] Contraste 120: S_4 tetraedrico (sin orden 5), sin torsion pi
      (rank mod 5 = rank_Q = 1200 y 1206), y figura de vertice tetraedrica
      (4 vertices, 6 aristas VF) frente a la icosaedrica de la 600
      (12 vertices, 30 aristas VF, 24 elementos de orden 5 en H_3).

Python puro (int), cero floats, cero red, stdlib.  Sin numpy.
Salida JSON en resultados/geometria_pi.json.
"""

import json
import os
from collections import Counter, deque
from itertools import combinations

from comun import (construir_par, truncar_aureo, z_add, z_sub, z_mul, z_neg,
                   ZERO, ONE, PHI, z_d2, rango_mod_phi)

P = 5
R5 = 3
PI = (-3, 1)          # phi - 3


# ---------------------------------------------------------------------------
# [1] Grupo H_4 como permutaciones de los 120 vertices de la 600-celda
# ---------------------------------------------------------------------------
def inner(x, y):
    s = ZERO
    for k in range(4):
        s = z_add(s, z_mul(x[k], y[k]))
    return s


def div_2phi2(z):
    """Divide por 2*phi^2 = (2, 2): (a+b phi)*(2 - phi)/2."""
    a, b = z
    assert (2 * a - b) % 2 == 0 and (b - a) % 2 == 0, z
    return ((2 * a - b) // 2, (b - a) // 2)


def compose(p, q):
    """p o q (aplica q y luego p)."""
    return tuple(p[q[i]] for i in range(len(p)))


def construir_h4(V6):
    Vdict = {v: i for i, v in enumerate(V6)}
    n = len(V6)
    perms = []
    for v in V6:
        p = []
        for x in V6:
            c = div_2phi2(inner(x, v))
            y = tuple(z_sub(x[k], z_mul(c, v[k])) for k in range(4))
            assert y in Vdict
            p.append(Vdict[y])
        perms.append(tuple(p))
    idp = tuple(range(n))
    G = {idp}
    gens = []
    for rp in perms:
        if rp in G:
            continue
        gens.append(rp)
        G = {idp}
        dq = deque([idp])
        while dq:
            e = dq.popleft()
            for g in gens:
                ne = compose(g, e)
                if ne not in G:
                    G.add(ne)
                    dq.append(ne)
        if len(G) >= 14400:
            break
    G = sorted(G)
    assert len(G) == 14400, len(G)
    return G, gens, idp


def orden(g, idp):
    q = g
    k = 1
    while q != idp:
        q = compose(g, q)
        k += 1
    return k


# ---------------------------------------------------------------------------
# Algebra lineal dispersa sobre F_5 (copiada del corte sellado v1.1.0)
# ---------------------------------------------------------------------------
def rigidez_mod_pi(M, E, p=P, r=R5):
    R0 = []
    R1 = []
    for i, j in E:
        r0 = {}
        r1 = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            c1 = db % p
            for col, sgn in ((4 * i + k, 1), (4 * j + k, -1)):
                if c0:
                    r0[col] = (r0.get(col, 0) + sgn * c0) % p
                if c1:
                    r1[col] = (r1.get(col, 0) + sgn * c1) % p
        R0.append({c: v for c, v in r0.items() if v})
        R1.append({c: v for c, v in r1.items() if v})
    return R0, R1


def echelon(rows, p=P):
    basis = {}
    for row0 in rows:
        row = {c: v % p for c, v in row0.items() if v % p}
        while row:
            c = min(row)
            b = basis.get(c)
            if b is None:
                inv = pow(row[c], p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in row.items()}
                break
            f = row[c]
            for cc, bv in b.items():
                nv = (row.get(cc, 0) - f * bv) % p
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return basis


def nulspace(rows, ncols, p=P):
    bas = echelon(rows, p)
    piv = set(bas)
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        x = {f: 1}
        for c in sorted(bas, reverse=True):
            b = bas[c]
            s = 0
            for cc, bv in b.items():
                if cc != c:
                    s += bv * x.get(cc, 0)
            s %= p
            if s:
                x[c] = (-s) % p
        out.append(x)
    return out


def reduce_por(base, y, p=P):
    y = {c: v % p for c, v in y.items() if v % p}
    for c in sorted(base):
        f = y.get(c, 0)
        if f:
            b = base[c]
            for cc, bv in b.items():
                nv = (y.get(cc, 0) - f * bv) % p
                if nv:
                    y[cc] = nv
                elif cc in y:
                    del y[cc]
    return y


def base_rigidez_m5(M, E, p=P, r=R5):
    rows = []
    for i, j in E:
        row = {}
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            if c0:
                row[4 * i + k] = (row.get(4 * i + k, 0) + c0) % p
                row[4 * j + k] = (row.get(4 * j + k, 0) - c0) % p
        rows.append({c: v for c, v in row.items() if v})
    return echelon(rows, p)


def nucleo_izq_restricto(M, E, idx, ncols, p=P, r=R5):
    loc = {e: k for k, e in enumerate(idx)}
    eq = [dict() for _ in range(ncols)]
    for e in idx:
        i, j = E[e]
        vi, vj = M[i], M[j]
        for k in range(4):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            if c0:
                for col, sgn in ((4 * i + k, 1), (4 * j + k, -1)):
                    nv = (eq[col].get(loc[e], 0) + sgn * c0) % p
                    if nv:
                        eq[col][loc[e]] = nv
                    elif loc[e] in eq[col]:
                        del eq[col][loc[e]]
    sols = nulspace(eq, len(idx), p)
    return [{idx[lk]: v for lk, v in x.items()} for x in sols]


def imagen_L(R1, c, baseR0, p=P):
    y = {}
    for e, coef in c.items():
        for col, val in R1[e].items():
            nv = (y.get(col, 0) + coef * val) % p
            if nv:
                y[col] = nv
            elif col in y:
                del y[col]
    return reduce_por(baseR0, y, p)


# ---------------------------------------------------------------------------
# Matrices 4x4 sobre Z[phi] para la accion del grupo
# ---------------------------------------------------------------------------
def det4(M):
    from itertools import permutations as perms4
    tot = ZERO
    for perm in perms4(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4)
                  if perm[i] > perm[j])
        prod = ONE
        for i in range(4):
            prod = z_mul(prod, M[i][perm[i]])
        if inv % 2:
            tot = z_sub(tot, prod)
        else:
            tot = z_add(tot, prod)
    return tot


def z_norm(z):
    a, b = z
    return a * a + a * b - b * b


def z_unit_inv(z):
    """Inverso de z cuando |norma(z)| = 1."""
    a, b = z
    n = z_norm(z)
    assert abs(n) == 1, (z, n)
    return ((a + b) * n, -b * n)


def mat4_mul(A, B):
    return tuple(tuple(
        z_add(z_add(z_mul(A[i][0], B[0][j]), z_mul(A[i][1], B[1][j])),
              z_add(z_mul(A[i][2], B[2][j]), z_mul(A[i][3], B[3][j])))
        for j in range(4)) for i in range(4))


def mat4_vec(A, v):
    return tuple(
        z_add(z_add(z_mul(A[i][0], v[0]), z_mul(A[i][1], v[1])),
              z_add(z_mul(A[i][2], v[2]), z_mul(A[i][3], v[3])))
        for i in range(4))


def mat4_inv(A):
    """Inversa exacta sobre Z[phi] (det unidad) por adjugada."""
    d = det4(A)
    di = z_unit_inv(d)
    B = [[ZERO] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            sub = [[A[r][c] for c in range(4) if c != j]
                   for r in range(4) if r != i]
            # det 3x3
            tot = ZERO
            for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                prod = ONE
                for r in range(3):
                    prod = z_mul(prod, sub[r][perm[r]])
                tot = z_add(tot, prod)
            for perm in ((0, 2, 1), (1, 0, 2), (2, 1, 0)):
                prod = ONE
                for r in range(3):
                    prod = z_mul(prod, sub[r][perm[r]])
                tot = z_sub(tot, prod)
            # cofactor (j,i) con signo
            if (i + j) % 2:
                tot = z_neg(tot)
            B[j][i] = z_mul(tot, di)
    return tuple(tuple(r) for r in B)


def adj4(A):
    """Adjugada 4x4 exacta sobre Z[phi] (enteros, sin dividir por det)."""
    B = [[ZERO] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            sub = [[A[r][c] for c in range(4) if c != j]
                   for r in range(4) if r != i]
            tot = ZERO
            for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                prod = ONE
                for r in range(3):
                    prod = z_mul(prod, sub[r][perm[r]])
                tot = z_add(tot, prod)
            for perm in ((0, 2, 1), (1, 0, 2), (2, 1, 0)):
                prod = ONE
                for r in range(3):
                    prod = z_mul(prod, sub[r][perm[r]])
                tot = z_sub(tot, prod)
            if (i + j) % 2:
                tot = z_neg(tot)
            B[j][i] = tot
    return tuple(tuple(r) for r in B)


def z_div_exacto(z, d):
    """Divide z/d en Z[phi] (d != 0).  Usa conjugado/norma."""
    c, e = d
    conj = (c + e, -e)
    num = z_mul(z, conj)
    norm = c * c + c * e - e * e
    assert norm != 0
    assert num[0] % norm == 0 and num[1] % norm == 0, (z, d)
    return (num[0] // norm, num[1] // norm)


def accion_sobre_vector(g, y, adjB, detB, bidx, V6):
    """Devuelve g.y en Z[phi]^4: si B*c = y entonces
       g(y) = (1/detB) * sum_r (adjB*y)_r * V6[g[bidx[r]]]."""
    n = mat4_vec(adjB, y)
    out = []
    for k in range(4):
        s = ZERO
        for r in range(4):
            s = z_add(s, z_mul(n[r], V6[g[bidx[r]]][k]))
        out.append(z_div_exacto(s, detB))
    return tuple(out)


# ---------------------------------------------------------------------------
# [2] Testigos
# ---------------------------------------------------------------------------
def construir_trunc_600():
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, nvf = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    assert (len(T6), len(E6t), nvf) == (131, 750, 30)
    n_old_e = len(E6) - 12               # 708
    idx_old = list(range(0, n_old_e))
    idx_cut = list(range(n_old_e, n_old_e + 12))
    idx_vf = list(range(n_old_e + 12, len(E6t)))
    return V6, adj6, E6, T6, E6t, idx_old, idx_cut, idx_vf


def testigo_vf(T6, E6t, idx_vf, V6):
    n_old_v = len(T6) - 12               # 119
    nbrs = sorted(set(range(len(V6))) & {
        j for j in range(120)
        if z_d2(V6[0], V6[j]) == (4, 0)})
    # los 12 vertices de corte deben corresponder a los vecinos ordenados
    for p, u in enumerate(nbrs):
        c = tuple(z_add(V6[0][k], V6[u][k]) for k in range(4))
        assert T6[n_old_v + p] == c, (p, u)
    S = [[ZERO] * 4 for _ in range(len(T6))]
    for e in idx_vf:
        i, j = E6t[e]
        for k in range(4):
            d = z_sub(T6[i][k], T6[j][k])
            S[i][k] = z_add(S[i][k], d)
            S[j][k] = z_sub(S[j][k], d)
    W = [[ZERO] * 4 for _ in range(len(T6))]
    for p, u in enumerate(nbrs):
        v = n_old_v + p
        for k in range(4):
            w = z_add(z_mul((-2, 0), V6[u][k]), z_mul(PHI, V6[0][k]))
            assert S[v][k] == z_mul(PI, w), (v, k)
            W[v][k] = w
    for v in range(n_old_v):
        for k in range(4):
            assert S[v][k] == ZERO and W[v][k] == ZERO
    return W, nbrs, n_old_v


def testigo_base(T6, E6t, idx_old, n_old_v, n_old_e):
    baseR0 = base_rigidez_m5(T6, E6t)
    R0, R1 = rigidez_mod_pi(T6, E6t)
    Kb = nucleo_izq_restricto(T6, E6t, idx_old, 4 * len(T6))
    assert len(Kb) == 243

    def img(c):
        return imagen_L(R1, c, baseR0)

    cand = None
    for c in Kb:
        if img(c):
            c = {e: (v % 5) for e, v in c.items() if v % 5}
            if cand is None or len(c) < len(cand):
                cand = c

    def score(c):
        return len([1 for v in c.values() if v % 5])

    mejor = dict(cand)
    for _ in range(4):
        cambio = False
        for b in Kb:
            for m in (1, 2, 3, 4):
                nuevo = dict(mejor)
                for e, v in b.items():
                    nv = (nuevo.get(e, 0) + m * v) % 5
                    if nv:
                        nuevo[e] = nv
                    elif e in nuevo:
                        del nuevo[e]
                if score(nuevo) < score(mejor) and img(nuevo):
                    mejor = nuevo
                    cambio = True
        if not cambio:
            break
    c = mejor
    assert all(e < n_old_e for e in c) and img(c)
    S = [[ZERO] * 4 for _ in range(len(T6))]
    for e, coef in c.items():
        i, j = E6t[e]
        for k in range(4):
            d = z_sub(T6[i][k], T6[j][k])
            dc = (coef * d[0], coef * d[1])
            S[i][k] = z_add(S[i][k], dc)
            S[j][k] = z_sub(S[j][k], dc)
    pi_conj = (-2, -1)
    W = [[ZERO] * 4 for _ in range(len(T6))]
    for v in range(len(T6)):
        for k in range(4):
            z = S[v][k]
            t = z_mul(z, pi_conj)
            assert t[0] % 5 == 0 and t[1] % 5 == 0
            w = (t[0] // 5, t[1] // 5)
            assert z == z_mul(PI, w)
            W[v][k] = w
    verts_sop = sorted({v for v in range(n_old_v)
                        for k in range(4) if W[v][k] != ZERO})
    assert not [(v, k) for v in range(n_old_v, len(T6)) for k in range(4)
                if W[v][k] != ZERO]
    return c, W, verts_sop, baseR0, R1


# ---------------------------------------------------------------------------
# [3] Permutacion de T6 y de sus 750 aristas por g in Stab(V_0)
# ---------------------------------------------------------------------------
def datos_trunc(T6, E6t, V6, nbrs, n_old_v, n_old_e):
    edgeidx = {e: idx for idx, e in enumerate(E6t)}
    nbr_pos = {u: p for p, u in enumerate(nbrs)}
    cut_index = {u: n_old_v + p for u, p in nbr_pos.items()}
    idx_vf = list(range(n_old_e + 12, len(E6t)))

    def permT(g):
        p = [0] * len(T6)
        for v in range(n_old_v):
            vv = v + 1                      # T6[v] = 2*V6[v+1]
            p[v] = g[vv] - 1
        for u, ci in cut_index.items():
            p[ci] = cut_index[g[u]]
        return tuple(p)

    def permE(g):
        pT = permT(g)
        p = [0] * len(E6t)
        for e, (i, j) in enumerate(E6t):
            a, b = pT[i], pT[j]
            if a > b:
                a, b = b, a
            p[e] = edgeidx[(a, b)]
        return tuple(p)

    return permT, permE, idx_vf


def main():
    print("geometria_pi.py — origen geometrico de la caida pi en 600 vs 120")
    print("=" * 76)

    V6, adj6, E6, W12, adj12, E12 = construir_par()
    G, gens, idp = construir_h4(V6)
    print("[1] H_4 generado por reflexiones: |H_4| = %d (%d generadores)"
          % (len(G), len(gens)))

    H3 = [g for g in G if g[0] == 0]
    assert len(H3) == 120
    ordsH3 = Counter(orden(g, idp) for g in H3)
    print("  Stab(V_0) en 600: orden %d, ordenes de elementos %s"
          % (len(H3), dict(sorted(ordsH3.items()))))
    assert ordsH3[5] == 24

    # Base B de 4 vertices linealmente independientes (det != 0 en Z[phi])
    from itertools import combinations as comb4
    bidx = None
    for comb in comb4(range(len(V6)), 4):
        M = tuple(tuple(V6[comb[c]][r] for c in range(4))
                  for r in range(4))
        if det4(M) != ZERO:
            bidx = tuple(comb)
            break
    assert bidx is not None
    Bmat = tuple(tuple(V6[bidx[c]][r] for c in range(4)) for r in range(4))
    detB = det4(Bmat)
    adjB = adj4(Bmat)
    print("  base de 4 vertices B hallada (det != 0)")

    # ---- 120-cell stabilizer (S_4) ----
    celdas = []
    for i in range(120):
        for j in adj6[i]:
            if j <= i:
                continue
            common = adj6[i] & adj6[j]
            for k in common:
                if k <= j:
                    continue
                for l in adj6[k] & common:
                    if l <= k:
                        continue
                    celdas.append((i, j, k, l))
    celdas.sort()

    def sumcel(cel):
        return tuple((sum(V6[x][kk][0] for x in cel),
                      sum(V6[x][kk][1] for x in cel)) for kk in range(4))

    Wdict = {w: i for i, w in enumerate(W12)}
    cellw = [Wdict[sumcel(c)] for c in celdas]
    cellidx = {c: i for i, c in enumerate(celdas)}
    w2cell = {cellw[ci]: ci for ci in range(600)}

    def imgW(g, w):
        cel = celdas[w2cell[w]]
        return cellw[cellidx[tuple(sorted(g[x] for x in cel))]]

    H3_120 = [g for g in G if imgW(g, 0) == 0]
    assert len(H3_120) == 24
    ords120 = Counter(orden(g, idp) for g in H3_120)
    print("  Stab(W_0) en 120: orden %d, ordenes de elementos %s (S_4)"
          % (len(H3_120), dict(sorted(ords120.items()))))
    assert 5 not in ords120
    print("  elementos de orden 5: 600 -> %d ; 120 -> %d"
          % (ordsH3[5], ords120[5]))

    # orbitas de H3 sobre las conchas de la 600
    conchas6 = {}
    for v in range(120):
        conchas6.setdefault(z_d2(V6[0], V6[v]), []).append(v)

    # ---- trunc 600 y testigos ----
    V6b, adj6b, E6b, T6, E6t, idx_old, idx_cut, idx_vf = construir_trunc_600()
    n_old_v = 119
    n_old_e = 708
    Wvf, nbrs, _ = testigo_vf(T6, E6t, idx_vf, V6)
    c, Wp, verts_sop, baseR0, R1 = testigo_base(T6, E6t, idx_old,
                                                n_old_v, n_old_e)
    print("\n[2] Testigos exactos recomputados (t = 1/2):")
    print("  VF: S = pi*w en las 30 aristas VF; soporte w = %d vertices de corte;"
          " w(c_u) = -2 V_u + phi V_0" % 12)
    print("  base: S' = pi*w'; c en %d aristas viejas; soporte w' = %d de 119"
          " vertices viejos" % (len(c), len(verts_sop)))

    permT, permE, _ = datos_trunc(T6, E6t, V6, nbrs, n_old_v, n_old_e)

    # [3a] equivarianza exacta de w (VF)
    n_eq = 0
    for g in H3:
        pT = permT(g)
        ok = True
        for v in range(len(T6)):
            if Wvf[v] == [ZERO] * 4:
                if Wvf[pT[v]] != [ZERO] * 4:
                    ok = False
                    break
                continue
            if accion_sobre_vector(g, Wvf[v], adjB, detB, bidx,
                                   V6) != tuple(Wvf[pT[v]]):
                ok = False
                break
        if ok:
            n_eq += 1
    print("\n[3] Accion de H_3 = Stab(V_0) sobre los testigos:")
    print("  w (VF): equivariante exacta (g.w = w) en %d/%d elementos de H_3"
          % (n_eq, len(H3)))
    assert n_eq == len(H3)

    # [3b] accion sobre la clase [w'] en T_base
    lc = imagen_L(R1, c, baseR0)
    assert lc
    lambdas = Counter()
    for g in H3:
        pE = permE(g)
        cg = {}
        for e, coef in c.items():
            cg[pE[e]] = coef
        lcg = imagen_L(R1, cg, baseR0)
        lam = None
        for m in (1, 2, 3, 4):
            scaled = {k: (m * v) % 5 for k, v in lc.items() if (m * v) % 5}
            if scaled == lcg:
                lam = m
                break
        assert lam is not None, "clase fuera de la recta T_base"
        lambdas[lam] += 1
    print("  [w'] en T_base: caracter chi(g) con g.[w'] = chi(g)[w']:"
          " valores %s" % dict(sorted(lambdas.items())))

    # [3c] estabilizador del soporte de w' y orbitas
    S = set(v + 1 for v in verts_sop)       # indices en V6 (viejos: V6[v+1])
    assert all(1 <= v <= 119 for v in S)
    Spos = set(verts_sop)
    K = [g for g in H3 if set(permT(g)[v] for v in Spos) == Spos]
    print("  soporte de w' (%d vertices): estabilizador en H_3 orden %d"
          % (len(S), len(K)))
    # orbitas de K sobre el soporte
    orbK = []
    rest = set(Spos)
    while rest:
        v = next(iter(rest))
        orb = frozenset(permT(g)[v] for g in K)
        orbK.append(len(orb))
        rest -= orb
    print("  orbitas de K sobre el soporte:", sorted(orbK))
    # orbitas de H3 sobre las conchas y cuantos vertices del soporte en cada una
    dist_sop = Counter()
    for vpos in verts_sop:
        dist_sop[z_d2(V6[vpos + 1], V6[0])] += 1
    print("  soporte de w' por concha respecto a V_0:")
    for d2 in sorted(conchas6):
        vs = conchas6[d2]
        print("    d2=%-9s concha=%3d  soporte=%2d"
              % (str(d2), len(vs), dist_sop.get(d2, 0)))

    # geometria del soporte: distancias, subgrafo inducido
    dist_pairs = Counter()
    for a, b in combinations(sorted(S), 2):
        dist_pairs[z_d2(V6[a], V6[b])] += 1
    print("  distancias al cuadrado entre los 21 vertices del soporte: %s"
          % {str(k): v for k, v in sorted(dist_pairs.items())})
    aristas_sop = [(a, b) for a, b in combinations(sorted(S), 2)
                   if z_d2(V6[a], V6[b]) == (4, 0)]
    deg = Counter()
    for a, b in aristas_sop:
        deg[a] += 1
        deg[b] += 1
    print("  subgrafo inducido (aristas de la 600): %d aristas; grados %s"
          % (len(aristas_sop), dict(sorted(Counter(deg.get(v, 0)
                                                   for v in S).items()))))
    # componentes conexas del subgrafo inducido
    adjS = {v: set() for v in S}
    for a, b in aristas_sop:
        adjS[a].add(b)
        adjS[b].add(a)
    comps = []
    seen = set()
    for v in S:
        if v in seen:
            continue
        dq = deque([v])
        seen.add(v)
        comp = []
        while dq:
            x = dq.popleft()
            comp.append(x)
            for y in adjS[x]:
                if y not in seen:
                    seen.add(y)
                    dq.append(y)
        comps.append(len(comp))
    print("  componentes conexas del subgrafo inducido: %s"
          % sorted(comps, reverse=True))

    # subgrafo VF inducido por los vecinos presentes en el soporte de w'
    sn = [u for u in nbrs if u in S]
    evf_sn = [(u, w) for u, w in combinations(sn, 2)
              if z_d2(V6[u], V6[w]) == (4, 0)]
    deg_sn = Counter()
    for u, w in evf_sn:
        deg_sn[u] += 1
        deg_sn[w] += 1
    adj_sn = {u: set() for u in sn}
    for u, w in evf_sn:
        adj_sn[u].add(w)
        adj_sn[w].add(u)
    seen_sn = set()
    comps_sn = []
    for u in sn:
        if u in seen_sn:
            continue
        dq = deque([u])
        seen_sn.add(u)
        cc = []
        while dq:
            x = dq.popleft()
            cc.append(x)
            for y in adj_sn[x]:
                if y not in seen_sn:
                    seen_sn.add(y)
                    dq.append(y)
        comps_sn.append(len(cc))
    print("  vecinos de V_0 en el soporte de w': %d de 12; aristas VF entre"
          " ellos: %d; grados %s; componentes %s"
          % (len(sn), len(evf_sn), sorted(deg_sn.values()), comps_sn))
    rueda = (len(sn) == 6 and len(evf_sn) == 10
             and sorted(deg_sn.values()) == [3, 3, 3, 3, 3, 5]
             and comps_sn == [6])
    print("  -> los 6 vecinos forman la rueda W_5 (vecindad cerrada de un"
          " vertice del icosaedro: 5-ciclo + centro): %s" % rueda)

    # 57 aristas viejas de c por conchas (distancia al cuadrado a V_0)
    pares_concha = Counter()
    for e in c:
        i, j = E6t[e]
        key = tuple(sorted((str(z_d2(V6[i + 1], V6[0])),
                            str(z_d2(V6[j + 1], V6[0])))))
        pares_concha[key] += 1
    print("  aristas viejas de c por conchas de sus extremos: %s"
          % {k: v for k, v in sorted(pares_concha.items())})

    # rango de los 21 vertices (dimension del span) mod 1000003 (phi -> 8)
    rows_span = [{j: V6[v][j] for j in range(4)} for v in sorted(S)]
    rk_span = rango_mod_phi(rows_span, 1000003, 8)
    print("  dimension del subespacio generado por los 21 vertices: %d / 4"
          % rk_span)

    # [4] contraste 120: sin torsion pi; figura de vertice tetraedrica
    print("\n[4] Contraste 120-celda:")
    # rangos mod 5 con la reduccion phi -> 3 (se reutiliza el codigo sellado
    # con las filas crudas, como en v1.1.0)
    from comun import rigidez_pares

    def rango_mod5_phi(M, E):
        base = {}
        rank = 0
        for i, j in E:
            row = {}
            vi, vj = M[i], M[j]
            for k in range(4):
                c = ((vi[k][0] - vj[k][0])
                     + (vi[k][1] - vj[k][1]) * R5) % P
                if c:
                    a = 4 * i + k
                    b = 4 * j + k
                    row[a] = (row.get(a, 0) + c) % P
                    row[b] = (row.get(b, 0) - c) % P
            row = {c: v for c, v in row.items() if v}
            while row:
                c = min(row)
                b0 = base.get(c)
                if b0 is None:
                    inv = pow(row[c], P - 2, P)
                    base[c] = {cc: (vv * inv) % P
                               for cc, vv in row.items()}
                    rank += 1
                    break
                f = row[c]
                for cc, bv in b0.items():
                    nv = (row.get(cc, 0) - f * bv) % P
                    if nv:
                        row[cc] = nv
                    elif cc in row:
                        del row[cc]
        return rank

    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    r5 = {
        "600 base": rango_mod5_phi(V6, E6),
        "600 trunc": rango_mod5_phi(T6, E6t),
        "120 base": rango_mod5_phi(W12, E12),
        "120 trunc": rango_mod5_phi(T12, E12t),
    }
    print("  rangos mod 5 (phi -> 3): %s" % r5)
    assert r5 == {"600 base": 469, "600 trunc": 506,
                  "120 base": 1200, "120 trunc": 1206}
    # figura de vertice de la 120: 4 vecinos, 6 aristas VF; orbitas de S_4
    nbrs12 = sorted(adj12[0])
    assert len(nbrs12) == 4
    evf12 = [(u, w) for u, w in combinations(nbrs12, 2)
             if z_d2(W12[u], W12[w]) == (8, 12)]
    assert len(evf12) == 6
    orb_v12 = {len({imgW(g, w) for g in H3_120}) for w in nbrs12}
    print("  figura de vertice 120: %d vertices, %d aristas VF (tetraedro);"
          " orbitas de S_4: %s, sin elementos de orden 5"
          % (len(nbrs12), len(evf12), sorted(orb_v12)))
    print("  -> sin torsion pi: rank mod 5 = rank_Q en base y truncada")
    # el analogo de S = pi*w en la 120: suma de las 6 filas VF NO es
    # divisible por pi (residuo no nulo en coordenadas de los 4 vertices
    # de corte)
    n_old_e12 = len(E12) - 4
    n_old_v12 = len(T12) - 4
    S12 = [[ZERO] * 4 for _ in range(len(T12))]
    for e in range(n_old_e12 + 4, len(E12t)):
        i, j = E12t[e]
        for k in range(4):
            d = z_sub(T12[i][k], T12[j][k])
            S12[i][k] = z_add(S12[i][k], d)
            S12[j][k] = z_sub(S12[j][k], d)
    nz12 = [(v, k) for v in range(len(T12)) for k in range(4)
            if (S12[v][k][0] + 3 * S12[v][k][1]) % 5 != 0]
    solo_corte = all(v >= n_old_v12 for v, k in nz12)
    print("  120 trunc: suma de las 6 filas VF = %d entradas no divisibles por"
          " pi (solo en los 4 vertices de corte: %s)" % (len(nz12), solo_corte))
    assert nz12 and solo_corte

    # [5] figura de vertice de la 600: orbitas de H3 en vecinos y aristas VF
    orb_v6 = {len({g[u] for g in H3}) for u in nbrs}
    vf_pairs = [tuple(sorted((nbr_pos_lookup(u, nbrs), nbr_pos_lookup(w, nbrs))))
                for u, w in combinations(nbrs, 2)
                if z_d2(V6[u], V6[w]) == (4, 0)]
    orb_e6 = set()
    for u, w in vf_pairs:
        orb = frozenset(tuple(sorted((nbr_pos_lookup(g[nbrs[u]], nbrs),
                                      nbr_pos_lookup(g[nbrs[w]], nbrs))))
                        for g in H3)
        orb_e6.add(orb)
    print("\n[5] Figura de vertice 600: 12 vecinos (icosaedro), 30 aristas VF;"
          " orbitas H_3: vertices %s, aristas %s"
          % (sorted(orb_v6), sorted(len(o) for o in orb_e6)))
    assert orb_v6 == {12} and len(orb_e6) == 1

    res = {
        "H4": 14400, "generadores": len(gens),
        "stab_600": {"orden": len(H3),
                     "ordenes": {str(k): v for k, v in sorted(ordsH3.items())},
                     "orden5": ordsH3[5]},
        "stab_120": {"orden": len(H3_120),
                     "ordenes": {str(k): v for k, v in sorted(ords120.items())},
                     "orden5": 0},
        "testigo_vf": {"vertices_soporte": 12, "aristas_vf": 30,
                       "equivariante_H3": n_eq},
        "testigo_base": {
            "aristas_soporte": len(c), "vertices_soporte": len(verts_sop),
            "caracter_chi": {str(k): v for k, v in sorted(lambdas.items())},
            "estabilizador_soporte_orden": len(K),
            "orbitas_K": sorted(orbK),
            "distancias": {str(k): v for k, v in sorted(dist_pairs.items())},
            "aristas_inducidas": len(aristas_sop),
            "grados": {str(k): v for k, v in sorted(
                Counter(deg.get(v, 0) for v in S).items())},
            "componentes": sorted(comps, reverse=True),
            "dim_span": rk_span,
            "soporte_por_concha": {str(k): v for k, v in
                                   sorted(dist_sop.items())},
            "vecinos_en_soporte": len(sn),
            "aristas_vf_vecinos": len(evf_sn),
            "grados_vf_vecinos": sorted(deg_sn.values()),
            "rueda_W5": rueda,
            "aristas_c_por_concha": {"%s|%s" % k: v
                                      for k, v in sorted(pares_concha.items())},
        },
        "rango_mod5": r5,
        "suma_vf_120_divisible_pi": False,
        "suma_vf_120_entradas_no_divisibles_pi": len(nz12),
        "figura_vertice_600": {"vecinos": 12, "aristas_vf": 30,
                               "orbitas_aristas": sorted(len(o)
                                                         for o in orb_e6)},
        "figura_vertice_120": {"vecinos": 4, "aristas_vf": 6},
    }
    ruta = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "resultados", "geometria_pi.json")
    with open(ruta, "w") as f:
        json.dump(res, f, indent=2, sort_keys=True)
    print("\nresultados ->", ruta)
    print("TODO OK: geometria_pi.py")


def nbr_pos_lookup(u, nbrs):
    return nbrs.index(u)


if __name__ == "__main__":
    main()
