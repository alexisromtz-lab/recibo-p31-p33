#!/usr/bin/env python3
"""
probe_teorema_desacoplo.py — §2.8: teorema A v B y test de la 120-celda.

1. Verifica LITERALMENTE el cambio unimodular de columnas
       x'_{c_a} = x_{c_a} - x_{u_a}
   (es decir, la columna vieja del vertice u_a se reemplaza por ella + la
   columna de corte c_a) y la resta de la fila old en cada fila VF cuando la
   arista VF (u_a, u_b) ya existe en old (Condicion A).  Tras las operaciones
   el bloque inferior izquierdo B debe quedar exactamente en cero.
2. Verifica la Condicion B: si [rad; VF] es unimodular sobre Z, una inversa
   derecha entera elimina B por operaciones de columna.  La 8-celda regular
   cumple (caras cuadradas, 6 VF faltantes en old); su deformacion no.
3. Mide en la 120-celda (caras pentagonales, 6 VF faltantes, [rad; VF] no
   unimodular) los perfiles completos trunc, old, [rad; VF] en dos orbitas
   ((phi^2,1,phi^-2,0) y (2,2,0,0)) y comprueba si trunc = old (+) [rad;VF]
   falla en k = 0, 1.

Salida: resultados/probe_teorema_desacoplo.json
"""
import collections
import itertools
import json
import math
import os
import random
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import (
    ZERO, ONE, PHI, PHI2, z_add, z_sub, z_mul, z_neg,
    z_d2, vertices_5, vertices_16, vertices_24, aristas_racionales,
    construir_par, rigidez_pares, truncar_aureo, rango_mod_phi,
)
from smith_2adico import matriz_densa, perfil_local_2adico

OUT = os.path.join(ROOT, "resultados", "probe_teorema_desacoplo.json")
K = 6


# ---------------------------------------------------------------------------
# Aritmetica Z[phi] / utilidades
# ---------------------------------------------------------------------------
def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pneg(x):
    return (-x[0], -x[1])


def pmul_int(k, x):
    return (k * x[0], k * x[1])


def pgcd_vec(vec):
    g = 0
    for a, b in vec:
        g = math.gcd(g, math.gcd(abs(a), abs(b)))
    return g


def pdiv(vec, g):
    return [(a // g, b // g) for a, b in vec]


def to_pairs(V):
    if isinstance(V[0][0], tuple):
        return [tuple(tuple(x) for x in v) for v in V]
    return [tuple((x, 0) for x in v) for v in V]


def prim_diff(V, i, j):
    d = [z_sub(V[i][k], V[j][k]) for k in range(4)]
    g = pgcd_vec(d)
    if g > 1:
        d = pdiv(d, g)
    return d


def row_from_entries(entries):
    out = {}
    for col, val in entries:
        if val != ZERO:
            out[col] = padd(out.get(col, ZERO), val)
    return {c: v for c, v in out.items() if v != ZERO}


def dot_zphi(u, v):
    s = ZERO
    for a, b in zip(u, v):
        s = z_add(s, z_mul(a, b))
    return s


def add_maps(*ms):
    out = {}
    for m in ms:
        for k, v in m.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def diff_maps(a, b):
    keys = sorted(set(a) | set(b))
    return {k: a.get(k, 0) - b.get(k, 0)
            for k in keys if a.get(k, 0) != b.get(k, 0)}


# ---------------------------------------------------------------------------
# Smith local entero p-adico (para K5 / 8-cell controles)
# ---------------------------------------------------------------------------
def local_snf_int(M, p, Kp=6):
    mod = p ** Kp
    A = [[x % mod for x in r] for r in M]
    m, n = len(A), len(A[0])
    if not m or not n:
        return {}

    def vp(x):
        if x == 0:
            return 999
        c = 0
        while x % p == 0:
            x //= p
            c += 1
        return c

    vals = []
    r = 0
    while r < min(m, n):
        bv = Kp
        bi = bj = -1
        for i in range(r, m):
            for j in range(r, n):
                v = vp(A[i][j])
                if v < bv:
                    bv, bi, bj = v, i, j
                    if bv == 0:
                        break
            if bv == 0:
                break
        if bi == -1:
            break
        A[r], A[bi] = A[bi], A[r]
        if bj != r:
            for i in range(m):
                A[i][r], A[i][bj] = A[i][bj], A[i][r]
        vals.append(bv)
        div = p ** bv
        pu = A[r][r] // div
        inv_pu = pow(pu, -1, mod)
        for i in range(r + 1, m):
            if A[i][r] == 0:
                continue
            fac = ((A[i][r] // div) * inv_pu) % mod
            for j in range(r, n):
                A[i][j] = (A[i][j] - fac * A[r][j]) % mod
        for j in range(r + 1, n):
            if A[r][j] == 0:
                continue
            fac = ((A[r][j] // div) * inv_pu) % mod
            for i in range(r + 1, m):
                A[i][j] = (A[i][j] - fac * A[i][r]) % mod
            A[r][j] = 0
        r += 1
    return dict(sorted(collections.Counter(vals).items()))


def dense_int(rows, cols):
    cols = sorted(cols)
    mp = {c: i for i, c in enumerate(cols)}
    out = []
    for r in rows:
        row = [0] * len(cols)
        for c, (a, b) in r.items():
            if c in mp:
                assert b == 0, "dense_int sólo para matrices enteras"
                row[mp[c]] = a
        out.append(row)
    return out


# ---------------------------------------------------------------------------
# Construccion de bloques de truncacion
# ---------------------------------------------------------------------------
def build_trunc_con_v0(V, E, v0, nbrs, vf_pairs):
    n = len(V)
    deg = len(nbrs)
    old_vertices = [i for i in range(n) if i != v0]
    old_map = {v: k for k, v in enumerate(old_vertices)}
    n_old_v = len(old_vertices)
    n_tot_v = n_old_v + deg
    Eset = set()
    for i, j in E:
        Eset.add((min(i, j), max(i, j)))
    old_rows = []
    old_edge_by_pair = {}
    for i, j in E:
        if i == v0 or j == v0:
            continue
        d = prim_diff(V, i, j)
        mi, mj = old_map[i], old_map[j]
        r = row_from_entries([
            (4 * mi + k, d[k]) for k in range(4) if d[k] != ZERO
        ] + [
            (4 * mj + k, pneg(d[k])) for k in range(4) if d[k] != ZERO
        ])
        old_edge_by_pair[(min(i, j), max(i, j))] = len(old_rows)
        old_rows.append(r)

    rad_rows = []
    for a, u in enumerate(nbrs):
        d = prim_diff(V, u, v0)
        mu, mc = old_map[u], n_old_v + a
        r = row_from_entries([
            (4 * mu + k, d[k]) for k in range(4) if d[k] != ZERO
        ] + [
            (4 * mc + k, pneg(d[k])) for k in range(4) if d[k] != ZERO
        ])
        rad_rows.append(r)

    vf_rows = []
    missing_edges = []
    for a, b in vf_pairs:
        ua, ub = nbrs[a], nbrs[b]
        d = prim_diff(V, ua, ub)
        mca, mcb = n_old_v + a, n_old_v + b
        r = row_from_entries([
            (4 * mca + k, d[k]) for k in range(4) if d[k] != ZERO
        ] + [
            (4 * mcb + k, pneg(d[k])) for k in range(4) if d[k] != ZERO
        ])
        vf_rows.append(r)
        if (min(ua, ub), max(ua, ub)) not in Eset:
            missing_edges.append((ua, ub))

    def restrict(rows, colset):
        out = []
        for r in rows:
            d = {c: v for c, v in r.items() if c in colset}
            if d:
                out.append(d)
        return out

    oldcols = set(range(4 * n_old_v))
    cutcols = set(range(4 * n_old_v, 4 * n_tot_v))
    return {
        "v0": v0, "nbrs": nbrs, "old_map": old_map,
        "old_vertices": old_vertices, "n_old_v": n_old_v,
        "n_tot_v": n_tot_v, "deg": deg,
        "old_rows": old_rows, "rad_rows": rad_rows, "vf_rows": vf_rows,
        "rows_trunc": old_rows + rad_rows + vf_rows,
        "old_edge_by_pair": old_edge_by_pair,
        "missing_edges": missing_edges,
        "n_missing": len(missing_edges),
        "old_only_cols": oldcols, "cutcols": cutcols,
        "radvf_cut": restrict(rad_rows + vf_rows, cutcols),
    }


def exact_condition_A_check(B):
    old_map = B["old_map"]
    n_old_v = B["n_old_v"]
    n_tot_v = B["n_tot_v"]
    nbrs = B["nbrs"]
    rows = [dict(r) for r in B["rows_trunc"]]
    n_old_rows = len(B["old_rows"])
    n_rad = len(B["rad_rows"])

    # 1) x_c = x'_c + x_u  => coef(old u) <- coef(old u) + coef(cut a)
    for a, u in enumerate(nbrs):
        mu = old_map[u]
        for k in range(4):
            oldc = 4 * mu + k
            cutc = 4 * n_old_v + 4 * a + k
            for r in rows:
                if cutc in r:
                    r[oldc] = padd(r.get(oldc, ZERO), r[cutc])
                    if r[oldc] == ZERO:
                        del r[oldc]

    # 2) restar la fila old de cada fila VF cuando exista la arista
    vf_start = n_old_rows + n_rad
    vf_ops = []
    for r in rows[vf_start:]:
        oldpart = {c: v for c, v in r.items() if c < 4 * n_old_v}
        if not oldpart:
            vf_ops.append("vacio")
            continue
        verts_support = sorted(set(c // 4 for c in oldpart))
        if len(verts_support) != 2:
            vf_ops.append("soporte_raro")
            continue
        oi = B["old_vertices"][verts_support[0]]
        oj = B["old_vertices"][verts_support[1]]
        ekey = (min(oi, oj), max(oi, oj))
        if ekey not in B["old_edge_by_pair"]:
            vf_ops.append("falta_arista")
            continue
        old_idx = B["old_edge_by_pair"][ekey]
        old_r = B["old_rows"][old_idx]
        oldpart_old = {c: v for c, v in old_r.items() if c < 4 * n_old_v}
        f = None
        if oldpart == oldpart_old:
            f = 1
        else:
            neg = {c: pneg(v) for c, v in oldpart_old.items()}
            if oldpart == neg:
                f = -1
        if f is None:
            vf_ops.append("no_multiplo")
            continue
        for c, v in old_r.items():
            r[c] = psub(r.get(c, ZERO), pmul_int(f, v))
            if r[c] == ZERO:
                del r[c]
        vf_ops.append("restada")

    bottom_start = n_old_rows
    B_zero = True
    B_residual = 0
    for r in rows[bottom_start:]:
        for c, v in r.items():
            if c < 4 * n_old_v and v != ZERO:
                B_zero = False
                B_residual += 1
    top_right_zero = True
    for r in rows[:n_old_rows]:
        for c, v in r.items():
            if c >= 4 * n_old_v and v != ZERO:
                top_right_zero = False

    def rows_dict_equal(rows_a, rows_b):
        if len(rows_a) != len(rows_b):
            return False
        for ra, rb in zip(rows_a, rows_b):
            if {c: v for c, v in ra.items() if v != ZERO} != {
                    c: v for c, v in rb.items() if v != ZERO}:
                return False
        return True

    A_unchanged = rows_dict_equal(rows[:n_old_rows], B["old_rows"])
    C_unchanged = rows_dict_equal(
        [{c: v for c, v in r.items() if c >= 4 * n_old_v}
         for r in rows[bottom_start:]],
        [dict(r) for r in B["radvf_cut"]],
    )
    return {
        "missing": B["n_missing"],
        "VF_row_ops": vf_ops,
        "B_zero": B_zero,
        "B_residual_entries": B_residual,
        "top_right_zero": top_right_zero,
        "A_unchanged": A_unchanged,
        "C_unchanged": C_unchanged,
        "block_diagonal": B_zero and top_right_zero and A_unchanged and C_unchanged,
    }


# ---------------------------------------------------------------------------
# Condicion B
# ---------------------------------------------------------------------------
def det_bareiss(A):
    n = len(A)
    if n == 0:
        return 1
    M = [list(row) for row in A]
    sign = 1
    prev = 1
    for k in range(n - 1):
        piv = None
        for i in range(k, n):
            if M[i][k] != 0:
                piv = i
                break
        if piv is None:
            return 0
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        pivot = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = M[i][j] * pivot - M[i][k] * M[k][j]
                M[i][j] = num // prev
            M[i][k] = 0
        prev = pivot
    return sign * M[n - 1][n - 1]


def inverse_unimodular_int(A):
    n = len(A)
    aug = [[Fraction(A[i][j]) for j in range(n)] +
           [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if aug[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("singular")
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [x / pv for x in aug[c]]
        for i in range(n):
            if i != c and aug[i][c] != 0:
                f = aug[i][c]
                aug[i] = [aug[i][j] - f * aug[c][j] for j in range(2 * n)]
    out = [[aug[i][n + j] for j in range(n)] for i in range(n)]
    for row in out:
        for x in row:
            assert x.denominator == 1
    return [[int(x) for x in row] for row in out]


def find_unimodular_minor(C):
    nrow, ncol = len(C), len(C[0])
    for cols in itertools.combinations(range(ncol), nrow):
        A = [[C[i][j] for j in cols] for i in range(nrow)]
        if abs(det_bareiss(A)) == 1:
            return list(cols), A
    return None, None


def condition_B_eliminate(B):
    n_old_v = B["n_old_v"]
    n_tot_v = B["n_tot_v"]
    n_old_rows = len(B["old_rows"])
    cutcols = sorted(B["cutcols"])
    n_bottom = len(B["radvf_cut"])
    ncols_cut = len(cutcols)
    Crows = dense_int(B["radvf_cut"], cutcols)
    found, A = find_unimodular_minor(Crows)
    if found is None:
        return {"unimodular_minor": False, "exact_block_diagonal": False,
                "note": "ningun menor con det +-1"}
    Ainv = inverse_unimodular_int(A)
    X = [[0] * n_bottom for _ in range(ncols_cut)]
    for ii, ccol in enumerate(found):
        for jj in range(n_bottom):
            X[ccol][jj] = Ainv[ii][jj]
    CX = [[sum(Crows[i][t] * X[t][j] for t in range(ncols_cut))
           for j in range(n_bottom)] for i in range(n_bottom)]
    assert CX == [[1 if i == j else 0 for j in range(n_bottom)]
                  for i in range(n_bottom)]
    total_cols = 4 * n_tot_v
    M = dense_int(B["rows_trunc"], range(total_cols))
    M0 = [row[:] for row in M]
    cut_base = 4 * n_old_v
    old_ncols = cut_base
    Bblock = [[M[n_old_rows + i][j] for j in range(old_ncols)]
              for i in range(n_bottom)]
    has_B = any(x != 0 for row in Bblock for x in row)
    for j in range(old_ncols):
        bvec = [Bblock[r][j] for r in range(n_bottom)]
        if not any(bvec):
            continue
        coeff = [sum(X[cc][r] * bvec[r] for r in range(n_bottom))
                 for cc in range(ncols_cut)]
        for i in range(len(M)):
            s = sum(coeff[cc] * M0[i][cut_base + cc]
                    for cc in range(ncols_cut))
            M[i][j] = M0[i][j] - s
    B_zero = all(M[n_old_rows + i][j] == 0
                 for i in range(n_bottom) for j in range(old_ncols))
    top_unchanged = all(M[i][j] == M0[i][j]
                        for i in range(n_old_rows) for j in range(total_cols))
    bottom_cut_unchanged = all(
        M[n_old_rows + i][cut_base + cc] == M0[n_old_rows + i][cut_base + cc]
        for i in range(n_bottom) for cc in range(ncols_cut))
    return {
        "unimodular_minor": True,
        "minor_cols": found,
        "had_B_nonzero": has_B,
        "B_zero_after": B_zero,
        "top_unchanged": top_unchanged,
        "C_unchanged": bottom_cut_unchanged,
        "exact_block_diagonal": B_zero and top_unchanged and bottom_cut_unchanged,
    }


# ---------------------------------------------------------------------------
# Modelos
# ---------------------------------------------------------------------------
def model_edges(V, d2=None):
    if d2 is None:
        E = [(i, j) for i in range(len(V)) for j in range(i + 1, len(V))]
    else:
        E = aristas_racionales(V, d2)
    adj = [set() for _ in V]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return E, adj


def vf_by_distance(V, nbrs, d2vf):
    return [(a, b) for a in range(len(nbrs)) for b in range(a + 1, len(nbrs))
            if z_d2(V[nbrs[a]], V[nbrs[b]]) == d2vf]


def mk_case_600():
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    targets = {
        "axis": ((0, 2), ZERO, ZERO, ZERO),
        "half": (PHI, PHI, PHI, PHI),
        "even": (PHI2, PHI, ONE, ZERO),
    }
    out = {}
    for name, v0 in targets.items():
        idx = V6.index(v0)
        nbrs = sorted(adj6[idx])
        vf_pairs = vf_by_distance(V6, nbrs, (4, 0))
        B = build_trunc_con_v0(V6, E6, idx, nbrs, vf_pairs)
        B["vf_pairs"] = vf_pairs
        out[name] = B
    return V6, E6, adj6, out


def make_case_24():
    s = set()
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.product((-1, 1), repeat=2):
            v = [0, 0, 0, 0]
            v[i], v[j] = a, b
            s.add(tuple(v))
    Vstd = sorted(s)
    Vhur = vertices_24()
    out = {}
    E, adj = model_edges(Vstd, 2)
    V = to_pairs(Vstd)
    idx = V.index(((1, 0), (1, 0), (0, 0), (0, 0)))
    nbrs = sorted(adj[Vstd.index((1, 1, 0, 0))])
    vf_pairs = vf_by_distance(V, nbrs, (2, 0))
    out["std_1100"] = build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)
    E, adj = model_edges(Vhur, 4)
    V = to_pairs(Vhur)
    for name, v0 in [("hurwitz_axis", (2, 0, 0, 0)),
                     ("hurwitz_half", (1, 1, 1, 1))]:
        idx = Vhur.index(v0)
        nbrs = sorted(adj[idx])
        vf_pairs = vf_by_distance(V, nbrs, (4, 0))
        out[name] = build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)
    return out


def make_case_16():
    Vint = vertices_16()
    V = to_pairs(Vint)
    E, adj = model_edges(Vint, 2)
    idx = Vint.index((1, 0, 0, 0))
    nbrs = sorted(adj[idx])
    vf_pairs = vf_by_distance(V, nbrs, (2, 0))
    return build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)


def make_case_5():
    Vint = vertices_5()
    V = to_pairs(Vint)
    E, adj = model_edges(Vint, None)
    idx = 0
    nbrs = sorted(adj[idx])
    vf_pairs = [(a, b) for a in range(len(nbrs)) for b in range(a + 1, len(nbrs))]
    return build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)


def make_case_k5_deformed(missing_edge=None):
    rng = random.Random(123)
    Vint = [tuple(rng.randint(-5, 5) for _ in range(4)) for _ in range(5)]
    V = to_pairs(Vint)
    E = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    if missing_edge is not None:
        E = [e for e in E if tuple(sorted(e)) != tuple(sorted(missing_edge))]
    adj = [set() for _ in range(5)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    idx = 0
    nbrs = sorted(adj[idx])
    vf_pairs = [(a, b) for a in range(len(nbrs)) for b in range(a + 1, len(nbrs))]
    return build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)


def make_case_8cell(deformed=False):
    V0 = list(itertools.product((-1, 1), repeat=4))
    rng = random.Random(77)
    if deformed:
        Vint = [tuple(v[k] + (rng.randint(-2, 2) if i < 6 else 0)
                       for k in range(4)) for i, v in enumerate(V0)]
    else:
        Vint = V0
    V = to_pairs(Vint)
    E, adj = model_edges(V0, 4)
    idx = 0
    nbrs = sorted(adj[idx])
    vf_pairs = [(a, b) for a in range(len(nbrs)) for b in range(a + 1, len(nbrs))]
    return build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)


def profile_int_case(B, primes=(2, 3, 5)):
    n_old_v = B["n_old_v"]
    n_tot_v = B["n_tot_v"]
    M_tr = dense_int(B["rows_trunc"], range(4 * n_tot_v))
    M_old = dense_int(B["old_rows"], range(4 * n_old_v))
    M_rv = dense_int(B["radvf_cut"], B["cutcols"])
    out = {}
    for p in primes:
        tr = local_snf_int(M_tr, p, K)
        ol = local_snf_int(M_old, p, K)
        rv = local_snf_int(M_rv, p, K)
        out[str(p)] = {
            "trunc": tr, "old": ol, "radVF": rv,
            "trunc_eq_sum": tr == add_maps(ol, rv),
        }
    return out


def t_independence_check(V, E, v0, nbrs, vf_pairs):
    ts = [(1, 2), (1, 3), (2, 5), (3, 7)]
    ok = True

    def prim_scaled(vec, fac):
        sc = [pmul_int(fac, z) for z in vec]
        g = pgcd_vec(sc)
        return pdiv(sc, g) if g > 1 else sc

    for i, j in E:
        if i == v0 or j == v0:
            continue
        base = prim_diff(V, i, j)
        for p, q in ts:
            if prim_scaled(base, q) != base:
                ok = False
    for u in nbrs:
        base = prim_diff(V, u, v0)
        for p, q in ts:
            if prim_scaled(base, q - p) != base:
                ok = False
    for a, b in vf_pairs:
        base = prim_diff(V, nbrs[a], nbrs[b])
        for p, q in ts:
            if prim_scaled(base, p) != base:
                ok = False
    return {"t_values": ["%d/%d" % t for t in ts],
            "primitivas_independientes_de_t": ok}


# ---------------------------------------------------------------------------
# 120-cell
# ---------------------------------------------------------------------------
def gen_120():
    verts = set()
    s5 = (-1, 2)
    ph = (0, 1)
    pm1 = (-1, 1)
    ph2 = (1, 1)
    pm2 = (2, -1)
    for i, j in itertools.combinations(range(4), 2):
        for s1, s2 in itertools.product((-2, 2), repeat=2):
            v = [ZERO, ZERO, ZERO, ZERO]
            v[i] = (s1, 0)
            v[j] = (s2, 0)
            verts.add(tuple(v))
    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k], 0) for k in range(4)]
            v[i] = (s[i] * s5[0], s[i] * s5[1])
            verts.add(tuple(v))
    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k] * pm1[0], s[k] * pm1[1]) for k in range(4)]
            v[i] = (s[i] * ph2[0], s[i] * ph2[1])
            verts.add(tuple(v))
    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k] * ph[0], s[k] * ph[1]) for k in range(4)]
            v[i] = (s[i] * pm2[0], s[i] * pm2[1])
            verts.add(tuple(v))
    even_p = [
        p for p in itertools.permutations(range(4))
        if sum(1 for a in range(4) for b in range(a + 1, 4)
               if p[a] > p[b]) % 2 == 0
    ]
    for fam in [
        (ph2, (1, 0), pm2, ZERO),
        (s5, ph, pm1, ZERO),
        ((2, 0), ph, (1, 0), pm1),
    ]:
        nz = 4 if fam[3] != ZERO else 3
        for p in even_p:
            for s in itertools.product((-1, 1), repeat=nz):
                v = [ZERO, ZERO, ZERO, ZERO]
                for idx in range(nz):
                    val = fam[idx]
                    v[p[idx]] = (s[idx] * val[0], s[idx] * val[1])
                verts.add(tuple(v))
    return sorted(verts)


def make_120():
    V = gen_120()
    assert len(V) == 600
    adj = [set() for _ in V]
    E = []
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if dot_zphi(V[i], V[j]) == (-2, 6):
                adj[i].add(j)
                adj[j].add(i)
                E.append((i, j))
    assert len(E) == 1200
    assert all(len(a) == 4 for a in adj)
    return V, E, adj


def perfil_2(rows, cols):
    cols = sorted(cols)
    mp = {c: i for i, c in enumerate(cols)}
    rs = []
    for r in rows:
        d = {mp[c]: v for c, v in r.items() if c in mp}
        if d:
            rs.append(d)
    rq = rango_mod_phi(rs, 11, 8)
    Aa, Ab = matriz_densa(rs, len(cols))
    res = perfil_local_2adico(Aa, Ab, K, rankQ=rq)
    cnt = {int(k): int(v) for k, v in res["counts"].items() if int(v)}
    return cnt, rq, res["residual_ge_K"]


def test_120_orbit(V, E, adj, name, target):
    assert target in V, ("targeto ausente", name, target)
    idx = V.index(target)
    nbrs = sorted(adj[idx])
    vf_pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    assert all(z_d2(V[nbrs[a]], V[nbrs[b]]) == (8, -4)
               for a, b in vf_pairs)
    B = build_trunc_con_v0(V, E, idx, nbrs, vf_pairs)
    T, Te, nvf = truncar_aureo(V, adj, E, idx, 1, 2, (8, -4))
    assert nvf == 6
    rt = rigidez_pares(T, Te, primitiva=True)
    nrad = 4
    nold = len(rt) - nrad - nvf
    n_old_v = len(V) - 1
    oldcols = set(range(4 * n_old_v))
    cutcols = set(range(4 * n_old_v, 4 * (n_old_v + nrad)))
    allcols = set(range(4 * (n_old_v + nrad)))
    trunc_c, rq_t, res_t = perfil_2(rt, allcols)
    old_c, rq_o, res_o = perfil_2(rt[:nold], oldcols)
    rad_c, rq_r, res_r = perfil_2(rt[nold:nold + nrad], cutcols)
    vf_c, rq_v, res_v = perfil_2(rt[nold + nrad:], cutcols)
    radvf_c, rq_rv, res_rv = perfil_2(rt[nold:], cutcols)
    coupl = diff_maps(trunc_c, add_maps(old_c, radvf_c))
    print("120 %-14s: trunc=%s old=%s [radVF]=%s coup=%s missing=%d"
          % (name, trunc_c, old_c, radvf_c, coupl, B["n_missing"]))
    return {
        "v0": target, "missing_edges": B["n_missing"],
        "n_old_rows": nold, "nrad": nrad, "nvf": nvf,
        "trunc": trunc_c, "rankQ_trunc": rq_t, "residual_trunc": res_t,
        "old": old_c, "rankQ_old": rq_o, "residual_old": res_o,
        "rad": rad_c, "VF": vf_c, "radVF": radvf_c,
        "rankQ_radVF": rq_rv, "residual_radVF": res_rv,
        "coupling_old_radVF": coupl,
        "equals_old_plus_radVF_all_k": len(coupl) == 0,
        "equals_k01": all(coupl.get(k, 0) == 0 for k in (0, 1)),
        "A_condition": B["n_missing"] == 0,
        "B_condition_unimodular": radvf_c == {0: 10},
    }


def main():
    out = {"probe": "teorema_desacoplo", "fecha": "2026-12-28", "K": K}

    V6, E6, adj6, cases600 = mk_case_600()
    out["600"] = {}
    for name, B in cases600.items():
        chk = exact_condition_A_check(B)
        tchk = t_independence_check(V6, E6, B["v0"], B["nbrs"], B["vf_pairs"])
        out["600"][name] = {"condA": chk, "t": tchk,
                            "vf_pairs": B["vf_pairs"]}
        print("600 %-4s condA: missing=%d B_zero=%s block_diag=%s t_ok=%s"
              % (name, chk["missing"], chk["B_zero"], chk["block_diagonal"],
                 tchk["primitivas_independientes_de_t"]))

    out["24"] = {}
    for name, B in make_case_24().items():
        chk = exact_condition_A_check(B)
        out["24"][name] = {"condA": chk}
        print("24 %-12s condA: missing=%d B_zero=%s block_diag=%s"
              % (name, chk["missing"], chk["B_zero"], chk["block_diagonal"]))

    B16 = make_case_16()
    chk16 = exact_condition_A_check(B16)
    out["16"] = {"condA": chk16}
    print("16-cell condA: missing=%d B_zero=%s block_diag=%s"
          % (chk16["missing"], chk16["B_zero"], chk16["block_diagonal"]))

    B5 = make_case_5()
    chk5 = exact_condition_A_check(B5)
    out["5"] = {"condA": chk5}
    print("5-cell condA: missing=%d B_zero=%s block_diag=%s"
          % (chk5["missing"], chk5["B_zero"], chk5["block_diagonal"]))

    Bk5 = make_case_k5_deformed()
    chk_k5 = exact_condition_A_check(Bk5)
    out["K5_deformed"] = {"condA": chk_k5, "perfiles": profile_int_case(Bk5)}
    print("K5 deformed condA: missing=%d block_diag=%s"
          % (chk_k5["missing"], chk_k5["block_diagonal"]))
    for p in ("2", "3", "5"):
        print("   p=%s trunc_eq_old+radVF=%s" %
              (p, out["K5_deformed"]["perfiles"][p]["trunc_eq_sum"]))

    Bk5m = make_case_k5_deformed(missing_edge=(1, 2))
    chk_k5m = exact_condition_A_check(Bk5m)
    out["K5_missing_1_2"] = {
        "condA": chk_k5m, "perfiles": profile_int_case(Bk5m),
        "n_missing": Bk5m["n_missing"],
    }
    print("K5 missing(1,2): missing=%d B_zero=%s block_diag=%s"
          % (chk_k5m["missing"], chk_k5m["B_zero"], chk_k5m["block_diagonal"]))
    for p in ("2", "3", "5"):
        print("   p=%s trunc_eq_old+radVF=%s" %
              (p, out["K5_missing_1_2"]["perfiles"][p]["trunc_eq_sum"]))

    B8 = make_case_8cell(deformed=False)
    chk8 = exact_condition_A_check(B8)
    cb8 = condition_B_eliminate(B8)
    prof8 = profile_int_case(B8)
    out["8cell_regular"] = {
        "condA": chk8, "condB": cb8, "perfiles": prof8,
        "n_missing": B8["n_missing"],
    }
    print("8-cell regular: missing=%d condA_diag=%s condB=%s p2_radVF=%s"
          % (B8["n_missing"], chk8["block_diagonal"],
             cb8["exact_block_diagonal"], prof8["2"]["radVF"]))

    B8d = make_case_8cell(deformed=True)
    chk8d = exact_condition_A_check(B8d)
    cb8d = condition_B_eliminate(B8d)
    prof8d = profile_int_case(B8d)
    out["8cell_deformed"] = {
        "condA": chk8d, "condB": cb8d, "perfiles": prof8d,
        "n_missing": B8d["n_missing"],
    }
    print("8-cell deformed: missing=%d condA_diag=%s condB=%s p2_radVF=%s"
          % (B8d["n_missing"], chk8d["block_diagonal"],
             cb8d["exact_block_diagonal"], prof8d["2"]["radVF"]))

    V120, E120, adj120 = make_120()
    out["120"] = {}
    targets = {
        "ph2_1_pm2_0": ((1, 1), (1, 0), (2, -1), ZERO),
        "2_2_0_0": ((2, 0), (2, 0), ZERO, ZERO),
    }
    for name, tgt in targets.items():
        out["120"][name] = test_120_orbit(V120, E120, adj120, name, tgt)

    ver = {
        "600_tres_orbitas_A_block_diag": all(
            v["condA"]["block_diagonal"] for v in out["600"].values()),
        "600_tres_orbitas_B_zero": all(
            v["condA"]["B_zero"] for v in out["600"].values()),
        "24_tres_modelos_A_block_diag": all(
            v["condA"]["block_diagonal"] for v in out["24"].values()),
        "16_A_block_diag": chk16["block_diagonal"],
        "5_A_block_diag": chk5["block_diagonal"],
        "K5_deformed_A_block_diag": chk_k5["block_diagonal"],
        "K5_deformed_p2_p3_p5_sum": all(
            out["K5_deformed"]["perfiles"][p]["trunc_eq_sum"]
            for p in ("2", "3", "5")),
        "K5_missing_rompe_A": not chk_k5m["block_diagonal"],
        "8cell_regular_B_elimina": cb8["exact_block_diagonal"],
        "8cell_deformed_no_B": not cb8d["exact_block_diagonal"],
        "120_radVF_no_unimodular": all(
            not out["120"][k]["B_condition_unimodular"] for k in out["120"]),
        "120_trunc_falla_vs_old_plus_radVF": all(
            not out["120"][k]["equals_old_plus_radVF_all_k"]
            for k in out["120"]),
        "120_falla_en_k1": all(
            not out["120"][k]["equals_k01"] for k in out["120"]),
    }
    out["veredicto"] = ver
    print("\nveredicto:", json.dumps(ver, ensure_ascii=False, sort_keys=True))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
