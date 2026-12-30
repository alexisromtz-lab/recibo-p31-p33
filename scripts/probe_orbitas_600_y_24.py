#!/usr/bin/env python3
"""
probe_orbitas_600_y_24.py — H_ORBITA_RAD_VF (2026-12-28).

Mide, sobre Z[phi]/(2^6):
  1. Truncacion completa de la 600-celda en las 3 orbitas de v0:
       axis  ~ (2*phi, 0, 0, 0)
       half  ~ (phi, phi, phi, phi)
       even  ~ (phi^2, phi, 1, 0)
     perfiles de base, trunc, old, VF, [rad;VF], coupling; comprueba
     c_k(trunc) = c_k(old) + c_k([rad;VF]) para k >= 2.
  2. Truncacion completa de la 24-celda en los 3 modelos:
       standard ( +-1, +-1, 0, 0 ),
       Hurwitz axis (2,0,0,0),
       Hurwitz half (1,1,1,1).
  3. Cociente GF(4): [rad;VF] / VF mod 2, subespacio de 3 dimensiones
     ligado al hiperplano v0^perp.
  4. Perfil pi-adico hasta pi^2 (pi = 2*phi - 1, pi^2 = 5) de VF y [rad;VF]
     en las 3 orbitas de la 600.

Salida: resultados/probe_orbitas_600_y_24.json
"""
import itertools
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import (ZERO, ONE, PHI, PHI2, z_sub, z_mul, z_add, z_d2,
                   vertices_24, aristas_racionales, truncar_racional,
                   rigidez_racional_enteros, construir_par, truncar_aureo,
                   rigidez_pares, rango_mod_phi)
from smith_2adico import matriz_densa, perfil_local_2adico
from probe_schur_universalidad import (
    K, perfil_2, _remap, _add, _diff, _ok_k2, rank_f9, rank_f5,
)

OUT = os.path.join(ROOT, "resultados", "probe_orbitas_600_y_24.json")


# ---------------------------------------------------------------------------
# GF(4) = F_2[phi] para cocientes mod 2
# ---------------------------------------------------------------------------
Z4 = (0, 0)
O4 = (1, 0)


def f4_add(x, y):
    return ((x[0] ^ y[0]) & 1, (x[1] ^ y[1]) & 1)


def f4_mul(x, y):
    a, b = x[0] & 1, x[1] & 1
    c, d = y[0] & 1, y[1] & 1
    return ((a * c + b * d) & 1, (a * d + b * c + b * d) & 1)


def f4_inv(x):
    x = (x[0] & 1, x[1] & 1)
    if x == (1, 0):
        return (1, 0)
    if x == (0, 1):
        return (1, 1)
    if x == (1, 1):
        return (0, 1)
    raise ZeroDivisionError(x)


def f4_rref(rows, n):
    A = [[(x[0] & 1, x[1] & 1) for x in r] for r in rows]
    m = len(A)
    r = 0
    pivots = []
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != Z4:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = f4_inv(A[r][c])
        A[r] = [f4_mul(x, inv) for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != Z4:
                fac = A[i][c]
                A[i] = [f4_add(A[i][j], f4_mul(fac, A[r][j])) for j in range(n)]
        pivots.append(c)
        r += 1
    return A[:r], pivots


def f4_reduce(row, basis, pivots):
    row = [(x[0] & 1, x[1] & 1) for x in row]
    for c, brow in zip(pivots, basis):
        f = row[c]
        if f != Z4:
            row = [f4_add(row[j], f4_mul(f, brow[j])) for j in range(len(row))]
    return row


def f4_quotient(rad_rows, vf_rows, ncols):
    bv, pv = f4_rref(vf_rows, ncols)
    basis, piv = [], []
    indep_idx = []
    quotient_rows = []
    for idx, rad in enumerate(rad_rows):
        rr = f4_reduce(rad, bv, pv)
        if all(x == Z4 for x in rr):
            continue
        cand, cp = f4_rref(basis + [rr], ncols)
        if len(cand) > len(basis):
            basis, piv = cand, cp
            indep_idx.append(idx)
    # reducir cada radial y quedarnos con una base del cociente ya RREF
    reduced = [f4_reduce(r, bv, pv) for r in rad_rows]
    qb, qp = f4_rref(reduced, ncols)
    return len(bv), len(qb), indep_idx, qb, qp


def f4_dot(a, b):
    s = Z4
    for x, y in zip(a, b):
        s = f4_add(s, f4_mul(x, y))
    return s


def coord_mod2(v):
    out = []
    for x in v:
        if isinstance(x, tuple):
            out.append((x[0] & 1, x[1] & 1))
        else:
            out.append((x & 1, 0))
    return out


# ---------------------------------------------------------------------------
# Perfil pi-adico hasta pi^2: pi = 2*phi - 1, pi^2 = 5
# ---------------------------------------------------------------------------
def mod5_rank_pivots(A):
    """rango y pivotes completos sobre F5; devuelve (s, row_ids, col_ids)."""
    m, n = len(A), len(A[0]) if A else 0
    B = [[x % 5 for x in row] for row in A]
    rids = list(range(m))
    cids = list(range(n))
    r = 0
    while r < min(m, n):
        found = None
        for i in range(r, m):
            for j in range(r, n):
                if B[i][j] != 0:
                    found = (i, j)
                    break
            if found:
                break
        if not found:
            break
        bi, bj = found
        B[r], B[bi] = B[bi], B[r]
        rids[r], rids[bi] = rids[bi], rids[r]
        for i in range(m):
            B[i][r], B[i][bj] = B[i][bj], B[i][r]
        cids[r], cids[bj] = cids[bj], cids[r]
        inv = pow(B[r][r], 3, 5)
        B[r] = [(x * inv) % 5 for x in B[r]]
        for i in range(r + 1, m):
            fac = B[i][r]
            if fac:
                B[i] = [(B[i][j] - fac * B[r][j]) % 5 for j in range(n)]
        r += 1
    return r, rids[:r], cids[:r]


def f5_inv(A):
    n = len(A)
    B = [[A[i][j] % 5 for j in range(n)] +
         [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if B[i][c] % 5:
                piv = i
                break
        assert piv is not None, "matriz no invertible mod 5"
        B[c], B[piv] = B[piv], B[c]
        inv = pow(B[c][c], 3, 5)
        B[c] = [(x * inv) % 5 for x in B[c]]
        for i in range(n):
            if i != c and B[i][c] % 5:
                fac = B[i][c]
                B[i] = [(B[i][j] - fac * B[c][j]) % 5 for j in range(n + n)]
    return [[B[i][n + j] % 5 for j in range(n)] for i in range(n)]


def mm5(A, B):
    if not A or not B:
        return []
    m, k = len(A), len(A[0])
    n = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) % 5 for j in range(n)]
            for i in range(m)]


def sub5(A, B):
    return [[(A[i][j] - B[i][j]) % 5 for j in range(len(A[0]))]
            for i in range(len(A))]


def submat(A, rows, cols):
    return [[A[i][j] for j in cols] for i in rows]


def pi_profile(rows, cols):
    """Perfil pi-adico hasta pi^2 usando R/(pi^2) ~ F5[eps]/eps^2."""
    rs, ncols = _remap(rows, cols)
    rq = rango_mod_phi(rs, 11, 8)
    m = len(rs)
    A = [[0] * ncols for _ in range(m)]
    B = [[0] * ncols for _ in range(m)]
    for i, r in enumerate(rs):
        for c, (a, b) in r.items():
            A[i][c] = (2 * a + b) % 5
            B[i][c] = b % 5
    s, r1, c1 = mod5_rank_pivots(A)
    c0 = s
    if s == 0 or s == min(m, ncols):
        c1c = 0 if s == min(m, ncols) else s
        # si s==0, hay que calcular el rango de B directamente (todo pi);
        # en estos bloques s>0.
        if s == 0:
            sB, _, _ = mod5_rank_pivots(B)
            c1c = sB
        res = rq - c0 - c1c
        return {"rq": rq, "c0": c0, "c1": c1c, "residual_ge_2": res}
    r2 = [i for i in range(m) if i not in set(r1)]
    c2 = [j for j in range(ncols) if j not in set(c1)]
    U0 = submat(A, r1, c1)
    U1 = submat(B, r1, c1)
    U0inv = f5_inv(U0)
    U1p = [[(-x) % 5 for x in row] for row in mm5(mm5(U0inv, U1), U0inv)]
    A12 = submat(A, r1, c2)
    B12 = submat(B, r1, c2)
    A21 = submat(A, r2, c1)
    B21 = submat(B, r2, c1)
    A22 = submat(A, r2, c2)
    B22 = submat(B, r2, c2)
    # U^{-1} * (A12 + eps B12)
    P12_0 = mm5(U0inv, A12)
    P12_1 = mm5(U0inv, B12)
    P12_1 = [[(P12_1[i][j] + x) % 5 for j, x in enumerate(mm5(U1p, A12)[i])]
             for i in range(len(P12_1))]
    # S_0 = A22 - A21 P12_0  (debe ser 0)
    S0 = sub5(A22, mm5(A21, P12_0))
    assert all(x == 0 for row in S0 for x in row), "Schur no divisible por pi"
    # S_1 = B22 - (A21 P12_1 + B21 P12_0)
    term = mm5(A21, P12_1)
    term2 = mm5(B21, P12_0)
    S1 = [[(B22[i][j] - term[i][j] - term2[i][j]) % 5
           for j in range(len(c2))] for i in range(len(r2))]
    c1c, _, _ = mod5_rank_pivots(S1) if S1 and S1[0] else (0, [], [])
    res = rq - c0 - c1c
    return {"rq": rq, "c0": c0, "c1": c1c, "residual_ge_2": res}


# ---------------------------------------------------------------------------
# Utilidades de truncacion / bloques
# ---------------------------------------------------------------------------
def analizar_cortado(nombre, V, E, adj, rb, rt, nvf, nrad, phi_mod,
                     base_counts=None):
    n_old = len(rt) - nrad - nvf
    n_old_v = len(V) - 1
    oldcols = set(range(4 * n_old_v))
    cutcols = set(range(4 * n_old_v, 4 * (n_old_v + nrad)))
    allcols = set(range(4 * (n_old_v + nrad)))
    if base_counts is None:
        base_counts, _, _ = perfil_2(rb, set(range(4 * len(V))), phi_mod)
    trunc_counts, rq_t, _ = perfil_2(rt, allcols, phi_mod)
    old_counts, rq_o, _ = perfil_2(rt[:n_old], oldcols, phi_mod)
    vf_counts, rq_v, _ = perfil_2(rt[n_old + nrad:], cutcols, phi_mod)
    radvf_counts, rq_rv, _ = perfil_2(rt[n_old:], cutcols, phi_mod)
    coupling = _diff(trunc_counts, _add(old_counts, radvf_counts))
    ok_k2 = _ok_k2(trunc_counts, old_counts, radvf_counts)
    exact = trunc_counts == _add(old_counts, radvf_counts)
    ok_vf_k2 = _ok_k2(trunc_counts, old_counts, vf_counts)
    res = {
        "base": base_counts,
        "trunc": trunc_counts,
        "old": old_counts,
        "VF": vf_counts,
        "rad_VF": radvf_counts,
        "coupling_old_radVF": coupling,
        "ok_k2_trunc_eq_old_plus_radVF": ok_k2,
        "exact_all_k_trunc_eq_old_plus_radVF": exact,
        "ok_k2_trunc_eq_old_plus_VF": ok_vf_k2,
        "ranks": {
            "rq_VF": rq_v, "rq_radVF": rq_rv,
            "VF_r3": rank_f9(rt[n_old + nrad:]),
            "VF_r5": rank_f5(rt[n_old + nrad:]),
            "radVF_r3": rank_f9(rt[n_old:]),
            "radVF_r5": rank_f5(rt[n_old:]),
        },
        "pi": {
            "VF": pi_profile(rt[n_old + nrad:], cutcols),
            "rad_VF": pi_profile(rt[n_old:], cutcols),
        },
    }
    print("%-18s base=%s trunc=%s old=%s VF=%s radVF=%s coup=%s | k2=%s exact=%s VFk2=%s"
          % (nombre, base_counts, trunc_counts, old_counts, vf_counts,
             radvf_counts, coupling, "OK" if ok_k2 else "FALLO",
             "OK" if exact else "no", "OK" if ok_vf_k2 else "no"))
    print("   ranks VF r3=%d r5=%d | radVF r3=%d r5=%d | pi VF=%s pi radVF=%s"
          % (res["ranks"]["VF_r3"], res["ranks"]["VF_r5"],
             res["ranks"]["radVF_r3"], res["ranks"]["radVF_r5"],
             res["pi"]["VF"], res["pi"]["rad_VF"]))
    return res


def gf4_info(rt, n_old, nrad, nvf, v0):
    allcols = max(c for row in rt for c in row) + 1
    n_old_v = allcols // 4 - nrad
    cutcols = set(range(4 * n_old_v, allcols))
    vf_rows_s, _ = _remap(rt[n_old + nrad:], cutcols)
    rad_rows_s, _ = _remap(rt[n_old:n_old + nrad], cutcols)
    # a listas densas mod2
    def dens(rs, ncols):
        out = []
        for r in rs:
            row = [(0, 0)] * ncols
            for c, (a, b) in r.items():
                row[c] = (a & 1, b & 1)
            out.append(row)
        return out
    vf_rows = dens(vf_rows_s, 4 * nrad)
    rad_rows = dens(rad_rows_s, 4 * nrad)
    rv, _ = f4_rref(vf_rows, 4 * nrad)
    _, qdim, indep_idx, qbasis, _ = f4_quotient(rad_rows, vf_rows, 4 * nrad)
    v0m = coord_mod2(v0)
    h_dim = 4 if all(x == Z4 for x in v0m) else 3
    rad_dots = []
    for r in rad_rows:
        # cada fila radial vive en un bloque de 4; sacar ese vector
        nz = [i // 4 for i in range(len(r)) if r[i] != Z4]
        a = nz[0] if nz else 0
        vec = r[4 * a:4 * a + 4]
        rad_dots.append(f4_dot(vec, v0m))
    vf_dots = [f4_dot(r, ([v0m[k] for _ in range(nrad) for k in range(4)]))
               for r in vf_rows]
    # suma por bloques de cada clase del cociente (covector en F4^4)
    sums = []
    for qrow in qbasis:
        s = [Z4] * 4
        for a in range(nrad):
            for k in range(4):
                s[k] = f4_add(s[k], qrow[4 * a + k])
        sums.append(s)
    if sums:
        sb, _ = f4_rref(sums, 4)
        sum_rank = len(sb)
        sum_all_orth_v0 = all(f4_dot(s, v0m) == Z4 for s in sb)
    else:
        sum_rank = 0
        sum_all_orth_v0 = True
    return {
        "rank_GF4_VF": len(rv),
        "rank_GF4_radVF": len(rv) + qdim,
        "quotient_dim": qdim,
        "indep_rad_indices": indep_idx,
        "radial_dot_v0_zero": sum(1 for x in rad_dots if x == Z4),
        "radial_dot_v0_nonzero": sum(1 for x in rad_dots if x != Z4),
        "VF_dot_v0_all_zero": all(x == Z4 for x in vf_dots),
        "H_dim": h_dim,
        "sum_covector_rank": sum_rank,
        "sum_covectors_orth_v0": sum_all_orth_v0,
        "sum_covectors_span_H": (sum_rank == h_dim and sum_all_orth_v0),
    }


# ---------------------------------------------------------------------------
# 600 / 24
# ---------------------------------------------------------------------------
def orbit_600():
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    typ = {}
    for i, v in enumerate(V6):
        nz = [x for x in v if x != ZERO]
        if len(nz) == 1:
            typ.setdefault("axis", []).append(i)
        elif all(x in (PHI, (-PHI[0], -PHI[1])) for x in v):
            typ.setdefault("half", []).append(i)
        else:
            typ.setdefault("even", []).append(i)
    print("600 orbit sizes:", {k: len(v) for k, v in typ.items()})
    # representantes en coordenadas de comun.py (que son phi*las de la nota
    # original; el cambio por phi es una unidad de Z[phi])
    targets = {
        "axis": ((0, 2), ZERO, ZERO, ZERO),
        "half": (PHI, PHI, PHI, PHI),
        "even": (PHI2, PHI, ONE, ZERO),
    }
    out = {}
    for k, v in targets.items():
        assert v in V6, (k, v)
        idx = V6.index(v)
        assert k in typ and idx in typ[k], (k, idx, typ.get(k))
        out[k] = idx
    return V6, adj6, E6, typ, out


def vertices_24_std():
    V = set()
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.product((-1, 1), repeat=2):
            v = [0, 0, 0, 0]
            v[i], v[j] = a, b
            V.add(tuple(v))
    return sorted(V)


def main():
    out = {
        "probe": "orbitas_600_y_24",
        "K": K,
        "fecha": "2026-12-28",
    }

    # ------------------------------------------------------------------ 600
    V6, adj6, E6, typ, reps6 = orbit_600()
    print("\n=== 600: tres orbitas de v0 ===")
    rb6 = rigidez_pares(V6, E6, primitiva=True)
    pb6, _, _ = perfil_2(rb6, set(range(4 * len(V6))), True)
    print("base 600:", pb6)
    out["600"] = {"orbit_sizes": {k: len(v) for k, v in typ.items()},
                  "base": pb6, "orbitas": {}}
    for nombre, idx in reps6.items():
        v0 = V6[idx]
        nrad = len(adj6[idx])
        T, Te, nvf = truncar_aureo(V6, adj6, E6, idx, 1, 2, (4, 0))
        rt = rigidez_pares(T, Te, primitiva=True)
        nold = len(rt) - nrad - nvf
        res = analizar_cortado("600-" + nombre, V6, E6, adj6, rb6, rt,
                               nvf, nrad, True, pb6)
        res["v0"] = v0
        res["v0_mod2"] = coord_mod2(v0)
        res["vf_gf4"] = gf4_info(rt, nold, nrad, nvf, v0)
        out["600"]["orbitas"][nombre] = res

    # ------------------------------------------------------------------ 24
    print("\n=== 24: tres modelos ===")
    V24 = vertices_24()
    models = []
    Vstd = vertices_24_std()
    models.append(("std_1100", Vstd, 2, (1, 1, 0, 0)))
    models.append(("hurwitz_axis", V24, 4, (2, 0, 0, 0)))
    models.append(("hurwitz_half", V24, 4, (1, 1, 1, 1)))
    out["24"] = {}
    base_cache = {}
    for nombre, V, d2, v0 in models:
        E = aristas_racionales(V, d2)
        adj = [set() for _ in V]
        for i, j in E:
            adj[i].add(j)
            adj[j].add(i)
        assert all(len(a) == 8 for a in adj), (nombre, sorted({len(a) for a in adj}))
        idx = V.index(v0)
        nrad = len(adj[idx])
        T, Te, nvf = truncar_racional(V, adj, E, idx, 1, 2, d2)
        rb = rigidez_racional_enteros(V, E, primitiva=True)
        rt = rigidez_racional_enteros(T, Te, primitiva=True)
        key = (id(V), d2)
        if key not in base_cache:
            base_cache[key], _, _ = perfil_2(rb, set(range(4 * len(V))), False)
        pb = base_cache[key]
        res = analizar_cortado("24-" + nombre, V, E, adj, rb, rt,
                               nvf, nrad, False, pb)
        res["v0"] = v0
        res["vf_gf4"] = gf4_info(rt, len(rt) - nrad - nvf, nrad, nvf, v0)
        out["24"][nombre] = res

    # --------------------------------------------------------- veredicto
    o600 = out["600"]["orbitas"]
    o24 = out["24"]
    verdict = {
        "600_VF_varia_por_orbita": len({json.dumps(o600[k]["VF"], sort_keys=True)
                                       for k in o600}) > 1,
        "600_radVF_k2_recupera_1_2_y_2_3": all(
            all(o600[k]["rad_VF"].get(j, 0) == {2: 1, 3: 2}.get(j, 0)
                for j in range(2, 4)) for k in o600),
        "600_trunc_eq_old_plus_radVF_k_ge_2": all(
            o600[k]["ok_k2_trunc_eq_old_plus_radVF"] for k in o600),
        "600_trunc_eq_old_plus_VF_k_ge_2": all(
            o600[k]["ok_k2_trunc_eq_old_plus_VF"] for k in o600),
        "600_trunc_eq_old_plus_radVF_exact_all_k": all(
            o600[k]["exact_all_k_trunc_eq_old_plus_radVF"] for k in o600),
        "600_c0_c1_varian_por_orbita": len({(o600[k]["trunc"].get(0, 0),
                                              o600[k]["trunc"].get(1, 0))
                                            for k in o600}) > 1,
        "600_pi_sin_pi2_en_radVF": all(
            o600[k]["pi"]["rad_VF"]["residual_ge_2"] == 0 for k in o600),
        "24_radVF_k_ge_2_estable": all(
            o24[k]["ok_k2_trunc_eq_old_plus_radVF"] for k in o24),
        "24_trunc_minus_base_k_ge_2_cero": all(
            all(o24[k]["trunc"].get(j, 0) == o24[k]["base"].get(j, 0)
                for j in range(2, 4)) for k in o24),
    }
    out["veredicto"] = verdict
    print("\nveredicto:", json.dumps(verdict, ensure_ascii=False, sort_keys=True))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    print("resultado ->", OUT)
    if not (verdict["600_trunc_eq_old_plus_radVF_k_ge_2"]
            and verdict["24_radVF_k_ge_2_estable"]):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
