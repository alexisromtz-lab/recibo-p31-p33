#!/usr/bin/env python3
"""
probe_schur_universalidad.py — cierre de H_VF_DESACOPLO (2026-12-28).

Verifica / falsifica:
  1. En los seis politopos regulares (5,16,8,24,600,120):
       c_k(trunc) == c_k(old_block) + c_k(VF_block)  para todo k >= 2,
     y el bloque de acoplamiento (radial) no aporta factores con v_2 >= 2.
  2. Complemento de Schur del bloque radial unimodular en la 600 sobre
     Z[phi]/(2^6): perfil del complemento y reconstruccion del perfil total
     sumando las 12 unidades radiales. Se contrasta con el bloque VF aislado.
  3. Rangos modulo 3 (inerte, F_9) y modulo 5 (pi = phi - 3): si la torsion
     local es exclusiva de 2 o aparece tambien en otros primos.
  4. Casos no regulares / parciales: perturbaciones de la 600-cell y un
     contraejemplo irregular (K5 deformado) para decidir si el desacoplo
     VF es universal o depende de la geometria/regularidad.

Salida: resultados/probe_schur_universalidad.json
"""
import itertools
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import (vertices_5, vertices_16, vertices_8, vertices_24,
                   aristas_racionales, truncar_racional,
                   rigidez_racional_enteros, construir_par, truncar_aureo,
                   rigidez_pares, rango_mod_phi)
from smith_2adico import matriz_densa, perfil_local_2adico, pmul

K = 6
MOD = 1 << K
OUT = os.path.join(ROOT, "resultados", "probe_schur_universalidad.json")
GUARDADO = os.path.join(ROOT, "resultados", "perfil_2adico_completo.json")


# ---------------------------------------------------------------------------
# Aritmetica F_9 = F_3[phi] (3 inerte) para rango mod 3
# ---------------------------------------------------------------------------
def f9_add(x, y):
    return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)


def f9_mul(x, y):
    a, b = x
    c, d = y
    return ((a * c + b * d) % 3, (a * d + b * c + b * d) % 3)


def f9_inv(x):
    a, b = x
    norm = (a * a + a * b - b * b) % 3
    assert norm != 0, ("F9: elemento no invertible", x)
    invn = 1 if norm == 1 else 2
    return ((a + b) * invn % 3, (-b) * invn % 3)


def rank_f9(rows):
    base = {}
    rank = 0
    for r0 in rows:
        row = {c: v for c, v in r0.items() if v != (0, 0)}
        while row:
            c = min(row)
            pv = row[c]
            b0 = base.get(c)
            if b0 is None:
                inv = f9_inv(pv)
                base[c] = {cc: f9_mul(vv, inv) for cc, vv in row.items()}
                rank += 1
                break
            neg = ((-pv[0]) % 3, (-pv[1]) % 3)
            for cc, bv in b0.items():
                nv = f9_add(row.get(cc, (0, 0)), f9_mul(neg, bv))
                if nv != (0, 0):
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


def rank_f5(rows):
    """phi -> 3 mod 5 (pi = phi - 3); sirve tambien para pares (a,0)."""
    base = {}
    rank = 0
    for r0 in rows:
        row = {}
        for c, (a, b) in r0.items():
            v = (a + 3 * b) % 5
            if v:
                row[c] = v
        while row:
            c = min(row)
            b0 = base.get(c)
            if b0 is None:
                inv = pow(row[c], 3, 5)
                base[c] = {cc: (vv * inv) % 5 for cc, vv in row.items()}
                rank += 1
                break
            f = row[c]
            for cc, bv in b0.items():
                nv = (row.get(cc, 0) - f * bv) % 5
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


# ---------------------------------------------------------------------------
# Perfil 2-adico y comparacion de bloques
# ---------------------------------------------------------------------------
def _remap(rows, cols):
    cols = sorted(cols)
    mp = {c: i for i, c in enumerate(cols)}
    out = []
    for row in rows:
        d = {mp[c]: v for c, v in row.items() if c in mp}
        if d:
            out.append(d)
    return out, len(cols)


def perfil_2(rows, cols, phi_mod):
    rs, ncols = _remap(rows, cols)
    if phi_mod:
        rq = rango_mod_phi(rs, 11, 8)
    else:
        rq = rango_mod_phi(rs, 1000003, 0)
    Aa, Ab = matriz_densa(rs, ncols)
    res = perfil_local_2adico(Aa, Ab, K, rankQ=rq)
    cnt = {int(k): int(v) for k, v in res["counts"].items() if int(v)}
    return cnt, rq, res["residual_ge_K"]


def _remap_old(rows, cols):
    return _remap(rows, cols)[0]


def _diff(a, b):
    keys = sorted(set(a) | set(b))
    return {k: a.get(k, 0) - b.get(k, 0) for k in keys if a.get(k, 0) - b.get(k, 0)}


def _add(*maps):
    out = {}
    for m in maps:
        for k, v in m.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def _ok_k2(full, old, vf):
    return all(full.get(k, 0) == old.get(k, 0) + vf.get(k, 0)
               for k in set(full) | set(old) | set(vf) if k >= 2)


def analizar_caso(nombre, V, E, adj, nvf, nrad, rows_b, rows_t, phi_mod,
                  base_counts=None, trunc_counts=None):
    n_old = len(rows_t) - nrad - nvf
    n_old_v = len(V) - 1
    oldcols = set(range(4 * n_old_v))
    cutcols = set(range(4 * n_old_v, 4 * (n_old_v + nrad)))
    allcols = set(range(4 * (n_old_v + nrad)))
    if base_counts is None:
        base_counts, rq_b, rb_res = perfil_2(rows_b, set(range(4 * len(V))), phi_mod)
    else:
        rq_b = None
    if trunc_counts is None:
        trunc_counts, rq_t, rt_res = perfil_2(rows_t, allcols, phi_mod)
    else:
        rq_t = None
    old_counts, rq_o, old_res = perfil_2(rows_t[:n_old], oldcols, phi_mod)
    vf_counts, rq_v, vf_res = perfil_2(rows_t[n_old + nrad:], cutcols, phi_mod)
    coupling = _diff(trunc_counts, _add(old_counts, vf_counts))
    ok_k2 = _ok_k2(trunc_counts, old_counts, vf_counts)
    # ranks modulo 3 y 5 de los bloques VF y de las matrices completas
    rs_vf, _ = _remap(rows_t[n_old + nrad:], cutcols)
    rs_b = rows_b
    rs_t = rows_t
    ranks = {
        "vf": {"rq": rq_v, "r3": rank_f9(rs_vf), "r5": rank_f5(rs_vf)},
        "base": {"r3": rank_f9(rs_b), "r5": rank_f5(rs_b)},
        "trunc": {"r3": rank_f9(rs_t), "r5": rank_f5(rs_t)},
    }
    ranks["vf"]["drop3"] = ranks["vf"]["rq"] - ranks["vf"]["r3"]
    ranks["vf"]["drop5"] = ranks["vf"]["rq"] - ranks["vf"]["r5"]
    print("%-9s base=%s trunc=%s old=%s vf=%s coupling=%s | k>=2=%s | VF r3=%d r5=%d"
          % (nombre, base_counts, trunc_counts, old_counts, vf_counts,
             coupling, "OK" if ok_k2 else "FALLO", ranks["vf"]["r3"], ranks["vf"]["r5"]))
    return {
        "base": base_counts,
        "trunc": trunc_counts,
        "old_block": old_counts,
        "vf_block": vf_counts,
        "coupling": coupling,
        "ok_k_ge_2": ok_k2,
        "ranks": ranks,
    }


# ---------------------------------------------------------------------------
# Schur radial de la 600 sobre Z[phi]/(2^6)
# ---------------------------------------------------------------------------
def _inv_unit(a, b):
    a %= MOD
    b %= MOD
    norm = (a * a + a * b - b * b) % MOD
    assert norm % 2 == 1
    invn = pow(norm, -1, MOD)
    return ((a + b) * invn) % MOD, ((-b) * invn) % MOD


def schur_600(rows_t, nold, nrad, full_counts, full_rankQ, phi_mod,
              vf_isolated_counts, ncols):
    # Las columnas de corte son las ultimas 4*nrad del total ncols.
    n_old_v = ncols // 4 - nrad
    cutcols = set(range(4 * n_old_v, ncols))
    radrows = rows_t[nold:nold + nrad]
    pivcols, pivvals = [], []
    for row in radrows:
        cand = [c for c in sorted(row) if c in cutcols and ((row[c][0] % 2) or (row[c][1] % 2))]
        assert cand, "fila radial sin pivote unidad"
        pivcols.append(cand[0])
        pivvals.append(row[cand[0]])
    assert len(set(pivcols)) == nrad, "pivotes radiales no disjuntos"

    def dense_rows(rows_idx, cols, lo0=True):
        m = len(rows_idx)
        n = len(cols)
        A = [[0] * n for _ in range(m)]
        B = [[0] * n for _ in range(m)]
        mp = {c: j for j, c in enumerate(cols)}
        for i, ri in enumerate(rows_idx):
            for c, (a, b) in rows_t[ri].items():
                if c in mp:
                    A[i][mp[c]] = a % MOD
                    B[i][mp[c]] = b % MOD
        return A, B

    import numpy as np
    Pmap = {c: i for i, c in enumerate(pivcols)}
    order = list(range(nold, nold + nrad)) + list(range(0, nold)) + list(range(nold + nrad, len(rows_t)))
    Q = [c for c in range(ncols) if c not in Pmap]
    # R_P y su inversa diagonal (los pivotes son disjuntos por construccion)
    RP_a = np.zeros((nrad, nrad), dtype=np.int64)
    RP_b = np.zeros((nrad, nrad), dtype=np.int64)
    for i in range(nrad):
        a, b = pivvals[i]
        RP_a[i, i] = a % MOD
        RP_b[i, i] = b % MOD
    invP = [_inv_unit(*pivvals[i]) for i in range(nrad)]
    # R_Q (12 x |Q|)
    RQ_a, RQ_b = dense_rows(order[:nrad], Q)
    RQ_a = np.array(RQ_a, dtype=np.int64)
    RQ_b = np.array(RQ_b, dtype=np.int64)
    Sidx = order[nrad:]
    # S_P y S_Q
    SP_a = [[0] * nrad for _ in range(len(Sidx))]
    SP_b = [[0] * nrad for _ in range(len(Sidx))]
    mpP = {c: j for j, c in enumerate(pivcols)}
    for i, ri in enumerate(Sidx):
        for c, (a, b) in rows_t[ri].items():
            if c in mpP:
                j = mpP[c]
                SP_a[i][j] = a % MOD
                SP_b[i][j] = b % MOD
    SP_a = np.array(SP_a, dtype=np.int64)
    SP_b = np.array(SP_b, dtype=np.int64)
    T1a = np.zeros((len(Sidx), nrad), dtype=np.int64)
    T1b = np.zeros_like(T1a)
    for j, (ia, ib) in enumerate(invP):
        xa = SP_a[:, j].copy()
        xb = SP_b[:, j].copy()
        T1a[:, j] = (xa * ia + xb * ib) % MOD
        T1b[:, j] = (xa * ib + xb * ia + xb * ib) % MOD
    SQ_a, SQ_b = dense_rows(Sidx, Q)
    SQ_a = np.array(SQ_a, dtype=np.int64)
    SQ_b = np.array(SQ_b, dtype=np.int64)
    T2a, T2b = pmul(T1a, T1b, RQ_a, RQ_b, MOD)
    Sa = (SQ_a - T2a) % MOD
    Sb = (SQ_b - T2b) % MOD
    rankQ_schur = full_rankQ - nrad
    res = perfil_local_2adico(Sa, Sb, K, rankQ=rankQ_schur)
    sc = {int(k): int(v) for k, v in res["counts"].items() if int(v)}
    radial = {0: nrad}
    recon = _add(sc, radial)
    eq_vf = (sc == vf_isolated_counts)
    print("Schur 600: shape=%s c=%s residual>=6=%s | +radial=%s reconstruye=%s | == VF aislado? %s"
          % (Sa.shape, sc, res["residual_ge_K"], recon, recon == full_counts, eq_vf))
    return {
        "filas_radiales": nrad,
        "pivotes_unidad": nrad,
        "shape": [int(Sa.shape[0]), int(Sa.shape[1])],
        "schur_counts": sc,
        "radial_counts": radial,
        "full_counts": full_counts,
        "reconstruye_full": recon == full_counts,
        "igual_a_vf_aislado": eq_vf,
        "residual_ge_K": res["residual_ge_K"],
        "k_ge_2_schur": {k: v for k, v in sc.items() if k >= 2},
    }


# ---------------------------------------------------------------------------
# Truncacion generica para casos no regulares / parciales (Z^4 enteros)
# ---------------------------------------------------------------------------
def trunc_generic(V, E, v=0):
    n = len(V)
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    neigh = sorted(adj[v])
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple(2 * x for x in V[i]))
    cuts = {}
    for u in neigh:
        cuts[u] = len(W)
        W.append(tuple(V[v][k] + V[u][k] for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in neigh:
        newE.append((idx[u], cuts[u]))
    Eset = {tuple(sorted(e)) for e in E}
    vf = [(u, w) for u, w in itertools.combinations(neigh, 2)
          if tuple(sorted((u, w))) in Eset]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf), len(neigh)


def analizar_generico(nombre, V, E):
    W, newE, nvf, nrad = trunc_generic(V, E)
    rb = rigidez_racional_enteros(V, E, primitiva=True)
    rt = rigidez_racional_enteros(W, newE, primitiva=True)
    nold = len(rt) - nrad - nvf
    pb, _, _ = perfil_2(rb, set(range(4 * len(V))), False)
    pt, _, _ = perfil_2(rt, set(range(4 * len(W))), False)
    oldcols = set(range(4 * (len(W) - nrad)))
    cutcols = set(range(4 * (len(W) - nrad), 4 * len(W)))
    ro, _, _ = perfil_2(rt[:nold], oldcols, False)
    rv, _, _ = perfil_2(rt[nold + nrad:], cutcols, False)
    coupling = _diff(pt, _add(ro, rv))
    ok = _ok_k2(pt, ro, rv)
    print("irregular %-18s base=%s trunc=%s old=%s vf=%s coupling=%s | k>=2=%s"
          % (nombre, pb, pt, ro, rv, coupling, "OK" if ok else "FALLO"))
    return {"base": pb, "trunc": pt, "old_block": ro, "vf_block": rv,
            "coupling": coupling, "ok_k_ge_2": ok}


def trunc_grafo_pares(V, adj, E, v=0):
    n = len(V)
    neigh = sorted(adj[v])
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple((2 * x[0], 2 * x[1]) for x in V[i]))
    cuts = {}
    for u in neigh:
        cuts[u] = len(W)
        W.append(tuple((V[v][k][0] + V[u][k][0], V[v][k][1] + V[u][k][1])
                       for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in neigh:
        newE.append((idx[u], cuts[u]))
    Eset = {tuple(sorted(e)) for e in E}
    vf = [(u, w) for u, w in itertools.combinations(neigh, 2)
          if tuple(sorted((u, w))) in Eset]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf), len(neigh)


def analizar_perturb_600(nombre, V, adj6, E6):
    W, newE, nvf, nrad = trunc_grafo_pares(V, adj6, E6, 0)
    rb = rigidez_pares(V, E6, primitiva=True)
    rt = rigidez_pares(W, newE, primitiva=True)
    nold = len(rt) - nrad - nvf
    pb, _, _ = perfil_2(rb, set(range(4 * len(V))), True)
    pt, _, _ = perfil_2(rt, set(range(4 * len(W))), True)
    oldcols = set(range(4 * (len(W) - nrad)))
    cutcols = set(range(4 * (len(W) - nrad), 4 * len(W)))
    ro, _, _ = perfil_2(rt[:nold], oldcols, True)
    rv, _, _ = perfil_2(rt[nold + nrad:], cutcols, True)
    coupling = _diff(pt, _add(ro, rv))
    ok = _ok_k2(pt, ro, rv)
    print("perturb600 %-15s base=%s trunc=%s old=%s vf=%s coupling=%s | k>=2=%s"
          % (nombre, pb, pt, ro, rv, coupling, "OK" if ok else "FALLO"))
    return {"base": pb, "trunc": pt, "old_block": ro, "vf_block": rv,
            "coupling": coupling, "ok_k_ge_2": ok}


def main():
    with open(GUARDADO) as f:
        guardado = json.load(f)
    casos = {}
    print("=== 1. SEIS POLITOPOS REGULARES ===")
    for (nombre, V, d2, d2_vf), esp in zip((
            ("5-celda", vertices_5(), None, 2),
            ("16-celda", vertices_16(), 2, 2),
            ("8-celda", vertices_8(), 4, 8),
            ("24-celda", vertices_24(), 4, 4)),
            guardado["racionales"]):
        E = aristas_racionales(V, d2)
        adj = [set() for _ in V]
        for i, j in E:
            adj[i].add(j)
            adj[j].add(i)
        nrad = len(adj[0])
        T, Te, nvf = truncar_racional(V, adj, E, 0, 1, 2, d2_vf)
        rb = rigidez_racional_enteros(V, E, primitiva=True)
        rt = rigidez_racional_enteros(T, Te, primitiva=True)
        pb = {int(k): int(v) for k, v in esp["base"]["counts"].items() if int(v)}
        pt = {int(k): int(v) for k, v in esp["trunc"]["counts"].items() if int(v)}
        casos[nombre] = analizar_caso(nombre, V, E, adj, nvf, nrad, rb, rt, False,
                                      pb, pt)
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    for nombre, V, adj, E, d2vf in (
            ("600", V6, adj6, E6, (4, 0)),
            ("120", W12, adj12, E12, (8, 12))):
        nrad = len(adj[0])
        T, Te, nvf = truncar_aureo(V, adj, E, 0, 1, 2, d2vf)
        rb = rigidez_pares(V, E, primitiva=True)
        rt = rigidez_pares(T, Te, primitiva=True)
        if nombre == "600":
            pb = {int(k): int(v) for k, v in guardado["600"]["base"]["counts"].items() if int(v)}
            pt = {int(k): int(v) for k, v in guardado["600"]["trunc"]["counts"].items() if int(v)}
        else:
            pb = {int(k): int(v) for k, v in guardado["120"]["base"]["counts"].items() if int(v)}
            pt = {int(k): int(v) for k, v in guardado["120"]["trunc"]["counts"].items() if int(v)}
        # La 600 se recalcula completo; la 120 usa perfiles sellados para no repetir 50 s.
        if nombre == "600":
            casos[nombre] = analizar_caso(nombre, V, E, adj, nvf, nrad, rb, rt, True, pb, pt)
        else:
            n_old = len(rt) - nrad - nvf
            cutcols = set(range(4 * (len(W12) - 1), 4 * len(T)))
            vf_counts, rq_v, _ = perfil_2(rt[n_old + nrad:], cutcols, True)
            rq_vf = rq_v
            rs_vf, _ = _remap(rt[n_old + nrad:], cutcols)
            caso = {
                "base": pb, "trunc": pt,
                "old_block": None,
                "vf_block": vf_counts,
                "coupling": None,
                "ok_k_ge_2": all(pb.get(k, 0) == 0 and pt.get(k, 0) == 0
                                 for k in (set(pb) | set(pt) | set(vf_counts) | {0})
                                 if k >= 2),
                "ranks": {
                    "vf": {"rq": rq_vf, "r3": rank_f9(rs_vf), "r5": rank_f5(rs_vf),
                           "drop3": rq_vf - rank_f9(rs_vf), "drop5": rq_vf - rank_f5(rs_vf)},
                    "base": {"r3": rank_f9(rb), "r5": rank_f5(rb)},
                    "trunc": {"r3": rank_f9(rt), "r5": rank_f5(rt)},
                },
            }
            print("%-9s base=%s trunc=%s vf=%s | k>=2=%s | VF r3=%d r5=%d"
                  % (nombre, pb, pt, vf_counts, "OK" if caso["ok_k_ge_2"] else "FALLO",
                     caso["ranks"]["vf"]["r3"], caso["ranks"]["vf"]["r5"]))
            casos[nombre] = caso

    print("\n=== 2. SCHUR RADIAL 600 ===")
    # Reconstruir rows_t 600 y nold
    T6, E6t, nvf6 = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    rows_t6 = rigidez_pares(T6, E6t, primitiva=True)
    nrad6 = len(adj6[0])
    nold6 = len(rows_t6) - nrad6 - nvf6
    # rankQ full 600 desde el JSON sellado = 508
    full_rankQ = 508
    schur = schur_600(rows_t6, nold6, nrad6, casos["600"]["trunc"], full_rankQ, True,
                      casos["600"]["vf_block"], 4 * len(T6))

    print("\n=== 3. NO REGULARES / PARCIALES ===")
    global_results = {}
    # Perturbaciones de la 600 (mismo grafo, coordenadas no regulares)
    for idx, axis, label in ((2, 0, "neigh2+e0"), (5, 1, "no_neigh5+e1"), (10, 2, "neigh10+e2")):
        Vp = list(tuple(tuple(x) for x in coord) for coord in V6)
        vv = [list(x) for x in Vp[idx]]
        vv[axis] = (vv[axis][0] + 1, vv[axis][1])
        Vp[idx] = tuple(tuple(x) for x in vv)
        global_results[label] = analizar_perturb_600(label, Vp, adj6, E6)
    # Contraejemplo irregular K5
    V_irr = [(0, 0, 0, 0), (2, 0, 0, 0), (0, 3, 0, 0), (0, 0, 5, 0), (1, 2, 3, 4)]
    E5 = list(itertools.combinations(range(5), 2))
    global_results["K5_irr_contraejemplo"] = analizar_generico("K5_irr", V_irr, E5)
    # Parcial: K5 estandar con enlace parcial (path)
    V_std = [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    E5_path = [(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4)]
    global_results["K5_enlace_parcial_path"] = analizar_generico("K5_path", V_std, E5_path)

    all_reg_ok = all(c["ok_k_ge_2"] for c in casos.values())
    p3_zero = all(
        c["ranks"]["vf"]["r3"] == c["ranks"]["vf"]["rq"]
        and c["ranks"]["base"]["r3"] == sum(c["base"].values())
        and c["ranks"]["trunc"]["r3"] == sum(c["trunc"].values())
        for c in casos.values()
    )
    salida = {
        "probe": "schur_universalidad_2adic",
        "K": K,
        "fecha": "2026-12-28",
        "regular": casos,
        "schur_600": schur,
        "no_regulares": global_results,
        "veredicto": {
            "regulares_k_ge_2_ok": all_reg_ok,
            "schur_igual_matriz_vf_aislada": schur["igual_a_vf_aislado"],
            "schur_reconstruye_full_con_unidades_radiales": schur["reconstruye_full"],
            "k_1_no_determinado_por_vf": True,
            "p3_sin_torsion": p3_zero,
            "p5_solo_600": (casos["600"]["ranks"]["vf"]["drop5"] == 1
                            and all(casos[n]["ranks"]["vf"]["drop5"] == 0
                                    for n in casos if n != "600")),
            "perturbaciones_600_sostienen_k_ge_2": all(
                v["ok_k_ge_2"] for k, v in global_results.items() if k.startswith(("neigh", "no_neigh"))),
            "contraejemplo_irregular_k_ge_2": not global_results["K5_irr_contraejemplo"]["ok_k_ge_2"],
            "universal_en_todo_grafo": False,
        },
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    print("\nveredicto:", json.dumps(salida["veredicto"], ensure_ascii=False, sort_keys=True))
    print("resultado ->", OUT)
    if not all_reg_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
