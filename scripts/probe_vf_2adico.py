#!/usr/bin/env python3
"""
probe_vf_2adico.py — localización de los factores 2-ádicos nuevos de la
truncación en el bloque VF (aristas de la figura de vértice sobre las
columnas de corte).

Invariante probado (perfil local 2-ádico, filas primitivas, t = 1/2):
  Para k >= 2,  c_k(trunc) - c_k(base)  ==  c_k(bloque VF)
en los seis politopos: 5, 16, 8, 24, 600 y 120.
El bloque radial (aristas nuevas hacia los puntos de corte) es siempre
unimodular (todas unidades) en los seis casos.
"""
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import (vertices_5, vertices_16, vertices_8, vertices_24,
                   aristas_racionales, truncar_racional, rigidez_racional_enteros,
                   construir_par, truncar_aureo, rigidez_pares, rango_mod_phi)
from smith_2adico import matriz_densa, perfil_local_2adico

K = 6
OUT = os.path.join(ROOT, "resultados", "probe_vf_2adico.json")


def _limpiar(counts):
    return {int(k): int(v) for k, v in counts.items() if int(v)}


def _perfil_sparse(rows, cols, phi_mod=False):
    cols = sorted(cols)
    mp = {c: i for i, c in enumerate(cols)}
    rs = []
    for row in rows:
        d = {mp[c]: v for c, v in row.items() if c in mp}
        if d:
            rs.append(d)
    if phi_mod:
        rq = rango_mod_phi(rs, 11, 8)
    else:
        rq = rango_mod_phi(rs, 1000003, 0)
    Aa, Ab = matriz_densa(rs, len(cols))
    res = perfil_local_2adico(Aa, Ab, K, rankQ=rq)
    return rq, _limpiar(res["counts"])


def _delta(base, trunc):
    keys = sorted(set(base) | set(trunc))
    return {k: trunc.get(k, 0) - base.get(k, 0) for k in keys if trunc.get(k, 0) - base.get(k, 0)}


def _comparar(nombre, base_counts, trunc_counts, vf_counts, rad_counts, n_vf, n_rad, n_cuts):
    delta = _delta(base_counts, trunc_counts)
    new_ge2 = {k: v for k, v in delta.items() if k >= 2 and v}
    vf_ge2 = {k: v for k, v in vf_counts.items() if k >= 2 and v}
    rad_nonunit = {k: v for k, v in rad_counts.items() if k >= 1 and v}
    ok = (new_ge2 == vf_ge2) and (not rad_nonunit)
    print("%-9s base=%s trunc=%s Δ=%s | VF_rows=%d VF_cols=%d VF=%s radial=%s | new>=2=%s vf>=2=%s %s"
          % (nombre, base_counts, trunc_counts, delta, n_vf, 4 * n_cuts,
             vf_counts, rad_counts, new_ge2, vf_ge2, "OK" if ok else "FALLO"))
    return {
        "base_counts": base_counts,
        "trunc_counts": trunc_counts,
        "delta": delta,
        "filas_vf": n_vf,
        "columnas_vf": 4 * n_cuts,
        "vf_counts": vf_counts,
        "radial_counts": rad_counts,
        "nuevos_k_ge_2": new_ge2,
        "vf_k_ge_2": vf_ge2,
        "match_k_ge_2": new_ge2 == vf_ge2,
        "radial_todo_unidades": not rad_nonunit,
        "ok": ok,
    }


def _caso_racional(nombre, V, d2, d2_vf, esperado=None):
    E = aristas_racionales(V, d2)
    adj = [set() for _ in V]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    n_rad = len(adj[0])
    W, newE, n_vf = truncar_racional(V, adj, E, 0, 1, 2, d2_vf)
    rows = rigidez_racional_enteros(W, newE, primitiva=True)
    n_old = len(rows) - n_rad - n_vf
    cuts = list(range(4 * (len(V) - 1), 4 * len(W)))
    _, trunc_counts = _perfil_sparse(rows, set(range(4 * len(W))))
    # perfil base recomputado tambien (barato en racionales)
    rows_b = rigidez_racional_enteros(V, E, primitiva=True)
    _, base_counts = _perfil_sparse(rows_b, set(range(4 * len(V))))
    if esperado:
        assert base_counts == _limpiar(esperado["base"]["counts"]), (nombre, base_counts)
        assert trunc_counts == _limpiar(esperado["trunc"]["counts"]), (nombre, trunc_counts)
    _, vf_counts = _perfil_sparse(rows[n_old + n_rad:], cuts)
    _, rad_counts = _perfil_sparse(rows[n_old:n_old + n_rad], cuts)
    return _comparar(nombre, base_counts, trunc_counts, vf_counts, rad_counts, n_vf, n_rad, len(adj[0]))


def _caso_600(guardado):
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    n_rad = len(adj6[0])
    T6, E6t, n_vf = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    rows = rigidez_pares(T6, E6t, primitiva=True)
    n_old = len(rows) - n_rad - n_vf
    cuts = list(range(4 * (len(V6) - 1), 4 * len(T6)))
    _, trunc_counts = _perfil_sparse(rows, set(range(4 * len(T6))), phi_mod=True)
    _, vf_counts = _perfil_sparse(rows[n_old + n_rad:], cuts, phi_mod=True)
    _, rad_counts = _perfil_sparse(rows[n_old:n_old + n_rad], cuts, phi_mod=True)
    base_counts = _limpiar(guardado["600"]["base"]["counts"])
    assert trunc_counts == _limpiar(guardado["600"]["trunc"]["counts"]), "600 trunc no coincide con el JSON sellado"
    return _comparar("600", base_counts, trunc_counts, vf_counts, rad_counts, n_vf, n_rad, len(adj6[0]))


def _caso_120(guardado):
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    n_rad = len(adj12[0])
    T12, E12t, n_vf = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    rows = rigidez_pares(T12, E12t, primitiva=True)
    n_old = len(rows) - n_rad - n_vf
    cuts = list(range(4 * (len(W12) - 1), 4 * len(T12)))
    _, vf_counts = _perfil_sparse(rows[n_old + n_rad:], cuts, phi_mod=True)
    _, rad_counts = _perfil_sparse(rows[n_old:n_old + n_rad], cuts, phi_mod=True)
    base_counts = _limpiar(guardado["120"]["base"]["counts"])
    trunc_counts = _limpiar(guardado["120"]["trunc"]["counts"])
    return _comparar("120", base_counts, trunc_counts, vf_counts, rad_counts, n_vf, n_rad, len(adj12[0]))


def main():
    with open(os.path.join(ROOT, "resultados", "perfil_2adico_completo.json")) as f:
        guardado = json.load(f)
    casos = {}
    print("=== bloque VF vs. factores nuevos (K=%d, t=1/2, filas primitivas) ===" % K)
    for (nombre, V, d2, d2_vf), esp in zip((
            ("5-celda", vertices_5(), None, 2),
            ("16-celda", vertices_16(), 2, 2),
            ("8-celda", vertices_8(), 4, 8),
            ("24-celda", vertices_24(), 4, 4)),
            guardado["racionales"]):
        casos[nombre] = _caso_racional(nombre, V, d2, d2_vf, esp)
    casos["600"] = _caso_600(guardado)
    casos["120"] = _caso_120(guardado)
    todo_ok = all(c["ok"] for c in casos.values())
    inv = ("Para k >= 2: c_k(truncado) - c_k(base) = c_k(bloque VF) en los seis "
           "politopos; el bloque radial es todo unidades. El bloque VF son las "
           "aristas de la figura de vértice sobre las 4*deg(V0) columnas de corte.")
    salida = {
        "probe": "vf_2adico_localizacion",
        "K": K,
        "cortes": "t=1/2",
        "normalizacion": "filas primitivas",
        "casos": casos,
        "invariante": inv,
        "todo_ok": todo_ok,
    }
    with open(OUT, "w") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    print("INVARIANTE:", "OK" if todo_ok else "FALLO")
    print("resultado ->", OUT)
    if not todo_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
