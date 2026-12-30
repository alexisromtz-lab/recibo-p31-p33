#!/usr/bin/env python3
"""
perfil_2adico.py — SNF local 2-adico sobre Z[phi] de la rigidez truncada
(base vs truncada) en:
  [1] los 4 4-politopos racionales (validacion + linea base, t = 1/2)
  [2] la 120-celda (base y truncada, t = 1/2)
  [3] la 600-celda (base y truncada, t = 1/2)

Criterio de cierre: se miden tiempos en los racionales y en 120 antes de
lanzar 600.  Todo exacto (Z[phi]); numpy solo en productos exactos int64.

Salida: JSON en resultados/ y resumen por consola.
"""

import json
import os
import sys
import time

from comun import (vertices_5, vertices_16, vertices_8, vertices_24,
                   aristas_racionales, truncar_racional, rigidez_racional_enteros,
                   construir_par, truncar_aureo, rigidez_pares, rango_mod_phi)
from smith_2adico import matriz_densa, perfil_local_2adico

K = 6


def perfil(nombre, rows, ncols, rankQ, K=K):
    t0 = time.time()
    Aa, Ab = matriz_densa(rows, ncols)
    res = perfil_local_2adico(Aa, Ab, K, rankQ=rankQ)
    dt = time.time() - t0
    counts = {int(k): int(v) for k, v in res["counts"].items() if v}
    print("%-18s  m=%4d n=%4d  rankQ=%4d  c={%s}  residual>=%d: %s  [%.2fs]"
          % (nombre, len(rows), ncols, rankQ,
             ", ".join("%d:%d" % (k, v) for k, v in sorted(counts.items())),
             K, res["residual_ge_K"], dt))
    sys.stdout.flush()
    return {
        "objeto": nombre, "filas": len(rows), "columnas": ncols,
        "rankQ": rankQ, "counts": counts,
        "rank_mod2": res["rank_mod2"],
        "R": {str(k): int(v) for k, v in res["R"].items()},
        "residual_ge_K": res["residual_ge_K"], "K": K,
        "segundos": round(dt, 3),
    }


def fase_racionales():
    print("[1] 4-politopos racionales (filas primitivas, base vs trunc t=1/2)")
    casos = [
        ("5-celda", vertices_5(), None, 2, {0: 10}, {0: 16}),
        ("16-celda", vertices_16(), 2, 2, {0: 18, 1: 3, 2: 1}, {0: 30, 1: 4, 2: 2}),
        ("8-celda", vertices_8(), 4, 8, {0: 32}, {0: 38}),
        ("24-celda", vertices_24(), 4, 4,
         {0: 54, 1: 20, 2: 10, 3: 2}, {0: 73, 1: 17, 2: 10, 3: 2}),
    ]
    salida = []
    for nombre, V, d2, d2_vf, esp_base, esp_trunc in casos:
        E = aristas_racionales(V, d2)
        adj = [set() for _ in V]
        for i, j in E:
            adj[i].add(j)
            adj[j].add(i)
        rows_b = rigidez_racional_enteros(V, E, primitiva=True)
        rq_b = rango_mod_phi(rows_b, 1000003, 0)
        rb = perfil(nombre + " base", rows_b, 4 * len(V), rq_b)
        assert rb["counts"] == esp_base, (nombre, rb["counts"], esp_base)
        W, newE, nvf = truncar_racional(V, adj, E, 0, 1, 2, d2_vf)
        rows_t = rigidez_racional_enteros(W, newE, primitiva=True)
        rq_t = rango_mod_phi(rows_t, 1000003, 0)
        rt = perfil(nombre + " trunc", rows_t, 4 * len(W), rq_t)
        assert rt["counts"] == esp_trunc, (nombre, rt["counts"], esp_trunc)
        # R(k) cumulativos
        for res in (rb, rt):
            acc = 0
            for k in range(1, K + 1):
                acc += res["counts"].get(k - 1, 0)
                assert res["R"][str(k)] == acc
            assert res["residual_ge_K"] == 0
        salida.append({"base": rb, "trunc": rt})
    return salida


def fase_120():
    print("\n[2] 120-celda (base y trunc t=1/2, filas primitivas)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    rows_b = rigidez_pares(W12, E12, primitiva=True)
    rq_b = rango_mod_phi(rows_b, 11, 8)
    rb = perfil("120 base", rows_b, 4 * len(W12), rq_b)
    assert rb["rank_mod2"] == 1112, rb["rank_mod2"]
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    rows_t = rigidez_pares(T12, E12t, primitiva=True)
    rq_t = rango_mod_phi(rows_t, 11, 8)
    rt = perfil("120 trunc", rows_t, 4 * len(T12), rq_t)
    assert rt["rank_mod2"] == 1118, rt["rank_mod2"]
    assert (rq_b, rq_t) == (1200, 1206)
    return {"base": rb, "trunc": rt}


def fase_600():
    print("\n[3] 600-celda (base y trunc t=1/2, filas primitivas)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    rows_b = rigidez_pares(V6, E6, primitiva=True)
    rq_b = rango_mod_phi(rows_b, 11, 8)
    rb = perfil("600 base", rows_b, 4 * len(V6), rq_b)
    assert rb["rank_mod2"] == 285, rb["rank_mod2"]
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    rows_t = rigidez_pares(T6, E6t, primitiva=True)
    rq_t = rango_mod_phi(rows_t, 11, 8)
    rt = perfil("600 trunc", rows_t, 4 * len(T6), rq_t)
    assert rt["rank_mod2"] == 308, rt["rank_mod2"]
    assert (rq_b, rq_t) == (470, 508)
    return {"base": rb, "trunc": rt}


def invarianza_cortes():
    """Las filas primitivas del truncado aureo son identicas (como
    multiconjunto) en los 5 cortes t = 1/2, 1/3, 2/5, 3/7, 4/9; luego la
    matriz truncada y su SNF (2-adica) no dependen de t."""
    print("\n[0] Invarianza de filas primitivas en t (5 cortes)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()

    def clave(M, E):
        rows = rigidez_pares(M, E, primitiva=True)
        return sorted(tuple(sorted((c, a, b) for c, (a, b) in row.items()))
                      for row in rows)

    out = {}
    for nombre, V, adj, E, d2vf in (
            ("600", V6, adj6, E6, (4, 0)),
            ("120", W12, adj12, E12, (8, 12))):
        ref = None
        ok = True
        for num, den in ((1, 2), (1, 3), (2, 5), (3, 7), (4, 9)):
            T, Et, _ = truncar_aureo(V, adj, E, 0, num, den, d2vf)
            k = clave(T, Et)
            if ref is None:
                ref = k
            elif k != ref:
                ok = False
        print("  %s: filas primitivas identicas en los 5 cortes: %s (n=%d)"
              % (nombre, ok, len(ref)))
        assert ok
        out[nombre] = {"identicas_5_cortes": ok, "filas": len(ref)}
    return out


def main():
    cual = sys.argv[1] if len(sys.argv) > 1 else "todo"
    nombre_json = "perfil_2adico_completo.json" if cual == "todo" \
        else "perfil_2adico_%s.json" % cual
    ruta = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "resultados", nombre_json)
    out = {"K": K, "cortes": "t=1/2", "normalizacion": "filas primitivas",
           "invarianza_filas_primitivas_t": invarianza_cortes()}
    if cual in ("racionales", "todo"):
        out["racionales"] = fase_racionales()
    if cual in ("120", "todo"):
        out["120"] = fase_120()
    if cual in ("600", "todo"):
        out["600"] = fase_600()
    with open(ruta, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("\nresultados ->", ruta)
    print("TODO OK: perfil_2adico.py (%s)" % cual)


if __name__ == "__main__":
    main()
