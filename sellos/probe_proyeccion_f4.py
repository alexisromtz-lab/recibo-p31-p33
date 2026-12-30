#!/usr/bin/env python3
"""
probe_proyeccion_f4.py — §2.9: sombra proyectiva módulo 2 sobre F4.

Z[phi]/(2) ≅ F4 (phi^2 + phi + 1 = 0). Cada vértice se reduce a un punto
de PG(3,4) o a la fibra cero. El script mide:
  - fibra cero, puntos proyectivos distintos y multiplicidades;
  - rango sobre F4, productos internos (dot), normas q;
  - configuración de incidencia (recta PG(1,4), cuadrilátero completo, marco);
  - cociente de colores proyectivos sobre las aristas;
  - imagen proyectiva de las 3 órbitas de la 600, 2 órbitas Hurwitz de la 24
    y las 7 familias de la 120.

Salida: resultados/probe_proyeccion_f4.json
"""
import collections
import itertools
import json
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import (
    ZERO, PHI, construir_par, vertices_5, vertices_16, vertices_24,
)

OUT = os.path.join(ROOT, "resultados", "probe_proyeccion_f4.json")

Z4 = (0, 0)
ONE4 = (1, 0)


def fadd(a, b):
    return ((a[0] + b[0]) & 1, (a[1] + b[1]) & 1)


def fmul(a, b):
    return ((a[0] * b[0] + a[1] * b[1]) & 1,
            (a[0] * b[1] + a[1] * b[0] + a[1] * b[1]) & 1)


def finv(a):
    for b in ((1, 0), (0, 1), (1, 1)):
        if fmul(a, b) == ONE4:
            return b
    return None


def f4dot(u, v):
    s = Z4
    for a, b in zip(u, v):
        s = fadd(s, fmul(a, b))
    return s


def f4q(u):
    return f4dot(u, u)


def red2(v):
    return tuple(((c[0] & 1), (c[1] & 1)) for c in v)


def pkey(v):
    for x in v:
        if x != Z4:
            inv = finv(x)
            return tuple(fmul(c, inv) for c in v)
    return None


def sym(c):
    return "0" if c == Z4 else ("1" if c == ONE4 else ("w" if c == (0, 1) else "w2"))


def pstr(k):
    if k is None:
        return "Z"
    return "".join(sym(c) for c in k)


def rk4(vecs):
    A = [list(r) for r in vecs]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != Z4), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = finv(A[r][c])
        A[r] = [fmul(x, inv) for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != Z4:
                f = A[i][c]
                A[i] = [fadd(A[i][j], fmul(f, A[r][j])) for j in range(n)]
        r += 1
    return r


def to_pairs(V):
    if isinstance(V[0][0], tuple):
        return [tuple(tuple(x) for x in v) for v in V]
    return [tuple((x, 0) for x in v) for v in V]


def edge_set(V, d2):
    out = []
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if sum((V[i][k][0] - V[j][k][0]) ** 2
                   for k in range(4)) == d2:
                out.append((i, j))
    return out


def classify(r):
    if r["puntos_proyectivos"] == 5 and r["rango_F4"] == 2 \
            and r["dots_entre_puntos"] == {"0": 10}:
        return "recta_isotropa_PG(1,4)"
    if r["puntos_proyectivos"] == 6 and r["rango_F4"] == 3 \
            and r["trios_colineales"] == 4:
        return "cuadrilatero_completo_PG(2,4)"
    if r["puntos_proyectivos"] == 4 and r["rango_F4"] == 4 \
            and r["dots_entre_puntos"] == {"0": 6} \
            and r["normas_q"] == {"1": 4}:
        if r["fibra_cero"] > 0:
            return "marco_ortogonal_mas_cero"
        return "marco_ortogonal_PG(3,4)"
    if r["puntos_proyectivos"] == 1:
        if r["normas_q"] == {"0": 1}:
            return "punto_isotropo_unico"
        return "punto_unico"
    return "otro"


def proj_stats(name, V, E=None):
    cols = [pkey(red2(v)) for v in V]
    cnt = collections.Counter(cols)
    z = cnt.get(None, 0)
    nz = {k: v for k, v in cnt.items() if k is not None}
    dots = collections.Counter()
    for a, b in itertools.combinations(list(nz.keys()), 2):
        dots[sym(f4dot(a, b))] += 1
    norms = collections.Counter(sym(f4q(k)) for k in nz)
    res = {
        "nombre": name,
        "n_vertices": len(V),
        "fibra_cero": z,
        "puntos_proyectivos": len(nz),
        "multiplicidades": {pstr(k): nz[k] for k in sorted(nz, key=str)},
        "rango_F4": rk4(list(nz.keys())) if nz else 0,
        "dots_entre_puntos": dict(dots),
        "normas_q": dict(norms),
    }
    if E is not None:
        epairs = collections.Counter(
            tuple(sorted((pstr(cols[i]), pstr(cols[j])))) for i, j in E)
        res["aristas_por_colores"] = {
            "%s|%s" % p: n for p, n in sorted(epairs.items())
        }
    if len(nz) >= 3:
        trips = [t for t in itertools.combinations(list(nz.keys()), 3)
                 if rk4(t) <= 2]
        res["trios_colineales"] = len(trips)
        if 0 < len(trips) <= 10:
            res["rectas_triples"] = [
                sorted(pstr(x) for x in t) for t in trips
            ]
    res["tipo_proyectivo"] = classify(res)
    return res


def orbit_map_600(V6):
    axis = [v for v in V6 if any(x in ((0, 2), (0, -2)) for x in v)]
    half = [v for v in V6
            if all(x in (PHI, (-PHI[0], -PHI[1])) for x in v)]
    even = [v for v in V6 if v not in set(axis + half)]
    out = {}
    for nm, vs in (("axis", axis), ("half", half), ("even", even)):
        c = collections.Counter(pstr(pkey(red2(v))) for v in vs)
        out[nm] = {"n": len(vs), "imagenes": dict(sorted(c.items()))}
    return out


def orbit_map_24hur():
    V = to_pairs(vertices_24())
    axis = [v for v in V
            if sum(1 for x in v if x == (0, 0)) == 3
            and any(x in ((2, 0), (-2, 0)) for x in v)]
    half = [v for v in V if v not in set(axis)]
    out = {}
    for nm, vs in (("axis", axis), ("half", half)):
        c = collections.Counter(pstr(pkey(red2(v))) for v in vs)
        out[nm] = {"n": len(vs), "imagenes": dict(sorted(c.items()))}
    return out


def familias_120():
    s5 = (-1, 2)
    ph = (0, 1)
    pm1 = (-1, 1)
    ph2 = (1, 1)
    pm2 = (2, -1)
    fam = collections.defaultdict(collections.Counter)
    raw = set()

    def add(tag, v):
        k = pkey(red2(tuple(v)))
        fam[tag][pstr(k)] += 1
        raw.add(tuple(v))

    for i, j in itertools.combinations(range(4), 2):
        for s1, s2 in itertools.product((-2, 2), repeat=2):
            v = [ZERO] * 4
            v[i], v[j] = (s1, 0), (s2, 0)
            add("(2,2,0,0)", v)

    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k], 0) for k in range(4)]
            v[i] = (s[i] * s5[0], s[i] * s5[1])
            add("(s5,1,1,1)", v)
    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k] * pm1[0], s[k] * pm1[1]) for k in range(4)]
            v[i] = (s[i] * ph2[0], s[i] * ph2[1])
            add("(ph2,pm1^3)", v)
    for i in range(4):
        for s in itertools.product((-1, 1), repeat=4):
            v = [(s[k] * ph[0], s[k] * ph[1]) for k in range(4)]
            v[i] = (s[i] * pm2[0], s[i] * pm2[1])
            add("(ph,ph,ph,pm2)", v)

    even_p = [
        p for p in itertools.permutations(range(4))
        if sum(1 for a in range(4) for b in range(a + 1, 4)
               if p[a] > p[b]) % 2 == 0
    ]
    for tag, fm in [
        ("(ph2,1,pm2,0)", (ph2, (1, 0), pm2, ZERO)),
        ("(s5,ph,pm1,0)", (s5, ph, pm1, ZERO)),
        ("(2,ph,1,pm1)", ((2, 0), ph, (1, 0), pm1)),
    ]:
        nz = 4 if fm[3] != ZERO else 3
        for p in even_p:
            for s in itertools.product((-1, 1), repeat=nz):
                v = [ZERO] * 4
                for idx in range(nz):
                    val = fm[idx]
                    v[p[idx]] = (s[idx] * val[0], s[idx] * val[1])
                add(tag, v)
    return {
        "familias": {
            k: {"n": sum(v.values()), "imagenes": dict(sorted(v.items()))}
            for k, v in fam.items()
        },
        "total_bruto": sum(sum(v.values()) for v in fam.values()),
        "total_unico": len(raw),
    }


def main():
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    V24std = sorted({
        tuple(a if k == i else (b if k == j else 0) for k in range(4))
        for i, j in itertools.combinations(range(4), 2)
        for a, b in itertools.product((-1, 1), repeat=2)
    })
    V24std = to_pairs(V24std)
    V24hur = to_pairs(vertices_24())
    V16 = to_pairs(vertices_16())
    V8 = to_pairs(list(itertools.product((-1, 1), repeat=4)))
    V5 = to_pairs(vertices_5())

    cases = [
        ("600", V6, E6),
        ("120", W12, E12),
        ("24_std", V24std, edge_set(V24std, 2)),
        ("24_hurwitz", V24hur, edge_set(V24hur, 4)),
        ("16", V16, edge_set(V16, 2)),
        ("8", V8, edge_set(V8, 4)),
        ("5", V5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
    ]
    out = {
        "probe": "proyeccion_f4",
        "fecha": "2026-12-28",
        "campo_residuo": "F4 = F2[phi]/(phi^2+phi+1)",
        "casos": {},
    }
    for name, V, E in cases:
        out["casos"][name] = proj_stats(name, V, E)
    out["orbita_600"] = orbit_map_600(V6)
    out["orbita_24_hurwitz"] = orbit_map_24hur()
    out["familias_120"] = familias_120()
    out["rutas_abiertas"] = [
        "600/120: recta isotropa PG(1,4) (5 puntos); las 3 orbitas de v0 "
        "caen en 0 (axis, 8), 1111 (half, 16) y los otros 4 puntos (even, 24 c/u).",
        "24 std: cuadrilatero completo en PG(2,4) (6 puntos, 4 rectas triples; "
        "cociente de aristas K6 menos un matching de 3 pares); 24 Hurwitz: "
        "1 punto isotropo + fibra cero 8; 8: 1 punto isotropo; 16: marco "
        "ortogonal de 4 puntos no isotropos; 5: cero + marco.",
        "Torre de lifting 2-adico: mod 2 colapsa a PG(1,4)/cuadrilatero; mod 4 "
        "y mod 2^K levantan las aristas y los factores de Smith. Hipotesis: "
        "las condiciones A/B y la anomalia de la 120 se entienden por la "
        "geometria de fibras/lifting de esta sombra.",
        "El cociente GF(4) de §2.6 (dim 12 en axis, dim 3 en half/even) puede "
        "ser un invariante de la fibra proyectiva sobre v0: fibra cero (8), "
        "punto 1111 (16) vs punto de la recta (24); test directo de rango "
        "de tangentes y del mapa de suma.",
        "Simetria H4 -> PG(1,4): el grupo de rotaciones actua sobre los 5 "
        "puntos de la recta (imagen A5/S5); comparar subgrupos estabilizadores "
        "de las orbitas con los rangos 2-adicos y el cociente GF(4).",
        "Puente con Frank-Kasper: proyectar los reticulos canonicos A15/C15 "
        "modulo 2 y clasificar sus sombras F4 (puntos/rectas/cuadrilateros) "
        "antes de comparar perfiles 2-adicos.",
    ]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    for name, r in out["casos"].items():
        print("%-11s tipo=%-30s pts=%d zero=%d rank=%d mult=%s"
              % (name, r["tipo_proyectivo"], r["puntos_proyectivos"],
                 r["fibra_cero"], r["rango_F4"], r["multiplicidades"]))
    print("600 orbitas:", json.dumps(out["orbita_600"], ensure_ascii=False))
    print("24 Hurwitz orbitas:",
          json.dumps(out["orbita_24_hurwitz"], ensure_ascii=False))
    print("120 familias:", json.dumps(out["familias_120"], ensure_ascii=False))
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
