#!/usr/bin/env python3
"""
probe_frank_kasper.py — Z14/Z15/Z16: rigidez 3D y perfil 2-adico (2026-12-28).

Los grafos Z14, Z15, Z16 son los duales de los fullerenos C24 (D6d),
C26 (D3h) y C28 (Td) (datos .xyz de nanoten.com, embebidos abajo para que
el probe sea autocontenido).  Se comprueba:
  - V/E/grados de los grafos duales: 14/36, 15/39, 16/42; 12 vertices de
    grado 5 + (2,3,4) vertices de grado 6.
  - Convexidad exacta de los centros de cara (modelos con precisiones
    decimales 1e3, 1e4, 1e5 y sin redondear) y del modelo Td exacto de Z16
    (tetraedro truncado tetracapado, t=2).
  - Perfil 2-adico K=14 de la matriz de rigidez 3D en distintos modelos.
  - Invarianza bajo GL3(Z) (cambio de base entero unimodular).

Salida: resultados/probe_frank_kasper.json
"""
import collections
import json
import math
import os
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

from comun import rigidez_racional_enteros, rango_mod_phi
from smith_2adico import matriz_densa, perfil_local_2adico

OUT = os.path.join(ROOT, "resultados", "probe_frank_kasper.json")

XYZ = {
    "C24-D6d": """    24
C24-D6d
 C     1.14300  -2.00480   0.34000     1     2     3    10
 C    -0.01940  -2.33110  -0.32930     2     1    17     4
 C     1.99990  -1.14140  -0.32750     3     6     1     5
 C     0.00350  -1.38660  -1.36270     4     5     2    22
 C     1.20520  -0.68140  -1.37640     5     4     3     8
 C     2.31790   0.01540   0.34490     6     3     7     9
 C     2.00400   1.17560  -0.33580     7    15     6     8
 C     1.20540   0.71470  -1.39810     8     5    24     7
 C     1.39740  -0.01100   1.39600     9    10     6    12
 C     0.69180  -1.21380   1.39820    10    11     9     1
 C    -0.70150  -1.23720   1.38370    11    10    14    17
 C     0.71290   1.20850   1.37870    12    13    15     9
 C    -0.68160   1.18370   1.38350    13    14    12    20
 C    -1.38590  -0.01880   1.37160    14    18    13    11
 C     1.15770   2.02920   0.34180    15     7    21    12
 C    -2.01520  -1.18420  -0.33210    16    17    18    22
 C    -1.18900  -2.04460   0.35090    17    16     2    11
 C    -2.31220  -0.00100   0.33440    18    19    16    14
 C    -1.99290   1.16280  -0.33550    19    18    20    23
 C    -1.12980   2.00480   0.34150    20    19    21    13
 C     0.01080   2.32710  -0.37200    21    15    20    24
 C    -1.21030  -0.68840  -1.36860    22    23     4    16
 C    -1.20630   0.70850  -1.40110    23    24    22    19
 C    -0.00430   1.41660  -1.42690    24    21    23     8
""",
    "C26-D3h": """    26
C26-D3h
 C    -2.03950   0.64990  -1.09300     1     3    12     2
 C    -1.23240  -0.22710  -1.81620     2     1    19     6
 C    -2.55820  -0.00860  -0.00810     3     4     1     8
 C    -2.03060  -1.26790   0.00690     4     3     9     6
 C    -0.00740  -1.91920  -0.67980     5     6     7    23
 C    -1.22740  -1.43790  -1.11630     6     5     4     2
 C     1.21960  -1.41110  -1.08880     7    26     5    18
 C    -2.01390   0.61520   1.09120     8     3    11    10
 C    -1.23290  -1.45340   1.13090     9     4    23    10
 C    -1.22620  -0.24310   1.84700    10     8    17     9
 C    -1.22670   1.67840   0.67050    11     8    14    12
 C    -1.22850   1.72100  -0.72550    12    13     1    11
 C    -0.00560   1.59770  -1.37290    13    12    19    16
 C    -0.01020   1.53820   1.32790    14    15    11    17
 C     1.19920   1.66490   0.65960    15    22    14    16
 C     1.23700   1.70290  -0.73640    16    20    15    13
 C     1.00780   0.35650   2.08530    17    10    25    14
 C     1.23320  -0.20500  -1.81640    18    20    19     7
 C    -0.00290   0.38410  -2.06110    19    18     2    13
 C     2.06630   0.65600  -1.11620    20    21    18    16
 C     2.56080  -0.00990  -0.01670    21    26    20    22
 C     1.99130   0.60650   1.07890    22    21    15    25
 C     0.00810  -1.96400   0.72010    23     5    24     9
 C     1.24890  -1.48020   1.15490    24    26    25    23
 C     1.23580  -0.26660   1.85210    25    22    17    24
 C     2.03480  -1.27470   0.02110    26    21     7    24
""",
    "C28-Td": """    28
C28-Td
 C    -2.02221  -0.57301  -1.06177     1     5    21     4
 C    -0.87291  -1.74728   1.25966     2    20    18     3
 C    -1.75620  -0.64754   1.42413     3     8     4     2
 C    -2.30711  -0.08656   0.24165     4     3     6     1
 C    -1.66894   0.47098  -1.95718     5     1     9     7
 C    -1.92450   1.28095   0.24239     6    24     4     7
 C    -1.42376   1.54417  -1.06012     7    15     6     5
 C    -1.21759   0.34409   2.28611     8    24     3    28
 C    -0.34814   0.09870  -2.32249     9    12     5    10
 C    -0.05034  -1.24222  -1.96207    10    21    11     9
 C     1.13472  -1.61900  -1.27634    11    17    10    14
 C     0.60687   1.08569  -1.96149    12    15     9    13
 C     1.81368   0.78759  -1.27499    13    23    14    12
 C     2.04002  -0.57550  -0.94756    14    13    19    11
 C    -0.08802   2.01828  -1.14674    15    12    26     7
 C     1.36871  -1.68426   0.90890    16    19    17    18
 C     0.86174  -2.46127  -0.16616    17    11    20    16
 C     0.35798  -1.35904   1.85187    18    28     2    16
 C     2.19179  -0.61617   0.46374    19    16    14    22
 C    -0.53901  -2.28794  -0.01026    20    21    17     2
 C    -1.12953  -1.67416  -1.14646    21    20    10     1
 C     2.04507   0.72297   0.91279    22    23    27    19
 C     2.02367   1.64760  -0.16471    23    22    26    13
 C    -1.15934   1.47057   1.42351    24     8    25     6
 C     0.16837   1.94571   1.25653    25    26    27    24
 C     0.73856   2.23208  -0.01205    26    25    23    15
 C     1.00959   0.96935   1.85276    27    28    25    22
 C     0.14684  -0.04476   2.34635    28    27    18     8
""",
}


def parse_xyz(txt):
    lines = [ln for ln in txt.strip().splitlines() if ln.strip()]
    n = int(lines[0].strip())
    coords, adj = [], []
    for ln in lines[2:2 + n]:
        toks = ln.split()
        coords.append(tuple(Fraction(x) for x in toks[1:4]))
        adj.append([int(x) - 1 for x in toks[5:8]])
    return coords, adj


def faces_from_graph(adj):
    n = len(adj)
    faces = []

    def dfs(start, path):
        if len(path) > 6:
            return
        u = path[-1]
        for v in adj[u]:
            if v == start and len(path) >= 5:
                face = tuple(path) if path[1] < path[-1] else tuple(
                    [path[0]] + list(reversed(path[1:])))
                if face not in faces:
                    faces.append(face)
            elif v > start and v not in path and len(path) < 6:
                path.append(v)
                dfs(start, path)
                path.pop()

    for s in range(n):
        dfs(s, [s])
    out = []
    for f in faces:
        fs = set(f)
        ok = True
        for i, u in enumerate(f):
            for v in adj[u]:
                if v in fs and v not in (f[(i - 1) % len(f)], f[(i + 1) % len(f)]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(f)
    return out


def dual_graph(coords, adj):
    faces = faces_from_graph(adj)
    edge_faces = collections.defaultdict(list)
    vface = collections.defaultdict(list)
    for fi, f in enumerate(faces):
        for i in range(len(f)):
            edge_faces[tuple(sorted((f[i], f[(i + 1) % len(f)])))].append(fi)
            vface[f[i]].append(fi)
    dualE = [tuple(fis) for fis in edge_faces.values() if len(fis) == 2]
    dualFaces = [tuple(vface[v]) for v in range(len(coords))]
    return faces, dualE, dualFaces


def convex_check(W, faces):
    def sub(a, b):
        return tuple(a[i] - b[i] for i in range(3))

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0])

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    for f in faces:
        p0, p1, p2 = [W[i] for i in f]
        nrm = cross(sub(p1, p0), sub(p2, p0))
        if nrm == (0, 0, 0):
            return False
        signs = set()
        for idx, q in enumerate(W):
            if idx in f:
                continue
            d = dot(nrm, sub(q, p0))
            signs.add(1 if d > 0 else -1 if d < 0 else 0)
            if 0 in signs and len(signs) > 1:
                return False
        if len(signs) > 1:
            return False
    return True


def clear_centers(centers):
    den = 1
    for c in centers:
        for k in range(3):
            den = math.lcm(den, c[k].denominator)
    W3 = [tuple(int(c[k] * den) for k in range(3)) for c in centers]
    g = 0
    for w in W3:
        for x in w:
            g = math.gcd(g, abs(x))
    if g > 1:
        W3 = [tuple(x // g for x in w) for w in W3]
    return W3


def profile_2(rows, nverts, K=14):
    rs = [{c: v for c, v in r.items()} for r in rows]
    rq = rango_mod_phi(rs, 1000003, 0)
    Aa, Ab = matriz_densa(rs, 4 * nverts)
    res = perfil_local_2adico(Aa, Ab, K, rankQ=rq)
    cnt = {int(k): int(v) for k, v in res["counts"].items() if int(v)}
    return {"counts": cnt, "rankQ": rq, "residual_ge_K": res["residual_ge_K"]}


def model_from_dual(txt, prec):
    coords0, adj = parse_xyz(txt)
    faces, dualE, dualFaces = dual_graph(coords0, adj)
    coords = coords0
    if prec is not None:
        coords = [tuple(Fraction(round(float(x) * prec), prec) for x in c)
                  for c in coords0]
    centers = [[sum(coords[v][k] for v in f) / len(f) for k in range(3)]
               for f in faces]
    W3 = clear_centers(centers)
    V = [w + (0,) for w in W3]
    rows = rigidez_racional_enteros(V, dualE, primitiva=True)
    prof = profile_2(rows, len(V))
    return {
        "V": len(faces), "E": len(dualE),
        "degrees": dict(collections.Counter(len(x) for x in _dual_adj(dualE, len(faces)))),
        "convex": convex_check(W3, dualFaces),
        "profile": prof,
    }


def _dual_adj(E, n):
    adj = [set() for _ in range(n)]
    for a, b in E:
        adj[a].add(b)
        adj[b].add(a)
    return [sorted(x) for x in adj]


def z16_exact(t=2):
    A = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    pts = {}
    V = []
    for ai, a in enumerate(A):
        for bi, b in enumerate(A):
            if ai == bi:
                continue
            pts[(ai, bi)] = len(V)
            V.append(tuple(2 * a[k] + b[k] for k in range(3)))
    E = []
    faces = []
    for ai in range(4):
        others = [bi for bi in range(4) if bi != ai]
        tri = [pts[(ai, b)] for b in others]
        faces.append(tri)
        for b, c in __import__("itertools").combinations(others, 2):
            E.append((pts[(ai, b)], pts[(ai, c)]))
    for a, b in __import__("itertools").combinations(range(4), 2):
        E.append((pts[(a, b)], pts[(b, a)]))
    for ai, a in enumerate(A):
        ci = len(V)
        V.append(tuple(-t * x for x in a))
        b, c, d = [bi for bi in range(4) if bi != ai]
        hexcyc = [pts[(b, c)], pts[(b, d)], pts[(d, b)],
                  pts[(d, c)], pts[(c, d)], pts[(c, b)]]
        for k in range(6):
            E.append((ci, hexcyc[k]))
            faces.append([ci, hexcyc[k], hexcyc[(k + 1) % 6]])
    V4 = [v + (0,) for v in V]
    rows = rigidez_racional_enteros(V4, E, primitiva=True)
    return {
        "V": len(V), "E": len(E), "convex": convex_check(V, faces),
        "profile": profile_2(rows, len(V)),
        "degrees": dict(collections.Counter(len(x) for x in _dual_adj(E, len(V)))),
    }


def gl3_check():
    # modelo Z14 (dual C24) y transformacion unimodular GL3(Z)
    coords0, adj = parse_xyz(XYZ["C24-D6d"])
    faces, dualE, dualFaces = dual_graph(coords0, adj)
    coords = [tuple(Fraction(round(float(x) * 100000), 100000) for x in c)
              for c in coords0]
    centers = [[sum(coords[v][k] for v in f) / len(f) for k in range(3)]
               for f in faces]
    W3 = clear_centers(centers)
    V = [w + (0,) for w in W3]
    base = profile_2(rigidez_racional_enteros(V, dualE, primitiva=True), len(V))
    A = ((1, 1, 0), (0, 1, 1), (1, 0, 1))  # det = 2? usar unimodular:
    A = ((1, 1, 0), (0, 1, 1), (0, 0, 1))  # det 1
    W2 = [tuple(sum(A[i][j] * w[j] for j in range(3)) for i in range(3))
          for w in W3]
    V2 = [w + (0,) for w in W2]
    trans = profile_2(rigidez_racional_enteros(V2, dualE, primitiva=True), len(V2))
    return {"base": base, "gl3": trans, "invariante": base == trans}


def main():
    out = {
        "probe": "frank_kasper_deltahedra",
        "fecha": "2026-12-28",
        "K": 14,
        "modelos_fullereno": {},
        "Z16_exacto_td": z16_exact(2),
        "GL3": gl3_check(),
    }
    for name, txt in XYZ.items():
        out["modelos_fullereno"][name] = {}
        for prec in (None, 1000, 10000, 100000):
            key = "exacto_decimal" if prec is None else str(prec)
            res = model_from_dual(txt, prec)
            out["modelos_fullereno"][name][key] = res
            print("%s prec=%-15s V=%d E=%d deg=%s convex=%s counts=%s res=%s"
                  % (name, key, res["V"], res["E"], res["degrees"],
                     res["convex"], res["profile"]["counts"],
                     res["profile"]["residual_ge_K"]))
    z = out["Z16_exacto_td"]
    print("Z16 exacto Td t=2: V=%d E=%d deg=%s convex=%s counts=%s res=%s"
          % (z["V"], z["E"], z["degrees"], z["convex"],
             z["profile"]["counts"], z["profile"]["residual_ge_K"]))
    print("GL3(Z):", out["GL3"])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
