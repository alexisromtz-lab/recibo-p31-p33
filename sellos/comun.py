#!/usr/bin/env python3
"""
comun.py — construcciones exactas para la rama cruce_puentes_v2_2adico.

Aritmetica exacta en Z[phi] (phi^2 = phi + 1): pares (a, b) = a + b*phi.
Cero floats, cero red.  Se usa numpy SOLO como acelerador de productos
matriciales en enteros exactos (int64) en smith_2adico.py; aqui todo es
stdlib.

Contenido:
  [A] Anillo Z[phi] y 4-politopos racionales (5, 16, 8, 24 celdas).
  [B] Par aureo 600/120 y truncacion en Z[phi].
  [C] Matriz de rigidez (filas de direccion; primitiva = dividida por el
      gcd entero de las 8 componentes).
  [D] Algebra lineal sobre F_4 = F_2[phi] con bitsets (rango y echelon).
  [E] Rango modulo un primo partido (reduccion phi -> r) por echelon
      disperso, para el rango_Q de control.
"""

from itertools import combinations, permutations, product
from math import gcd

# ---------------------------------------------------------------------------
# [A] Anillo Z[phi]: (a, b) = a + b*phi, phi^2 = phi + 1
# ---------------------------------------------------------------------------
ZERO = (0, 0)
ONE = (1, 0)
PHI = (0, 1)
PHI2 = (1, 1)


def z_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def z_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def z_neg(x):
    return (-x[0], -x[1])


def z_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + b * d, a * d + b * c + b * d)


def z_scal(k, x):
    return (k * x[0], k * x[1])


def z_d2(u, w):
    s = ZERO
    for k in range(4):
        d = z_sub(u[k], w[k])
        s = z_add(s, z_mul(d, d))
    return s


def vertices_5():
    e0 = [tuple(1 if i == j else 0 for j in range(4)) for i in range(4)]
    return [(0, 0, 0, 0)] + e0


def vertices_16():
    e0 = [tuple(1 if i == j else 0 for j in range(4)) for i in range(4)]
    return [tuple(s * e0[i][j] for j in range(4))
            for i in range(4) for s in (1, -1)]


def vertices_8():
    return [tuple(p) for p in product((1, -1), repeat=4)]


def vertices_24():
    grandes = {tuple(s * x for s, x in zip(g, p))
               for p in permutations((2, 0, 0, 0))
               for g in product((1, -1), repeat=4)}
    unitarios = {tuple(p) for p in product((1, -1), repeat=4)}
    return sorted(grandes | unitarios)


def aristas_racionales(V, d2):
    """Aristas a distancia al cuadrado d2; d2=None => grafo completo."""
    out = []
    for u in range(len(V)):
        for w in range(u + 1, len(V)):
            if d2 is None:
                out.append((u, w))
            elif sum((V[u][k] - V[w][k]) ** 2 for k in range(4)) == d2:
                out.append((u, w))
    return out


def truncar_racional(V, adj, E, v, num, den, d2_vf):
    """Corta el vertice v en t = num/den (0 < t < 1).  Coordenadas enteras
    escaladas por den; devuelve (W, newE, numero de aristas VF)."""
    n = len(V)
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple(den * x for x in V[i]))
    cuts = {}
    for u in sorted(adj[v]):
        cuts[u] = len(W)
        W.append(tuple((den - num) * V[v][k] + num * V[u][k]
                       for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in sorted(adj[v]):
        newE.append((idx[u], cuts[u]))
    vf = [(u, w) for u, w in combinations(sorted(adj[v]), 2)
          if sum((V[u][k] - V[w][k]) ** 2 for k in range(4)) == d2_vf]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf)


# ---------------------------------------------------------------------------
# [B] Par aureo 600/120 en Z[phi]
# ---------------------------------------------------------------------------
def permutaciones_pares(xs):
    out = []
    for p in permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4)
                  if p[i] > p[j])
        if inv % 2 == 0:
            out.append(tuple(xs[p[i]] for i in range(4)))
    return out


def vertices_600():
    """600-celda en Z[phi] (escala phi de la raiz H4 usual):
      8 permutaciones de (+-2phi,0,0,0), 16 (+-phi)^4 y 96 permutaciones
      pares de (0, +-1, +-phi, +-phi^2)."""
    V = set()
    for i in range(4):
        for s in (2, -2):
            v = [ZERO] * 4
            v[i] = (0, s)
            V.add(tuple(v))
    for signs in product((1, -1), repeat=4):
        V.add(tuple((0, s) for s in signs))
    for perm in permutaciones_pares((ZERO, ONE, PHI, PHI2)):
        for signs in product((1, -1), repeat=4):
            v = []
            ok = True
            for x, s in zip(perm, signs):
                if x == ZERO:
                    if s == -1:
                        ok = False
                        break
                    v.append(ZERO)
                else:
                    v.append((s * x[0], s * x[1]))
            if ok:
                V.add(tuple(v))
    return sorted(V)


def truncar_aureo(V, adj, E, v, num, den, d2_vf):
    """Truncacion en Z[phi] con coordenadas escaladas por den."""
    n = len(V)
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple((den * x[0], den * x[1]) for x in V[i]))
    cuts = {}
    for u in sorted(adj[v]):
        cuts[u] = len(W)
        W.append(tuple(((den - num) * V[v][k][0] + num * V[u][k][0],
                        (den - num) * V[v][k][1] + num * V[u][k][1])
                       for k in range(4)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in sorted(adj[v]):
        newE.append((idx[u], cuts[u]))
    vf = [(u, w) for u, w in combinations(sorted(adj[v]), 2)
          if z_d2(V[u], V[w]) == d2_vf]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf)


def construir_par():
    """Devuelve V6, adj6, E6, W12, adj12, E12: 600-celda y 120-celda dual."""
    V6 = vertices_600()
    assert len(V6) == 120
    adj6 = [set() for _ in V6]
    for i in range(120):
        for j in range(i + 1, 120):
            if z_d2(V6[i], V6[j]) == (4, 0):
                adj6[i].add(j)
                adj6[j].add(i)
    E6 = [(i, j) for i in range(120) for j in adj6[i] if i < j]
    assert len(E6) == 720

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
    assert len(celdas) == 600
    W12 = sorted({tuple((sum(V6[x][k][0] for x in cel),
                         sum(V6[x][k][1] for x in cel))
                        for k in range(4)) for cel in celdas})
    assert len(W12) == 600
    wid = {w: i for i, w in enumerate(W12)}
    cellw = [wid[tuple((sum(V6[x][k][0] for x in cel),
                        sum(V6[x][k][1] for x in cel))
                       for k in range(4))] for cel in celdas]
    tri2cells = {}
    for ci, cel in enumerate(celdas):
        for tri in combinations(cel, 3):
            key = frozenset(tri)
            tri2cells.setdefault(key, []).append(ci)
    assert len(tri2cells) == 1200
    adj12 = [set() for _ in W12]
    for cs in tri2cells.values():
        assert len(cs) == 2
        a, b = cellw[cs[0]], cellw[cs[1]]
        adj12[a].add(b)
        adj12[b].add(a)
    E12 = [(i, j) for i in range(600) for j in adj12[i] if i < j]
    assert len(E12) == 1200
    return V6, adj6, E6, W12, adj12, E12


# ---------------------------------------------------------------------------
# [C] Rigidez con filas de direccion (pares Z[phi]) y normalizacion
# ---------------------------------------------------------------------------
def rigidez_pares(V, E, primitiva=True):
    """Devuelve lista de filas dispersas: dict col -> (a, b) en Z[phi].

    V: lista de vertices con 4 coordenadas cada una (pares (a, b)).
    Si primitiva=True la direccion se divide por el gcd entero de las 8
    componentes (a_k, b_k) de la diferencia (si el gcd es > 1)."""
    out = []
    for i, j in E:
        d = []
        for k in range(4):
            d.append((V[i][k][0] - V[j][k][0],
                      V[i][k][1] - V[j][k][1]))
        if primitiva:
            g = 0
            for x, y in d:
                g = gcd(g, gcd(abs(x), abs(y)))
            if g > 1:
                d = [(x // g, y // g) for x, y in d]
        row = {}
        for k in range(4):
            if d[k] != ZERO:
                row[4 * i + k] = d[k]
                row[4 * j + k] = z_neg(d[k])
        out.append(row)
    return out


def rigidez_racional_enteros(V, E, primitiva=True):
    """Como rigidez_pares para vertices enteros (tuplas de 4 ints): pares
    (x, 0).  Se normaliza por el gcd de las 4 componentes."""
    out = []
    for i, j in E:
        d = [V[j][k] - V[i][k] for k in range(4)]
        if primitiva:
            g = 0
            for x in d:
                g = gcd(g, abs(x))
            d = [x // g for x in d]
        row = {}
        for k in range(4):
            if d[k]:
                row[4 * i + k] = (d[k], 0)
                row[4 * j + k] = (-d[k], 0)
        out.append(row)
    return out


# ---------------------------------------------------------------------------
# [D] Algebra lineal sobre F_4 = F_2[phi] con bitsets
#     Codificacion de elemento: code = a | (b << 1)  (a, b in {0, 1})
#     0=0, 1=1, 2=phi, 3=1+phi.   Suma = XOR de bits.
# ---------------------------------------------------------------------------
def f4_mul(x, y):
    a, b = x & 1, x >> 1
    c, d = y & 1, y >> 1
    r0 = (a & c) ^ (b & d)
    r1 = (a & d) ^ (b & c) ^ (b & d)
    return r0 | (r1 << 1)


_F4_INV = [0, 1, 3, 2]   # inverso de 1->1, phi->1+phi, (1+phi)->phi


def f4_bits_scale(a_mask, b_mask, lam):
    """Escala un vector F_4 (dos bitmasks) por lam in {0,1,2,3}."""
    if lam == 0:
        return 0, 0
    if lam == 1:
        return a_mask, b_mask
    if lam == 2:      # * phi : (a, b) -> (b, a+b)
        return b_mask, a_mask ^ b_mask
    # lam == 3: * (1+phi) : (a, b) -> (a+b, a)
    return a_mask ^ b_mask, a_mask


def f4_value_at(a_mask, b_mask, col):
    """Valor code en la columna col."""
    return ((a_mask >> col) & 1) | (((b_mask >> col) & 1) << 1)


def f4_rank_and_pivots(rows_ab, ncols):
    """rows_ab: lista de (a_mask, b_mask).  Devuelve (rango, piv_cols,
    piv_rows_originales): piv_cols ordenados; piv_rows[i] es indice de la
    fila original que sirvio de pivote en piv_cols[i]."""
    basis = {}
    for idx, (a_mask, b_mask) in enumerate(rows_ab):
        am, bm = a_mask, b_mask
        while (am | bm):
            v = am | bm
            low = v & -v
            c = low.bit_length() - 1
            code = f4_value_at(am, bm, c)
            inv = _F4_INV[code]
            if inv != 1:
                am, bm = f4_bits_scale(am, bm, inv)
            b = basis.get(c)
            if b is None:
                basis[c] = (idx, am, bm)
                break
            # entry is now 1 at c; subtract basis row (entry code at c)
            bc0 = f4_value_at(b[1], b[2], c)
            if bc0 != 1:
                sa, sb = f4_bits_scale(b[1], b[2], bc0)
            else:
                sa, sb = b[1], b[2]
            am ^= sa
            bm ^= sb
    piv_cols = sorted(basis)
    piv_rows = [basis[c][0] for c in piv_cols]
    return len(piv_cols), piv_cols, piv_rows


def f4_rank_rows(rows_ab, ncols):
    return f4_rank_and_pivots(rows_ab, ncols)[0]


# ---------------------------------------------------------------------------
# [E] Rango modulo primo partido (phi -> r) por echelon disperso
# ---------------------------------------------------------------------------
def rango_mod_phi(rows, p, r):
    """rows: dicts col -> (a, b); evalua phi -> r mod p y cuenta pivotes."""
    base = {}
    rank = 0
    for row0 in rows:
        row = {}
        for col, (a, b) in row0.items():
            v = (a + b * r) % p
            if v:
                row[col] = v
        while row:
            c = min(row)
            b0 = base.get(c)
            if b0 is None:
                inv = pow(row[c], p - 2, p)
                base[c] = {cc: (vv * inv) % p for cc, vv in row.items()}
                rank += 1
                break
            f = row[c]
            for cc, bv in b0.items():
                nv = (row.get(cc, 0) - f * bv) % p
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank
