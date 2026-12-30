#!/usr/bin/env python3
"""
smith_2adico.py — Smith local 2-adico exacto sobre Z[phi] (2 inerte).

El anillo local R = Z[phi]_{(2)} es un DVR con uniformizador 2 y cuerpo
residual F_4 = F_2[phi] (phi^2 + phi + 1 = 0 mod 2).  Para una matriz A
sobre Z[phi] se calculan las valoraciones 2-adicas de sus factores
invariantes:

    c_v = #{ i : v_2(a_i) = v }        (v = 0, 1, 2, ...)
    R(k) = #{ i : v_2(a_i) < k } = sum_{v < k} c_v

Algoritmo (peeling con pivotes unidad, exacto):
  - En el nivel v la matriz C = B / 2^v (B bloque restante) esta conocida
    modulo 2^(K-v).
  - s = rango de C mod 2 sobre F_4 (bitsets) = numero de factores
    invariantes con valoracion exacta v.
  - Se elige una submatriz U (s x s) invertible mod 2 (por tanto invertible
    mod 2^(K-v)), se invierte por Gauss-Jordan mod 2 (bitsets) + Newton
    2-adico, y se forma el complemento de Schur
        S = B22 - B21 * U^{-1} * B12   (mod 2^(K-v)),
    que es par entrada a entrada; se reemplaza C <- S/2, v <- v+1.
  - Si s = 0, C es todo par: C <- C/2, v <- v+1, c_v = 0.

Aritmetica: pares (a, b) = a + b*phi en enteros exactos.  numpy se usa
SOLO para productos matriciales exactos en int64 (sin floats) y para
empaquetar bits; toda la aritmetica es exacta en Z[phi]/(2^K).

Si al llegar a v = K queda bloque residual, su numero de factores es
rank_Q - sum_{v<K} c_v (valoraciones >= K); el llamador debe subir K o
declarar el residual.
"""

import numpy as np

from comun import (f4_mul, f4_bits_scale, f4_value_at, f4_rank_and_pivots)


# ---------------------------------------------------------------------------
# Utilidades de bitsets y matrices
# ---------------------------------------------------------------------------
def bits_to_masks(bits_row):
    """Fila numpy (uint8 0/1) -> (a_mask, b_mask) empaquetados little-endian."""
    n = len(bits_row)
    nb = (n + 7) // 8
    pa = np.packbits(bits_row, bitorder='little')
    if len(pa) < nb:
        pa = np.concatenate([pa, np.zeros(nb - len(pa), dtype=np.uint8)])
    return int.from_bytes(pa[:nb].tobytes(), 'little')


def masks_to_bits(mask, n):
    nb = (n + 7) // 8
    b = mask.to_bytes(nb, 'little')
    arr = np.unpackbits(np.frombuffer(b, dtype=np.uint8),
                        bitorder='little')[:n]
    return arr


def arrays_to_bitsets(A2, B2):
    """A2, B2: arrays uint8 (m x n) con valores 0/1 -> lista (a_mask,b_mask)."""
    m, n = A2.shape
    nb = (n + 7) // 8
    pa = np.packbits(A2, axis=1, bitorder='little')
    pb = np.packbits(B2, axis=1, bitorder='little')
    if pa.shape[1] < nb:
        pad = np.zeros((m, nb - pa.shape[1]), dtype=np.uint8)
        pa = np.concatenate([pa, pad], axis=1)
        pb = np.concatenate([pb, pad], axis=1)
    out = []
    for i in range(m):
        out.append((int.from_bytes(pa[i, :nb].tobytes(), 'little'),
                    int.from_bytes(pb[i, :nb].tobytes(), 'little')))
    return out


def pmul(A0, A1, B0, B1, mod):
    """Producto matricial exacto sobre Z[phi]/(mod):
       (A0 + A1 phi)(B0 + B1 phi) = (A0B0 + A1B1) + (A0B1 + A1B0 + A1B1) phi.
       Arrays int64; se reduce mod 'mod' al final (sin overflow)."""
    C0 = (A0 @ B0 + A1 @ B1) % mod
    C1 = (A0 @ B1 + A1 @ B0 + A1 @ B1) % mod
    return C0, C1


# ---------------------------------------------------------------------------
# Inversa mod 2 sobre F_4 por Gauss-Jordan con bitsets (fila = 2s bits)
# ---------------------------------------------------------------------------
def inv_mod2_f4(Ua, Ub):
    """Ua, Ub: arrays uint8 (s x s) con entradas 0/1 = U mod 2.
    Devuelve (Ea, Eb) uint8 (s x s) = U^{-1} mod 2."""
    s = Ua.shape[0]
    rows = []
    for i in range(s):
        la = bits_to_masks(Ua[i])
        lb = bits_to_masks(Ub[i])
        ra = (1 << i)
        rows.append((la | (ra << s), lb))
    for c in range(s):
        piv = None
        for i in range(c, s):
            if f4_value_at(rows[i][0], rows[i][1], c):
                piv = i
                break
        assert piv is not None, "U singular mod 2"
        if piv != c:
            rows[c], rows[piv] = rows[piv], rows[c]
        am, bm = rows[c]
        code = f4_value_at(am, bm, c)
        inv = (0, 1, 3, 2)[code]
        if inv != 1:
            am, bm = f4_bits_scale(am, bm, inv)
            rows[c] = (am, bm)
        pc0, pc1 = rows[c]
        for i in range(s):
            if i == c:
                continue
            ri0, ri1 = rows[i]
            f = f4_value_at(ri0, ri1, c)
            if f:
                if f == 1:
                    sa, sb = pc0, pc1
                else:
                    sa, sb = f4_bits_scale(pc0, pc1, f)
                rows[i] = (ri0 ^ sa, ri1 ^ sb)
    Ea = np.zeros((s, s), dtype=np.uint8)
    Eb = np.zeros((s, s), dtype=np.uint8)
    for i in range(s):
        ra = rows[i][0] >> s
        rb = rows[i][1] >> s
        Ea[i] = masks_to_bits(ra, s)
        Eb[i] = masks_to_bits(rb, s)
    return Ea, Eb


# ---------------------------------------------------------------------------
# Smith local 2-adico
# ---------------------------------------------------------------------------
def perfil_local_2adico(Aa, Ab, K, rankQ=None):
    """Aa, Ab: arrays int64 (m x n) con entradas (a, b) de A sobre Z[phi].
    Devuelve dict con:
      counts: {v: c_v} para v < K
      residual: rankQ - sum(counts) (factores con valoracion >= K)
      rank_mod2: c_0 (= rango F_4 de A mod 2)
      R: {k: sum_{v<k} c_v}  (# factores con v_2 < k, k = 1..K)
      cob: estado 'vacio' si el bloque se agoto antes de K.
    """
    mod0 = 1 << K
    Aa = (np.asarray(Aa, dtype=np.int64) % mod0).copy()
    Ab = (np.asarray(Ab, dtype=np.int64) % mod0).copy()
    counts = {}
    v = 0
    while v < K:
        m, n = Aa.shape
        if m == 0 or n == 0:
            break
        A2 = (Aa & 1).astype(np.uint8)
        B2 = (Ab & 1).astype(np.uint8)
        bits = arrays_to_bitsets(A2, B2)
        s, pivc, pivr = f4_rank_and_pivots(bits, n)
        counts[v] = s
        if s == 0:
            modn = 1 << (K - v - 1)
            Aa = ((Aa // 2) % modn).astype(np.int64)
            Ab = ((Ab // 2) % modn).astype(np.int64)
            v += 1
            continue
        Mv = 1 << (K - v)
        R1 = np.array(pivr, dtype=np.int64)
        C1 = np.array(pivc, dtype=np.int64)
        R2 = np.setdiff1d(np.arange(m, dtype=np.int64), R1,
                          assume_unique=True)
        C2 = np.setdiff1d(np.arange(n, dtype=np.int64), C1,
                          assume_unique=True)
        ix = np.ix_
        Ua = Aa[ix(R1, C1)]
        Ub = Ab[ix(R1, C1)]
        B12a = Aa[ix(R1, C2)]
        B12b = Ab[ix(R1, C2)]
        B21a = Aa[ix(R2, C1)]
        B21b = Ab[ix(R2, C1)]
        B22a = Aa[ix(R2, C2)]
        B22b = Ab[ix(R2, C2)]
        if len(R2) == 0 or len(C2) == 0:
            # rango = min(m, n): el bloque restante esta vacio
            v += 1
            Aa = np.zeros((len(R2), len(C2)), dtype=np.int64)
            Ab = np.zeros((len(R2), len(C2)), dtype=np.int64)
            continue
        # inversa de U mod 2^(K-v)
        U2a = (Ua & 1).astype(np.uint8)
        U2b = (Ub & 1).astype(np.uint8)
        Ea, Eb = inv_mod2_f4(U2a, U2b)
        Xa = Ea.astype(np.int64)
        Xb = Eb.astype(np.int64)
        prec = 1
        while prec < K - v:
            newprec = min(2 * prec, K - v)
            Mm = 1 << newprec
            P0, P1 = pmul(Ua % Mm, Ub % Mm, Xa, Xb, Mm)
            Y0 = (-P0) % Mm
            Y1 = (-P1) % Mm
            di = np.arange(s)
            Y0[di, di] = (Y0[di, di] + 2) % Mm
            Xa, Xb = pmul(Xa, Xb, Y0, Y1, Mm)
            prec = newprec
        # S = B22 - B21 * U^{-1} * B12  (mod Mv)
        T1a, T1b = pmul(B21a, B21b, Xa, Xb, Mv)
        T2a, T2b = pmul(T1a, T1b, B12a, B12b, Mv)
        Sa = (B22a - T2a) % Mv
        Sb = (B22b - T2b) % Mv
        assert np.all((Sa & 1) == 0), "Schur no par (a)"
        assert np.all((Sb & 1) == 0), "Schur no par (b)"
        v += 1
        if v < K:
            modn = 1 << (K - v)
            Aa = ((Sa // 2) % modn).astype(np.int64)
            Ab = ((Sb // 2) % modn).astype(np.int64)
        else:
            Aa = Sa
            Ab = Sb
    total = sum(counts.values())
    R = {}
    acc = 0
    for k in range(1, K + 1):
        acc += counts.get(k - 1, 0)
        R[k] = acc
    res = None if rankQ is None else rankQ - total
    return {
        "K": K,
        "counts": counts,
        "rank_mod2": counts.get(0, 0),
        "sum_menor_K": total,
        "rankQ": rankQ,
        "residual_ge_K": res,
        "R": R,
        "bloque_vacio": (Aa.shape[0] == 0 or Aa.shape[1] == 0),
    }


def matriz_densa(rows, ncols):
    """Filas dispersas dict col -> (a,b) -> (Aa, Ab) int64 (m x ncols)."""
    m = len(rows)
    Aa = np.zeros((m, ncols), dtype=np.int64)
    Ab = np.zeros((m, ncols), dtype=np.int64)
    for i, row in enumerate(rows):
        for col, (a, b) in row.items():
            Aa[i, col] = a
            Ab[i, col] = b
    return Aa, Ab
