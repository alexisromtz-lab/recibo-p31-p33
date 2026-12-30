#!/usr/bin/env python3
"""
probe_conexiones29_z12.py — vigesima novena ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones28_z12.py,
probe_conexiones27_z12.py, probe_conexiones26_z12.py ni sus recibos. Solo
escribe resultados/probe_conexiones29_z12.json.

Motor: se importa probe_conexiones28_z12 (SHA-256 documentado y verificado
contra el valor congelado), que a su vez importa probe_conexiones27_z12 y
probe_conexiones26_z12 (SHA-256 tambien verificados aqui) y este ultimo solo
importa comun.py (SHA-256 verificado). No se importan
P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.

PRE-REGISTRO (fijado antes de medir S29; tambien en el JSON):

  [Motivacion y estatus]
  Probe 28 verifico la lectura de V(a) como configuracion de 16 puntos en
  P^2 con seis rectas ricas fijas, su dual, la razon cruzada anharmonica y
  las sombras por particion de multiplicidades modulo cada primo de
  frontera. En exploracion posterior sobre S28/S27 y valores pequenos
  (solo para formular hipotesis, nunca como confirmacion) se observaron
  tres leyes nuevas: un histograma estable de conicas determinadas por
  5-subconjuntos de V(a) con clasificacion de las conicas especiales; la
  rigidez proyectiva de V(a) con grupo de automorfismos Td de orden 24 e
  inequivalencia proyectiva salvo signo; y el refinamiento de las sombras
  por orbita (o1/o2) y punto imagen exacto en P^2(F_ell). Ningunas
  mediciones de S28/S27 se presentan como confirmacion: la confirmacion se
  hace exclusivamente sobre la muestra fresca S29 que no se mide antes de
  fijar este pre-registro.

  [Muestra fresca S29]
    R = { p/q : 1 <= q <= 10, 177 <= |p| <= 187, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p,q) -> (q,p) si p>0 y -> (-q,-p) si p<0. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 142, |R^R| = 142, R interseccion R^R = vacio, |S| = 284;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 92, denominador_par = 92,
               ambos_impares = 100;
    signos: S+ = 142, S- = 142.
  Prediccion de frescura: S29 es disjunta de la cadena cerrada previa
  (962 puntos de P1..P23), de S26 (256), de S27 (276) y de S28 (272);
  union previa = 1766.

  [Definiciones proyectivas]
  Para a=p/q en S29, V(a)=to4(z16_coords(p,q)) tiene 16 clases en P^3
  con cuarta coordenada 0; se identifica con 16 puntos de P^2 tomando en
  cada clase el representante entero primitivo (x,y,z) (gcd=1, primer
  componente no nulo positivo). Sean
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  Las seis rectas ricas son el conjunto fijo
    RICH = { x+y=0, x-y=0, x+z=0, x-z=0, y+z=0, y-z=0 }.
  El grupo Td es el grupo de 24 transformaciones proyectivas inducidas por
  las 24 matrices monomiales enteras (permutacion de coordenadas y signos)
  que preservan el tetraedro
    T = {[1:1:1], [1:-1:-1], [-1:1:-1], [-1:-1:1]} = o2;
  Td actua fielmente sobre T y es isomorfo a S4.

  [H_CONICAS_29]
  Para cada a=p/q de S29 y cada 5-subconjunto F de X=V(a) (4368 en total),
  sea M_F la matriz 5x6 de evaluacion de los monomios
  (x^2, y^2, z^2, xy, xz, yz) en los 5 puntos. Se dice que F determina una
  conica proyectiva unica si rango(M_F)=5; entonces existe una unica conica
  (hasta escalar) que pasa por F. Se excluyen los F con rango <5 (haces
  infinitos de conicas). Sea C(a) el conjunto de conicas distintas asi
  determinadas (coeficientes enteros primitivos, primer no nulo positivo,
  en el orden A x^2 + B y^2 + C z^2 + D xy + E xz + F yz = 0). Una conica
  es suave si el determinante de la matriz simetrica
    [[A, D/2, E/2], [D/2, B, F/2], [E/2, F/2, C]]
  es no nulo (equivalentemente, si es no nulo el determinante de la matriz
  entera [[2A, D, E], [D, 2B, F], [E, F, 2C]]); es degenerada si ese
  determinante es cero.
  Para c en C(a), sea N(c) el numero de puntos de X que inciden en c.
  Predicciones para todo a de S29:
    (C0) De los 4368 5-subconjuntos, exactamente 72 tienen rango 4 (los
         formados por los 4 puntos de una recta rica y 1 punto fuera de
         ella), 4296 tienen rango 5 y ninguno rango <4. Se tiene
         |C(a)| = 2458.
    (C1) Histograma exacto por (N(c), tipo):
           N=5 suave:      2052;   N=5 degenerada: 0;
           N=6 suave:       100;   N=6 degenerada: 288;
           N=7 suave:         0;   N=7 degenerada: 12;
           N=8 suave:         3;   N=8 degenerada: 3;
           N>=9:              0.
         En particular total de conicas = 2458.
    (C2) Las 12 conicas degeneradas con N=7 son exactamente las uniones
         L_k union L_l de dos rectas ricas cuyo punto de interseccion
         pertenece a X (12 pares; cada par comparte exactamente 1 punto,
         de o2), como conjuntos de puntos y como polinomios.
    (C3) Las 3 conicas degeneradas con N=8 son exactamente las uniones de
         los 3 pares de rectas ricas cuyo punto de interseccion no
         pertenece a X (pares opuestos; conjuntos de puntos disjuntos en
         X), como conjuntos de puntos y como polinomios.
    (C4) Las 3 conicas suaves con N=8 son exactamente las tres conicas
         diagonales
           (p^2+q^2) x^2 - q^2 y^2 - q^2 z^2 = 0,
           (p^2+q^2) y^2 - q^2 x^2 - q^2 z^2 = 0,
           (p^2+q^2) z^2 - q^2 x^2 - q^2 y^2 = 0,
         normalizadas a vector primitivo con primer no nulo positivo.
    (C5) Las 288 conicas degeneradas con N=6 son exactamente las uniones
         L union M donde L es una recta rica, M es una recta simple
         (contiene exactamente 2 puntos de X) disjunta de L (ninguno de
         sus 2 puntos esta en L), y el conjunto union tiene 6 puntos de X.
         Para cada una de las 6 rectas ricas hay exactamente 48 rectas M
         (6*48=288), y cada conica tiene exactamente una recta rica entre
         sus puntos.
    (C6) Las conicas suaves con N=5 y N=6 no reciben mas clasificacion
         que sus recuentos 2052 y 100; no se afirma nada mas sobre ellas.
  Criterio: H_CONICAS_29 es VERIFICADA solo si (C0)-(C5) y los recuentos
  exactos se cumplen para todos los 284 puntos de S29 con 0 errores.

  [H_AUTOMORFISMO_MODULI_29]
  Para todo a=p/q de S29:
    (B1) V(a) tiene 16 puntos distintos partidos en o1 (12) y o2 (4); las
         seis rectas ricas RICH contienen exactamente 4 puntos cada una
         (2 de o2 y 2 de o1); cada punto de o2 incide en 3 rectas ricas y
         cada punto de o1 en 1; las unicas ternas colineales de V(a) son
         las 24 ternas contenidas en las rectas ricas; ninguna otra recta
         contiene 4 puntos de V(a).
    (B2) Aut_{PGL(3,Q)}(V(a)) tiene exactamente 24 elementos, es isomorfo
         a Td ~= S4, y coincide con el grupo Td: los 24 elementos de Td
         preservan V(a) y su accion sobre o2 recorre las 24 permutaciones
         (fiel); no hay automorfismos proyectivos adicionales. (La cota
         <=24 se sigue de (B1): todo automorfismo permuta las 6 rectas
         ricas y por tanto los 4 puntos de o2, que forman marco proyectivo,
         y queda determinado por esa permutacion; Td realiza las 24.)
    (B3) Para todo a,b en S29, V(a) y V(b) son proyectivamente equivalentes
         sobre Q si y solo si b = a o b = -a. En particular:
           - V(a) = V(-a) como conjuntos normalizados para todo a (284
             comprobaciones; 142 pares {a,-a});
           - V(a) != V(1/a) para todo a (284 comprobaciones), aunque
             comparten razon cruzada y sombras;
           - el numero de pares no ordenados distintos {a,b} con V(a)
             proyectivamente equivalente a V(b) es 142 (todos {a,-a});
             hay 142 clases de equivalencia de tamano 2 en S29; todo par
             equivalente admite exactamente 24 proyectividades (las de Td)
             y todo par no equivalente 0.
  Criterio: H_AUTOMORFISMO_MODULI_29 es VERIFICADA solo si (B1)-(B3) se
  cumplen con 0 errores y los recuentos exactos coinciden.

  [H_SOMBRA_TIPOS_29]
  Para todo a=p/q de S29 y todo primo ell de la frontera propia
  Q=|p q (p+q)(p-q)|, se reducen los 16 representantes primitivos modulo
  ell a P^2(F_ell) (normalizados con primer no nulo igual a 1) y se separa
  la contribucion de o2 y de o1. Para cada punto imagen v se define
  (m2(v), m1(v)) = (numero de puntos de o2 que reducen a v, numero de
  puntos de o1 que reducen a v). En P^2(F_ell) se definen, para ell impar:
    T_ell = {[1:s:t] : s,t en {1,-1 mod ell}}             (4 puntos),
    E_ell = {[0:1:1],[0:1:-1],[1:0:1],[1:0:-1],
             [1:1:0],[1:-1:0]}                            (6 puntos),
    V_ell = {[1:0:0],[0:1:0],[0:0:1]}                     (3 puntos).
  Predicciones:
    (S0) No hay imagenes proyectivas nulas; m2 total = 4, m1 total = 12,
         total = 16 en todos los casos punto-primo.
    (S1) ell = 2, p y q ambos impares:
           unico punto [1:1:1] con (m2,m1)=(4,12).
    (S2) ell = 2, exactamente uno de p,q par:
           - si p es par (q impar): [1:1:1] con (4,0), y
             [1:1:0], [1:0:1], [0:1:1] con (0,4) cada uno;
           - si q es par (p impar): [1:1:1] con (4,0), y
             [1:0:0], [0:1:0], [0:0:1] con (0,4) cada uno.
    (S3) ell impar divide p:
           T_ell con (1,0) cada punto; E_ell con (0,2) cada punto;
           ningun otro punto imagen.
    (S4) ell impar divide q:
           T_ell con (1,0) cada punto; V_ell con (0,4) cada punto;
           ningun otro punto imagen.
    (S5) ell impar divide p-q o p+q:
           T_ell con (1,3) cada punto; ningun otro punto imagen.
  (Para ell impar las categorias p, q, p-q, p+q son excluyentes por
  gcd(p,q)=1.) No se fija de antemano el numero total de casos
  punto-primo; se reportan los recuentos observados por categoria.
  Criterio: H_SOMBRA_TIPOS_29 es VERIFICADA solo si (S0)-(S5) se cumplen
  para todos los casos con 0 errores.

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_CONICAS_29_VERIFICADA / _REFUTADA
    H_AUTOMORFISMO_MODULI_29_VERIFICADA / _REFUTADA
    H_SOMBRA_TIPOS_29_VERIFICADA / _REFUTADA

Alcance editorial: no se modifica NOTA_2ADICO.md ni SHA256SUMS.txt ni
custodia-toolkit ni recibos antiguos; no se anaden probes/recibos al
manifiesto; no se integra 2.10/2.11; no se publica Faro/Cuerpo; no se
cierra Pestana 3.
"""

import hashlib
import json
import os
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones29_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones28_z12 as P
import probe_conexiones27_z12 as R
import probe_conexiones26_z12 as Q

P28_SHA_ESPERADO = (
    "314528807d7973a0c2ea3e8b5652a251357f7eb7bec9f26de548ccb88d9554c1"
)
P27_SHA_ESPERADO = (
    "5b090a8c3b305c1e2100c197ccf36e4483abede4eda975f31a333c636d8fd0a0"
)
P26_SHA_ESPERADO = (
    "957c922c04692f269ca1a1881344195c2637e9236f7b47865f79b586489964d7"
)
COMUN_SHA_ESPERADO = (
    "442d29c052dc975e4b8dacae88d94a8b2e18b7ae82177f552da4948192107bb6"
)

N_PUNTOS_ESPERADO = 284
R_ESPERADO = 142
R_RECIP_ESPERADO = 142
PARIDADES_ESPERADAS = {
    "numerador_par": 92,
    "denominador_par": 92,
    "ambos_impares": 100,
}
SIGNOS_ESPERADOS = {"+": 142, "-": 142}
PREVIA_ESPERADA = 1766

EXP_HIST_CONICAS = {
    (5, True): 2052,
    (6, True): 100,
    (6, False): 288,
    (7, False): 12,
    (8, True): 3,
    (8, False): 3,
}
CONICAS_POR_PUNTO = 2458
RANK5_POR_PUNTO = 4296
RANK4_POR_PUNTO = 72
CONICAS_GLOBAL = CONICAS_POR_PUNTO * N_PUNTOS_ESPERADO
PAIRES_NO_ORDENADOS = N_PUNTOS_ESPERADO * (N_PUNTOS_ESPERADO - 1) // 2
PARES_EQ_DISTINTOS = N_PUNTOS_ESPERADO // 2
PARES_NO_EQ_DISTINTOS = PAIRES_NO_ORDENADOS - PARES_EQ_DISTINTOS


# ---------------------------------------------------------------------------
# Utilidades de sellos, muestra y frescura
# ---------------------------------------------------------------------------
def _sha256_archivo(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 16)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def _construir_muestra_29():
    R_set = set()
    for q in range(1, 11):
        for p in list(range(-187, -176)) + list(range(177, 188)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R29 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R29 y R29^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S29")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S29 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S29 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S29 fuera de D")
    muestra = []
    for p, q in sorted(S_set):
        origen = "R" if (p, q) in R_set else "R_reciproco"
        signo = "+" if p > 0 else "-"
        muestra.append(
            (
                Q._nombre_racional(p, q),
                int(p),
                int(q),
                origen,
                signo,
                Q._paridad(p, q),
            )
        )
    return muestra, R_set, R_recip, S_set


def _construir_previa_1766():
    previa_962, _etapas = Q._construir_previa_962()
    _m26, _R26, _R26r, S26 = Q._construir_muestra_26()
    _m27, _R27, _R27r, S27 = R._construir_muestra_27()
    _m28, _R28, _R28r, S28 = P._construir_muestra_28()
    if (
        len(previa_962) != 962
        or len(S26) != 256
        or len(S27) != 276
        or len(S28) != 272
    ):
        raise AssertionError("componentes de la cadena previa inesperados")
    if (
        (previa_962 & S26)
        or (previa_962 & S27)
        or (previa_962 & S28)
        or (S26 & S27)
        or (S26 & S28)
        or (S27 & S28)
    ):
        raise AssertionError("cadena previa no disjunta")
    union = previa_962 | S26 | S27 | S28
    if len(union) != PREVIA_ESPERADA:
        raise AssertionError("union previa esperada 1766")
    return union, previa_962, S26, S27, S28


# ---------------------------------------------------------------------------
# Conicas exactas
# ---------------------------------------------------------------------------
def _canon_coeff(vec):
    g = 0
    for x in vec:
        if not isinstance(x, int):
            raise AssertionError("coeficiente no entero")
        g = gcd(g, abs(x))
    if g == 0:
        return None
    out = [int(x) // g for x in vec]
    for x in out:
        if x != 0:
            if x < 0:
                out = [-y for y in out]
            break
    return tuple(out)


def _fila_conica(u):
    x, y, z = u
    return (x * x, y * y, z * z, x * y, x * z, y * z)


def _eval_conica(c, u):
    A, B, C, D, E, F = c
    x, y, z = u
    return A * x * x + B * y * y + C * z * z + D * x * y + E * x * z + F * y * z


def _det_conica(c):
    A, B, C, D, E, F = c
    M = ((2 * A, D, E), (D, 2 * B, F), (E, F, 2 * C))
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def _null_conica(rows):
    # rows: 5 listas de 6 enteros. Eliminacion fraction-free de 5x6.
    A = [list(r) for r in rows]
    m = 5
    n = 6
    piv_cols = []
    r = 0
    c = 0
    denom = 1
    while r < m and c < n:
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            c += 1
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        pivot = A[r][c]
        rowr = A[r]
        for i in range(r + 1, m):
            rowi = A[i]
            aik = rowi[c]
            for j in range(c + 1, n):
                rowi[j] = (rowi[j] * pivot - aik * rowr[j]) // denom
            rowi[c] = 0
        denom = pivot
        piv_cols.append(c)
        r += 1
        c += 1
    if r < 5:
        return None
    free = [j for j in range(n) if j not in piv_cols]
    if len(free) != 1:
        return None
    f = free[0]
    x = [Fraction(0)] * n
    x[f] = Fraction(1)
    for i in range(4, -1, -1):
        pc = piv_cols[i]
        s = Fraction(0)
        for j in range(pc + 1, n):
            if x[j]:
                s += A[i][j] * x[j]
        if A[i][pc] == 0:
            return None
        x[pc] = -s / A[i][pc]
    den = 1
    for v in x:
        den = lcm(den, v.denominator)
    ints = [int(v * den) for v in x]
    return _canon_coeff(ints)


def _rango_filas(rows):
    # Rango exacto por eliminacion fraccion-libre (Bareiss). Solo enteros.
    A = [list(r) for r in rows]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    r = 0
    prev = 1
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for i in range(r + 1, m):
            aik = A[i][c]
            for j in range(c + 1, n):
                num = A[i][j] * pv - aik * A[r][j]
                if num % prev != 0:
                    raise AssertionError("division no exacta en rango")
                A[i][j] = num // prev
            A[i][c] = 0
        prev = pv
        r += 1
        if r == m:
            break
    return r


def _producto_rectas(L, M):
    a, b, c = L
    d, e, f = M
    return _canon_coeff(
        [
            a * d,
            b * e,
            c * f,
            a * e + b * d,
            a * f + c * d,
            b * f + c * e,
        ]
    )


def _conicas_esperadas_especiales(p, q, reps, rich_pts, orb2):
    # Predicciones (C2)-(C5) a partir solo de la estructura y de p,q.
    rich_sets = [set(x) for x in rich_pts]
    # (C2): pares de rectas ricas que comparten 1 punto en X (de o2).
    deg7 = {}
    deg8 = {}
    adyacentes_por_rica = [0] * 6
    opuestos_por_rica = [0] * 6
    for k in range(6):
        for l in range(k + 1, 6):
            inter = rich_sets[k] & rich_sets[l]
            c = _producto_rectas(P.RICH[k], P.RICH[l])
            if len(inter) == 1:
                i = next(iter(inter))
                if not orb2[i]:
                    raise AssertionError(
                        "interseccion de rectas ricas no es de o2"
                    )
                deg7[c] = (k, l, i)
                adyacentes_por_rica[k] += 1
                adyacentes_por_rica[l] += 1
            elif len(inter) == 0:
                deg8[c] = (k, l)
                opuestos_por_rica[k] += 1
                opuestos_por_rica[l] += 1
            else:
                raise AssertionError("pares de ricas con interseccion >1")
    if len(deg7) != 12 or any(x != 4 for x in adyacentes_por_rica):
        raise AssertionError("pares adyacentes de ricas inesperados")
    if len(deg8) != 3 or any(x != 1 for x in opuestos_por_rica):
        raise AssertionError("pares opuestos de ricas inesperados")
    # (C5): rectas simples disjuntas de cada recta rica.
    lineas_simples = {}
    for i, j in combinations(range(16), 2):
        w = P._primitivo3(P._cruz(reps[i], reps[j]))
        if w not in lineas_simples:
            pts = frozenset(
                t for t, u in enumerate(reps) if P._dot(w, u) == 0
            )
            lineas_simples[w] = pts
        if len(lineas_simples[w]) not in (2, 4):
            raise AssertionError("recta con numero de puntos inesperado")
    deg6 = {}
    for k in range(6):
        Lset = rich_sets[k]
        cuenta = 0
        for w, pts in lineas_simples.items():
            if len(pts) != 2:
                continue
            if pts & Lset:
                continue
            c = _producto_rectas(P.RICH[k], w)
            if c in deg6:
                raise AssertionError("conica deg6 duplicada")
            deg6[c] = (k, w, pts)
            cuenta += 1
        if cuenta != 48:
            raise AssertionError("rectas simples disjuntas esperadas 48")
    if len(deg6) != 288:
        raise AssertionError("deg6 esperadas 288")
    # (C4): tres conicas diagonales suaves.
    p2 = p * p
    q2 = q * q
    d = p2 + q2
    smooth8 = set()
    for vec in (
        (d, -q2, -q2, 0, 0, 0),
        (-q2, d, -q2, 0, 0, 0),
        (-q2, -q2, d, 0, 0, 0),
    ):
        c = _canon_coeff(list(vec))
        if c is None:
            raise AssertionError("conica diagonal nula")
        smooth8.add(c)
    if len(smooth8) != 3:
        raise AssertionError("conicas diagonales no son 3")
    return deg6, deg7, deg8, smooth8


def _evaluar_conicas(datos, agg):
    def ejemplo(tag, p, q, *rest):
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [str(tag), int(p), int(q)] + [str(x) for x in rest]
            )

    for p, q, reps, orb2, rich_pts in datos:
        agg["puntos"] += 1
        rich_sets = [set(x) for x in rich_pts]
        linemem = [
            [i in rich_sets[k] for i in range(16)] for k in range(6)
        ]
        filas = [_fila_conica(u) for u in reps]
        conics = {}
        rank4 = 0
        special3 = 0
        generic_ok = 0
        generic_none = 0
        for inds in combinations(range(16), 5):
            hit = None
            for k in range(6):
                cnt = (
                    linemem[k][inds[0]]
                    + linemem[k][inds[1]]
                    + linemem[k][inds[2]]
                    + linemem[k][inds[3]]
                    + linemem[k][inds[4]]
                )
                if cnt >= 3:
                    hit = (k, cnt)
                    break
            if hit is not None:
                k, cnt = hit
                if cnt == 4:
                    rk = _rango_filas([filas[i] for i in inds])
                    if rk != 4:
                        agg["errores_rank"] += 1
                        ejemplo("rank4_inesperado", p, q, rk)
                    else:
                        rank4 += 1
                    continue
                if cnt != 3:
                    raise AssertionError("conteo de recta rica inesperado")
                others = [i for i in inds if not linemem[k][i]]
                if len(others) != 2:
                    raise AssertionError("otros puntos esperados 2")
                rk = _rango_filas([filas[i] for i in inds])
                if rk != 5:
                    agg["errores_rank"] += 1
                    ejemplo("rank5_rico_inesperado", p, q, rk)
                    continue
                L = P.RICH[k]
                M = P._primitivo3(
                    P._cruz(reps[others[0]], reps[others[1]])
                )
                c = _producto_rectas(L, M)
                if c is None:
                    raise AssertionError("producto de rectas nulo")
                special3 += 1
            else:
                c = _null_conica([filas[i] for i in inds])
                if c is None:
                    generic_none += 1
                    continue
                generic_ok += 1
            if c not in conics:
                pts = tuple(
                    i
                    for i, u in enumerate(reps)
                    if _eval_conica(c, u) == 0
                )
                conics[c] = pts
        agg["subconjuntos_rank4"] += rank4
        agg["subconjuntos_rank5"] += special3 + generic_ok
        agg["subconjuntos_genericos_fallidos"] += generic_none
        if rank4 != RANK4_POR_PUNTO:
            agg["errores_rank"] += 1
            ejemplo("rank4", p, q, rank4)
        if special3 + generic_ok != RANK5_POR_PUNTO or generic_none != 0:
            agg["errores_rank"] += 1
            ejemplo(
                "rank5", p, q, special3, generic_ok, generic_none
            )
        if len(conics) != CONICAS_POR_PUNTO:
            agg["errores_total"] += 1
            ejemplo("total", p, q, len(conics))

        hist = Counter()
        deg_by_n = {}
        smooth_by_n = {}
        for c, pts in conics.items():
            n = len(pts)
            sm = _det_conica(c) != 0
            hist[(n, sm)] += 1
            if sm:
                smooth_by_n.setdefault(n, set()).add(c)
            else:
                deg_by_n.setdefault(n, set()).add(c)
            if n < 5 or n > 16:
                agg["errores_n"] += 1
                ejemplo("n", p, q, n)

        if dict(hist) != EXP_HIST_CONICAS:
            agg["errores_hist"] += 1
            ejemplo(
                "hist", p, q,
                sorted((("%d_%s" % (n, "suave" if sm else "deg")), v)
                       for (n, sm), v in hist.items()),
            )

        try:
            deg6_exp, deg7_exp, deg8_exp, smooth8_exp = (
                _conicas_esperadas_especiales(p, q, reps, rich_pts, orb2)
            )
        except AssertionError as exc:
            agg["errores_esperadas_especiales"] += 1
            ejemplo("esperadas", p, q, exc)
            continue

        deg6_obs = deg_by_n.get(6, set())
        deg7_obs = deg_by_n.get(7, set())
        deg8_obs = deg_by_n.get(8, set())
        smooth8_obs = smooth_by_n.get(8, set())
        smooth5_obs = smooth_by_n.get(5, set())
        smooth6_obs = smooth_by_n.get(6, set())

        if deg6_obs != set(deg6_exp):
            agg["errores_deg6"] += 1
            ejemplo("deg6", p, q, len(deg6_obs), len(deg6_exp))
        if deg7_obs != set(deg7_exp):
            agg["errores_deg7"] += 1
            ejemplo("deg7", p, q, len(deg7_obs), len(deg7_exp))
        if deg8_obs != set(deg8_exp):
            agg["errores_deg8"] += 1
            ejemplo("deg8", p, q, len(deg8_obs), len(deg8_exp))
        if smooth8_obs != smooth8_exp:
            agg["errores_smooth8"] += 1
            ejemplo("smooth8", p, q, len(smooth8_obs), len(smooth8_exp))

        # Comprobaciones de punto/conica para las especiales.
        for c in deg6_obs:
            pts = set(conics[c])
            if c not in deg6_exp:
                agg["errores_deg6_pts"] += 1
                ejemplo("deg6extra", p, q)
                continue
            k, w, m_pts = deg6_exp[c]
            mset = set(m_pts)
            if (
                len(pts) != 6
                or pts != (rich_sets[k] | mset)
                or len(mset) != 2
                or (mset & rich_sets[k])
                or sum(1 for j in range(6) if rich_sets[j] <= pts) != 1
            ):
                agg["errores_deg6_pts"] += 1
                ejemplo("deg6pts", p, q, len(pts))
        for c in deg7_obs:
            pts = set(conics[c])
            if c not in deg7_exp:
                agg["errores_deg7_pts"] += 1
                ejemplo("deg7extra", p, q)
                continue
            k, l, inter_i = deg7_exp[c]
            if len(pts) != 7:
                agg["errores_deg7_pts"] += 1
                ejemplo("deg7n", p, q, len(pts))
            if pts != (rich_sets[k] | rich_sets[l]):
                agg["errores_deg7_pts"] += 1
                ejemplo("deg7pts", p, q)
            if not orb2[inter_i] or inter_i not in pts:
                agg["errores_deg7_pts"] += 1
                ejemplo("deg7o2", p, q)
        for c in deg8_obs:
            pts = set(conics[c])
            if c not in deg8_exp:
                agg["errores_deg8_pts"] += 1
                ejemplo("deg8extra", p, q)
                continue
            k, l = deg8_exp[c]
            if len(pts) != 8:
                agg["errores_deg8_pts"] += 1
                ejemplo("deg8n", p, q, len(pts))
            if pts != (rich_sets[k] | rich_sets[l]):
                agg["errores_deg8_pts"] += 1
                ejemplo("deg8pts", p, q)
            if rich_sets[k] & rich_sets[l]:
                agg["errores_deg8_pts"] += 1
                ejemplo("deg8disj", p, q)
        for c in smooth8_obs:
            if len(conics[c]) != 8:
                agg["errores_smooth8_pts"] += 1
                ejemplo("smooth8n", p, q, len(conics[c]))

        if len(deg6_obs) != 288:
            agg["errores_deg6"] += 1
        if len(deg7_obs) != 12:
            agg["errores_deg7"] += 1
        if len(deg8_obs) != 3:
            agg["errores_deg8"] += 1
        if len(smooth8_obs) != 3:
            agg["errores_smooth8"] += 1
        if len(smooth5_obs) != 2052:
            agg["errores_smooth5"] += 1
            ejemplo("smooth5", p, q, len(smooth5_obs))
        if len(smooth6_obs) != 100:
            agg["errores_smooth6"] += 1
            ejemplo("smooth6", p, q, len(smooth6_obs))

        # Acumulados globales de histograma (solo enteros).
        for (n, sm), v in hist.items():
            clave = "%d_%s" % (n, "suave" if sm else "deg")
            agg["hist_global"][clave] += int(v)


# ---------------------------------------------------------------------------
# Estructura de incidencia, automorfismos Td y equivalencia proyectiva
# ---------------------------------------------------------------------------
def _permutacion_td_sobre_o2():
    # Para cada elemento de Td, su permutacion de los 4 vertices fijos de o2.
    o2 = [
        (1, 1, 1),
        (1, -1, -1),
        (-1, 1, -1),
        (-1, -1, 1),
    ]
    o2_canon = [P._primitivo3(u) for u in o2]
    idx = {u: i for i, u in enumerate(o2_canon)}
    out = []
    for perm, signs in Q._GRUPO_TD:
        img = []
        for u in o2:
            v = Q._APLICAR_TD(perm, signs, u)
            img.append(idx[P._primitivo3(v)])
        out.append((perm, signs, tuple(img)))
    return out


def _evaluar_estructura_y_aut(datos, agg):
    def ejemplo(tag, p, q, *rest):
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [str(tag), int(p), int(q)] + [str(x) for x in rest]
            )

    td_accion = _permutacion_td_sobre_o2()
    if len(td_accion) != 24:
        raise AssertionError("Td no tiene 24 elementos")
    perm_o2_global = set(x[2] for x in td_accion)
    if len(perm_o2_global) != 24:
        raise AssertionError("Td no actua fielmente sobre o2")

    sets_por_punto = {}
    imagenes_td = {}
    for p, q, reps, orb2, rich_pts in datos:
        agg["puntos"] += 1
        X = set(reps)
        sets_por_punto[(p, q)] = frozenset(reps)
        # (B1) estructura.
        if (
            len(X) != 16
            or sum(1 for b in orb2 if b) != 4
            or sum(1 for b in orb2 if not b) != 12
        ):
            agg["errores_estructura"] += 1
            ejemplo("clases", p, q, len(X))
            continue
        rich_ok = True
        for k, w in enumerate(P.RICH):
            idx = rich_pts[k]
            if len(idx) != 4:
                rich_ok = False
            else:
                n2 = sum(1 for i in idx if orb2[i])
                if n2 != 2:
                    rich_ok = False
        if not rich_ok:
            agg["errores_estructura"] += 1
            ejemplo("ricas", p, q, [len(x) for x in rich_pts])
        # Incidencia de cada punto en rectas ricas.
        inc = [0] * 16
        for idx in rich_pts:
            for i in idx:
                inc[i] += 1
        for i in range(16):
            exp = 3 if orb2[i] else 1
            if inc[i] != exp:
                agg["errores_estructura"] += 1
                ejemplo("inc", p, q, i, inc[i], exp)
                break
        # Los 4 puntos de o2 forman marco proyectivo (ninguno 3 colineal).
        o2_idx = [i for i, b in enumerate(orb2) if b]
        if len(o2_idx) != 4:
            agg["errores_estructura"] += 1
            ejemplo("o2num", p, q, len(o2_idx))
        else:
            for i, j, k in combinations(o2_idx, 3):
                if P._det3(reps[i], reps[j], reps[k]) == 0:
                    agg["errores_estructura"] += 1
                    ejemplo("o2col", p, q, i, j, k)
        # Ternas colineales: solo las 24 de las rectas ricas.
        expected_triples = set()
        for idx in rich_pts:
            for tri in combinations(idx, 3):
                expected_triples.add(tuple(sorted(tri)))
        observed_triples = set()
        for i, j, k in combinations(range(16), 3):
            if P._det3(reps[i], reps[j], reps[k]) == 0:
                observed_triples.add((i, j, k))
        if observed_triples != expected_triples or len(observed_triples) != 24:
            agg["errores_estructura"] += 1
            ejemplo(
                "ternas", p, q,
                len(observed_triples), len(expected_triples),
            )
        # (B2) Td preserva X y actua fielmente en o2.
        preserva = 0
        permisos_punto = set()
        imgs_td = []
        for perm, signs, perm_o2 in td_accion:
            img = frozenset(
                P._primitivo3(Q._APLICAR_TD(perm, signs, u)) for u in reps
            )
            imgs_td.append(img)
            if img == X:
                preserva += 1
            permisos_punto.add(perm_o2)
        imagenes_td[(p, q)] = imgs_td
        agg["td_preservaciones_totales"] += preserva
        if preserva != 24:
            agg["errores_td"] += 1
            ejemplo("tdpres", p, q, preserva)
        if permisos_punto != perm_o2_global:
            agg["errores_td"] += 1
            ejemplo("tdperm", p, q, len(permisos_punto))
        else:
            agg["puntos_td_fiel_24"] += 1

    # (B3) Igualdad de conjuntos y equivalencia proyectiva.
    # Primero V(a)=V(-a) y V(a)!=V(1/a).
    for p, q, reps, orb2, rich_pts in datos:
        S = sets_por_punto[(p, q)]
        neg = (-p, q)
        rec = Q._reciproco(p, q)
        if neg not in sets_por_punto:
            agg["errores_equivalencia"] += 1
            ejemplo("neg_fuera", p, q)
            continue
        if sets_por_punto[neg] == S:
            agg["chequeos_v_igual_neg"] += 1
        else:
            agg["errores_equivalencia"] += 1
            ejemplo("v_neg", p, q)
        if rec in sets_por_punto and sets_por_punto[rec] != S:
            agg["chequeos_v_dist_recip"] += 1
        else:
            agg["errores_equivalencia"] += 1
            ejemplo("v_recip", p, q)

    # Todos los pares no ordenados de puntos distintos de S29.
    claves = [(p, q) for p, q, _r, _o, _rp in datos]
    # claves ya ordenadas por (p,q) porque muestra se construyo sorted(S).
    for idx_i in range(len(claves)):
        p1, q1 = claves[idx_i]
        S1 = sets_por_punto[(p1, q1)]
        imgs1 = imagenes_td.get((p1, q1))
        for idx_j in range(idx_i + 1, len(claves)):
            p2, q2 = claves[idx_j]
            S2 = sets_por_punto[(p2, q2)]
            agg["pares_no_ordenados_chequeados"] += 1
            iguales = S1 == S2
            es_neg = (p1 == -p2 and q1 == q2)
            if imgs1 is None:
                agg["errores_equivalencia"] += 1
                agg["errores_mapas_td"] += 1
                ejemplo("mapas_td_sin_datos", p1, q1)
                mapas = -1
            else:
                mapas = sum(1 for img in imgs1 if img == S2)
            if iguales:
                agg["pares_iguales_distintos"] += 1
                if mapas == 24:
                    agg["pares_eq_mapas_24"] += 1
                else:
                    agg["errores_equivalencia"] += 1
                    agg["errores_mapas_td"] += 1
                    ejemplo("mapas_eq", p1, q1, p2, q2, mapas)
                if not es_neg:
                    agg["errores_equivalencia"] += 1
                    ejemplo("igual_no_neg", p1, q1, p2, q2)
                else:
                    agg["pares_eq_distintos_neg"] += 1
            else:
                if mapas == 0:
                    agg["pares_noeq_mapas_0"] += 1
                else:
                    agg["errores_equivalencia"] += 1
                    agg["errores_mapas_td"] += 1
                    ejemplo("mapas_noeq", p1, q1, p2, q2, mapas)
                if es_neg:
                    agg["errores_equivalencia"] += 1
                    ejemplo("neg_no_igual", p1, q1, p2, q2)
                else:
                    agg["pares_no_eq_distintos"] += 1
    # Clases de equivalencia inducidas (deben ser 142 de tamano 2).
    vistos = set()
    clases = 0
    for p, q in claves:
        if (p, q) in vistos:
            continue
        clases += 1
        S = sets_por_punto[(p, q)]
        clase = [c for c in claves if sets_por_punto[c] == S]
        if len(clase) != 2 or (-p, q) not in clase:
            agg["errores_equivalencia"] += 1
            ejemplo("clase", p, q, len(clase))
        for c in clase:
            vistos.add(c)
    agg["clases_equivalencia"] = clases


# ---------------------------------------------------------------------------
# Sombras con tipos de orbita
# ---------------------------------------------------------------------------
def _canon_mod(v, ell):
    t = tuple(int(x) % ell for x in v)
    if t == (0, 0, 0):
        return None
    r = None
    for x in t:
        if x % ell != 0:
            r = x
            break
    if r is None:
        return None
    inv = pow(r, -1, ell)
    return tuple((x * inv) % ell for x in t)


def _puntos_T(ell):
    out = set()
    for s in (1, ell - 1):
        for t in (1, ell - 1):
            out.add(_canon_mod((1, s, t), ell))
    return out


def _puntos_E(ell):
    out = set()
    for v in (
        (0, 1, 1),
        (0, 1, ell - 1),
        (1, 0, 1),
        (1, 0, ell - 1),
        (1, 1, 0),
        (1, ell - 1, 0),
    ):
        out.add(_canon_mod(v, ell))
    return out


def _puntos_V(ell):
    return {
        _canon_mod((1, 0, 0), ell),
        _canon_mod((0, 1, 0), ell),
        _canon_mod((0, 0, 1), ell),
    }


def _prediccion_sombra_tipos(p, q, ell):
    if ell == 2:
        if p % 2 == 1 and q % 2 == 1:
            return {"2_ambos_impares": {(1, 1, 1): (4, 12)}}
        if p % 2 == 0:
            pred = {(1, 1, 1): (4, 0)}
            for v in ((1, 1, 0), (1, 0, 1), (0, 1, 1)):
                pred[v] = (0, 4)
            return {"2_p_par": pred}
        pred = {(1, 1, 1): (4, 0)}
        for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            pred[v] = (0, 4)
        return {"2_q_par": pred}
    T = _puntos_T(ell)
    if p % ell == 0:
        pred = {v: (1, 0) for v in T}
        for v in _puntos_E(ell):
            pred[v] = (0, 2)
        return {"ell_impar_p": pred}
    if q % ell == 0:
        pred = {v: (1, 0) for v in T}
        for v in _puntos_V(ell):
            pred[v] = (0, 4)
        return {"ell_impar_q": pred}
    if (p - q) % ell == 0 or (p + q) % ell == 0:
        return {"ell_impar_pmasq_menosq": {v: (1, 3) for v in T}}
    raise AssertionError("primo de frontera sin categoria")


def _categoria_sombra_tipos(p, q, ell):
    pred = _prediccion_sombra_tipos(p, q, ell)
    if len(pred) != 1:
        raise AssertionError("categoria ambigua")
    return next(iter(pred))


def _evaluar_sombras_tipos(datos, agg):
    def ejemplo(tag, p, q, *rest):
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [str(tag), int(p), int(q)] + [str(x) for x in rest]
            )

    for p, q, reps, orb2, _rich_pts in datos:
        Qv = Q._Q(p, q)
        for ell in sorted(Q._factores_primos(Qv)):
            try:
                pred_wrap = _prediccion_sombra_tipos(p, q, ell)
            except AssertionError:
                agg["errores_categoria"] += 1
                agg["errores_sombra"] += 1
                ejemplo("catsin", p, q, ell)
                continue
            cat = next(iter(pred_wrap))
            pred = pred_wrap[cat]
            agg["casos_sombra"] += 1
            agg["casos_por_categoria"][cat] += 1
            if ell == 2:
                agg["casos_por_categoria_2"][cat] += 1
            else:
                agg["casos_por_categoria_impar"][cat] += 1
            obs = {}
            nulos = 0
            tot2 = 0
            tot1 = 0
            for u, is2 in zip(reps, orb2):
                v = _canon_mod(u, ell)
                if v is None:
                    nulos += 1
                    continue
                if is2:
                    tot2 += 1
                else:
                    tot1 += 1
                a, b = obs.get(v, (0, 0))
                if is2:
                    obs[v] = (a + 1, b)
                else:
                    obs[v] = (a, b + 1)
            if nulos:
                agg["errores_sombra_cero"] += nulos
            if tot2 != 4 or tot1 != 12:
                agg["errores_sombra_totales"] += 1
                ejemplo("tot", p, q, ell, tot2, tot1)
            if obs != pred:
                agg["errores_sombra"] += 1
                ejemplo(
                    "mapa", p, q, ell, cat,
                    sorted((v, obs[v]) for v in obs),
                )


# ---------------------------------------------------------------------------
# Autotest sintetico (no usa S29 salvo su composicion ya fijada)
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_29()
    if (
        len(R_set) != R_ESPERADO
        or len(R_recip) != R_RECIP_ESPERADO
        or len(S_set) != N_PUNTOS_ESPERADO
        or len(muestra) != N_PUNTOS_ESPERADO
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 29")
    if Counter(Q._paridad(p, q) for p, q in S_set) != PARIDADES_ESPERADAS:
        raise AssertionError("autotest paridades 29")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != SIGNOS_ESPERADOS:
        raise AssertionError("autotest signos 29")
    casos += 1

    if P._primitivo3((0, -2, 4)) != (0, 1, -2):
        raise AssertionError("autotest primitivo3")
    if P._cruz((1, 0, 0), (0, 1, 0)) != (0, 0, 1):
        raise AssertionError("autotest cruz")
    if _canon_coeff([2, -4, 0, 0, 0, 0]) != (1, -2, 0, 0, 0, 0):
        raise AssertionError("autotest canon_coeff")
    casos += 1

    # Cinco puntos de la conica x^2 + y^2 - z^2 = 0.
    pts_conica = [
        (3, 4, 5),
        (3, -4, 5),
        (4, 3, 5),
        (4, -3, 5),
        (1, 0, 1),
    ]
    c = _null_conica([_fila_conica(u) for u in pts_conica])
    if c != (1, 1, -1, 0, 0, 0):
        raise AssertionError("autotest null_conica: %r" % (c,))
    if _det_conica(c) == 0:
        raise AssertionError("autotest conica suave")
    if _producto_rectas((1, 0, 0), (0, 1, 0)) != (0, 0, 0, 1, 0, 0):
        raise AssertionError("autotest producto_rectas")
    if _det_conica((0, 0, 0, 1, 0, 0)) != 0:
        raise AssertionError("autotest conica degenerada")
    casos += 1

    # Prediccion de sombra para un caso sintetico de ell=2 (p par, q impar).
    pred = _prediccion_sombra_tipos(166, 1, 2)
    if pred != {
        "2_p_par": {
            (1, 1, 1): (4, 0),
            (1, 1, 0): (0, 4),
            (1, 0, 1): (0, 4),
            (0, 1, 1): (0, 4),
        }
    }:
        raise AssertionError("autotest sombra 2 p par")
    pred2 = _prediccion_sombra_tipos(177, 1, 3)
    if "ell_impar_p" not in pred2:
        raise AssertionError("autotest sombra impar p")
    pred3 = _prediccion_sombra_tipos(3, 7, 7)
    if "ell_impar_q" not in pred3:
        raise AssertionError("autotest sombra impar q")
    pred4 = _prediccion_sombra_tipos(167, 1, 3)
    if "ell_impar_pmasq_menosq" not in pred4:
        raise AssertionError("autotest sombra impar p+-q")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    p28_sha = _sha256_archivo(os.path.join(ROOT, "probe_conexiones28_z12.py"))
    if p28_sha != P28_SHA_ESPERADO:
        raise SystemExit("SHA de probe 28 inesperado: %s" % p28_sha)
    p27_sha = _sha256_archivo(os.path.join(ROOT, "probe_conexiones27_z12.py"))
    if p27_sha != P27_SHA_ESPERADO:
        raise SystemExit("SHA de probe 27 inesperado: %s" % p27_sha)
    p26_sha = _sha256_archivo(os.path.join(ROOT, "probe_conexiones26_z12.py"))
    if p26_sha != P26_SHA_ESPERADO:
        raise SystemExit("SHA de probe 26 inesperado: %s" % p26_sha)
    comun_sha = _sha256_archivo(os.path.join(ROOT, "comun.py"))
    if comun_sha != COMUN_SHA_ESPERADO:
        raise SystemExit("SHA de comun.py inesperado: %s" % comun_sha)

    sellos_antes = Q._verificar_sellos()
    auto = _autotest()

    muestra, R_set, R_recip, S_set = _construir_muestra_29()
    previa_1766, previa_962, S26, S27, S28 = _construir_previa_1766()

    # Construir datos geometricos por punto una sola vez.
    datos = []
    errores_base = 0
    for nm, p, q, origen, signo, paridad in muestra:
        V = Q._to4(Q._z16_coords(p, q))
        MV = Q._reps_por_clave(V)
        claves = sorted(MV)
        o1keys = set(
            Q._proj_qphi(x) for x in Q._to4(Q._orbita_td((p, q, q)))
        )
        o2keys = set(
            Q._proj_qphi(x)
            for x in Q._to4(Q._orbita_td((-2 * q, -2 * q, -2 * q)))
        )
        ckeys = set(claves)
        if (
            len(V) != 16
            or len(claves) != 16
            or len(o1keys) != 12
            or len(o2keys) != 4
            or (o1keys & o2keys)
            or (o1keys | o2keys) != ckeys
        ):
            errores_base += 1
            continue
        reps = []
        for k in claves:
            r = MV[k]
            if r[3] != (0, 0) or any(r[i][1] != 0 for i in range(4)):
                errores_base += 1
            reps.append(P._primitivo3((r[0][0], r[1][0], r[2][0])))
        if len(set(reps)) != 16:
            errores_base += 1
        orb2 = [k in o2keys for k in claves]
        rich_pts = [
            tuple(
                i for i, u in enumerate(reps) if P._dot(w, u) == 0
            )
            for w in P.RICH
        ]
        datos.append((int(p), int(q), reps, orb2, rich_pts))

    agg_conicas = {
        "puntos": 0,
        "subconjuntos_rank4": 0,
        "subconjuntos_rank5": 0,
        "subconjuntos_genericos_fallidos": 0,
        "hist_global": Counter(),
        "errores_rank": 0,
        "errores_total": 0,
        "errores_n": 0,
        "errores_hist": 0,
        "errores_esperadas_especiales": 0,
        "errores_deg6": 0,
        "errores_deg7": 0,
        "errores_deg8": 0,
        "errores_smooth8": 0,
        "errores_deg6_pts": 0,
        "errores_deg7_pts": 0,
        "errores_deg8_pts": 0,
        "errores_smooth8_pts": 0,
        "errores_smooth5": 0,
        "errores_smooth6": 0,
        "ejemplos_error": [],
    }
    _evaluar_conicas(datos, agg_conicas)

    agg_aut = {
        "puntos": 0,
        "td_preservaciones_totales": 0,
        "puntos_td_fiel_24": 0,
        "errores_estructura": 0,
        "errores_td": 0,
        "errores_equivalencia": 0,
        "errores_mapas_td": 0,
        "pares_eq_mapas_24": 0,
        "pares_noeq_mapas_0": 0,
        "chequeos_v_igual_neg": 0,
        "chequeos_v_dist_recip": 0,
        "pares_no_ordenados_chequeados": 0,
        "pares_iguales_distintos": 0,
        "pares_eq_distintos_neg": 0,
        "pares_no_eq_distintos": 0,
        "clases_equivalencia": 0,
        "ejemplos_error": [],
    }
    _evaluar_estructura_y_aut(datos, agg_aut)

    agg_sombra = {
        "casos_sombra": 0,
        "casos_por_categoria": Counter(),
        "casos_por_categoria_2": Counter(),
        "casos_por_categoria_impar": Counter(),
        "errores_sombra": 0,
        "errores_sombra_cero": 0,
        "errores_sombra_totales": 0,
        "errores_categoria": 0,
        "ejemplos_error": [],
    }
    _evaluar_sombras_tipos(datos, agg_sombra)

    # Condiciones de muestra.
    cond_muestra = {
        "composicion_S29_284": bool(
            len(R_set) == R_ESPERADO
            and len(R_recip) == R_RECIP_ESPERADO
            and len(S_set) == N_PUNTOS_ESPERADO
            and len(muestra) == N_PUNTOS_ESPERADO
            and len(R_set & R_recip) == 0
            and Counter(Q._paridad(p, q) for p, q in S_set)
            == PARIDADES_ESPERADAS
            and sum(1 for _n, _p, _q, _o, s, _pa in muestra if s == "+")
            == 142
            and all(
                ("+" if p > 0 else "-") == s
                for _n, p, _q, _o, s, _pa in muestra
            )
        ),
        "S29_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S29_disjunta_previa_1766": bool(
            len(previa_1766) == PREVIA_ESPERADA
            and len(S_set & previa_1766) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
            and len(S_set & S28) == 0
        ),
    }

    # Condiciones de H_CONICAS_29.
    cond_conicas = dict(cond_muestra)
    cond_conicas.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "rank4_72_y_rank5_4296_por_punto": bool(
                agg_conicas["errores_rank"] == 0
                and agg_conicas["subconjuntos_rank4"]
                == RANK4_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_conicas["subconjuntos_rank5"]
                == RANK5_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_conicas["subconjuntos_genericos_fallidos"] == 0
            ),
            "total_2458_por_punto": bool(
                agg_conicas["errores_total"] == 0
                and agg_conicas["puntos"] == N_PUNTOS_ESPERADO
            ),
            "histograma_exacto": bool(
                agg_conicas["errores_hist"] == 0
                and agg_conicas["errores_n"] == 0
                and {
                    k: int(v) for k, v in agg_conicas["hist_global"].items()
                }
                == {
                    "%d_%s" % (n, "suave" if sm else "deg"): v
                    for (n, sm), v in sorted(EXP_HIST_CONICAS.items())
                    for v in (v * N_PUNTOS_ESPERADO,)
                }
            ),
            "especiales_deg7_deg8_smooth8_deg6": bool(
                agg_conicas["errores_esperadas_especiales"] == 0
                and agg_conicas["errores_deg6"] == 0
                and agg_conicas["errores_deg7"] == 0
                and agg_conicas["errores_deg8"] == 0
                and agg_conicas["errores_smooth8"] == 0
                and agg_conicas["errores_deg6_pts"] == 0
                and agg_conicas["errores_deg7_pts"] == 0
                and agg_conicas["errores_deg8_pts"] == 0
                and agg_conicas["errores_smooth8_pts"] == 0
            ),
            "suaves_5_y_6_recuentos": bool(
                agg_conicas["errores_smooth5"] == 0
                and agg_conicas["errores_smooth6"] == 0
            ),
        }
    )
    veredicto_conicas = (
        "H_CONICAS_29_VERIFICADA"
        if all(cond_conicas.values())
        else "H_CONICAS_29_REFUTADA"
    )

    # Condiciones de H_AUTOMORFISMO_MODULI_29.
    cond_aut = dict(cond_muestra)
    cond_aut.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "estructura_incidencia_estandar_29": bool(
                agg_aut["errores_estructura"] == 0
                and agg_aut["puntos"] == N_PUNTOS_ESPERADO
            ),
            "td_24_preservan_y_accion_fiel": bool(
                agg_aut["errores_td"] == 0
                and agg_aut["td_preservaciones_totales"]
                == 24 * N_PUNTOS_ESPERADO
                and agg_aut["puntos_td_fiel_24"] == N_PUNTOS_ESPERADO
            ),
            "equivalencia_solo_signo_142_pares": bool(
                agg_aut["errores_equivalencia"] == 0
                and agg_aut["errores_mapas_td"] == 0
                and agg_aut["chequeos_v_igual_neg"] == N_PUNTOS_ESPERADO
                and agg_aut["chequeos_v_dist_recip"] == N_PUNTOS_ESPERADO
                and agg_aut["pares_no_ordenados_chequeados"]
                == PAIRES_NO_ORDENADOS
                and agg_aut["pares_eq_distintos_neg"]
                == PARES_EQ_DISTINTOS
                and agg_aut["pares_no_eq_distintos"]
                == PARES_NO_EQ_DISTINTOS
                and agg_aut["pares_eq_mapas_24"] == PARES_EQ_DISTINTOS
                and agg_aut["pares_noeq_mapas_0"] == PARES_NO_EQ_DISTINTOS
                and agg_aut["clases_equivalencia"] == PARES_EQ_DISTINTOS
            ),
        }
    )
    veredicto_aut = (
        "H_AUTOMORFISMO_MODULI_29_VERIFICADA"
        if all(cond_aut.values())
        else "H_AUTOMORFISMO_MODULI_29_REFUTADA"
    )

    # Condiciones de H_SOMBRA_TIPOS_29.
    cond_sombra = dict(cond_muestra)
    cond_sombra.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "sin_imagenes_nulas": bool(
                agg_sombra["errores_sombra_cero"] == 0
            ),
            "totales_m2_4_m1_12": bool(
                agg_sombra["errores_sombra_totales"] == 0
            ),
            "categorias_validas": bool(
                agg_sombra["errores_categoria"] == 0
                and agg_sombra["casos_sombra"] > 0
            ),
            "mapa_orbita_exacto_por_caso": bool(
                agg_sombra["errores_sombra"] == 0
                and agg_sombra["casos_sombra"] > 0
            ),
        }
    )
    veredicto_sombra = (
        "H_SOMBRA_TIPOS_29_VERIFICADA"
        if all(cond_sombra.values())
        else "H_SOMBRA_TIPOS_29_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    hist_global = {
        k: int(v) for k, v in sorted(agg_conicas["hist_global"].items())
    }
    conds_conicas = {k: bool(v) for k, v in sorted(cond_conicas.items())}
    conds_aut = {k: bool(v) for k, v in sorted(cond_aut.items())}
    conds_sombra = {k: bool(v) for k, v in sorted(cond_sombra.items())}

    salida = {
        "probe": "probe_conexiones29_z12",
        "motor": {
            "importado": "probe_conexiones28_z12.py",
            "sha256_p28": p28_sha,
            "sha256_p28_esperado": P28_SHA_ESPERADO,
            "sha256_p27": p27_sha,
            "sha256_p27_esperado": P27_SHA_ESPERADO,
            "sha256_p26": p26_sha,
            "sha256_p26_esperado": P26_SHA_ESPERADO,
            "sha256_comun": comun_sha,
            "sha256_comun_esperado": COMUN_SHA_ESPERADO,
            "nota": (
                "P29 importa P28 (que importa P27 y P26, y este solo "
                "importa comun.py); no importa "
                "P6/P7/P14/P17/P19/P20/P21/P22/P23/P25."
            ),
        },
        "sellos": {
            "verificados_antes": sellos_antes,
            "verificados_despues": sellos_despues,
            "intactos": bool(sellos_antes == sellos_despues),
        },
        "autotest": auto,
        "muestra": {
            "R": int(len(R_set)),
            "R_reciproco": int(len(R_recip)),
            "S": int(len(S_set)),
            "R_interseccion_R_reciproco": int(len(R_set & R_recip)),
            "S_interseccion_previa_1766": int(len(S_set & previa_1766)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
            "S_interseccion_S27": int(len(S_set & S27)),
            "S_interseccion_S28": int(len(S_set & S28)),
            "paridades": {
                k: int(v)
                for k, v in sorted(
                    Counter(Q._paridad(p, q) for p, q in S_set).items()
                )
            },
            "signos": {
                k: int(v)
                for k, v in sorted(
                    Counter("+" if p > 0 else "-" for p, q in S_set).items()
                )
            },
            "definicion_R": (
                "1<=q<=10, 177<=|p|<=187, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
        },
        "definiciones": {
            "H_CONICAS_29": (
                "Conicas determinadas por 5-subconjuntos de rango 5 de V(a): "
                "72 subconjuntos de rango 4 (4 puntos de una recta rica + 1) "
                "excluidos, 4296 de rango 5; 2458 conicas distintas. "
                "Histograma exacto por numero de puntos N y suavidad, y "
                "clasificacion de las 12 degeneradas N=7, 3 degeneradas N=8 "
                "(uniones de pares de rectas ricas), 3 suaves N=8 "
                "(diagonales (p^2+q^2) x_i^2 - q^2(suma de otras dos)=0) y "
                "288 degeneradas N=6 (recta rica union recta simple "
                "disjunta, 48 por recta rica)."
            ),
            "H_AUTOMORFISMO_MODULI_29": (
                "V(a) mantiene la estructura de 16 puntos en o1=12 y o2=4 "
                "con seis rectas ricas; Aut_{PGL(3,Q)}(V(a)) tiene orden 24 "
                "y coincide con Td ~= S4 (24 matrices monomiales que "
                "preservan el tetraedro o2). Para a,b en S29, V(a) y V(b) "
                "son proyectivamente equivalentes sobre Q sii b=+-a: "
                "V(a)=V(-a) como conjuntos y V(a)!=V(1/a); 142 pares "
                "distintos equivalentes y 142 clases de tamano 2."
            ),
            "H_SOMBRA_TIPOS_29": (
                "Reduccion modulo cada primo de frontera ell con tipo de "
                "orbita: para ell=2 segun paridad (un punto (4,12) o "
                "(4,0) en [1:1:1] mas tres puntos (0,4)); para ell impar "
                "segun ell|p, ell|q o ell|(p+-q), con T_ell, E_ell, V_ell "
                "y multiplicidades (m2,m1) exactas (1,0)/(0,2)/(0,4)/(1,3)."
            ),
        },
        "h_conicas_29": {
            "condiciones": conds_conicas,
            "veredicto": veredicto_conicas,
            "agregado": {
                "puntos": int(agg_conicas["puntos"]),
                "subconjuntos_rank4_totales": int(
                    agg_conicas["subconjuntos_rank4"]
                ),
                "subconjuntos_rank5_totales": int(
                    agg_conicas["subconjuntos_rank5"]
                ),
                "subconjuntos_genericos_fallidos": int(
                    agg_conicas["subconjuntos_genericos_fallidos"]
                ),
                "conicas_globales": int(CONICAS_GLOBAL),
                "histograma_global": hist_global,
                "histograma_esperado_por_punto": {
                    "%d_%s" % (n, "suave" if sm else "deg"): int(v)
                    for (n, sm), v in sorted(EXP_HIST_CONICAS.items())
                },
                "errores_rank": agg_conicas["errores_rank"],
                "errores_total": agg_conicas["errores_total"],
                "errores_n": agg_conicas["errores_n"],
                "errores_hist": agg_conicas["errores_hist"],
                "errores_esperadas_especiales": (
                    agg_conicas["errores_esperadas_especiales"]
                ),
                "errores_deg6": agg_conicas["errores_deg6"],
                "errores_deg7": agg_conicas["errores_deg7"],
                "errores_deg8": agg_conicas["errores_deg8"],
                "errores_smooth8": agg_conicas["errores_smooth8"],
                "errores_deg6_pts": agg_conicas["errores_deg6_pts"],
                "errores_deg7_pts": agg_conicas["errores_deg7_pts"],
                "errores_deg8_pts": agg_conicas["errores_deg8_pts"],
                "errores_smooth8_pts": agg_conicas["errores_smooth8_pts"],
                "errores_smooth5": agg_conicas["errores_smooth5"],
                "errores_smooth6": agg_conicas["errores_smooth6"],
                "ejemplos_error": agg_conicas["ejemplos_error"],
            },
        },
        "h_automorfismo_moduli_29": {
            "condiciones": conds_aut,
            "veredicto": veredicto_aut,
            "agregado": {
                "puntos": int(agg_aut["puntos"]),
                "td_preservaciones_totales": int(
                    agg_aut["td_preservaciones_totales"]
                ),
                "puntos_td_fiel_24": int(agg_aut["puntos_td_fiel_24"]),
                "chequeos_v_igual_neg": int(agg_aut["chequeos_v_igual_neg"]),
                "chequeos_v_dist_recip": int(
                    agg_aut["chequeos_v_dist_recip"]
                ),
                "pares_no_ordenados_chequeados": int(
                    agg_aut["pares_no_ordenados_chequeados"]
                ),
                "pares_iguales_distintos": int(
                    agg_aut["pares_iguales_distintos"]
                ),
                "pares_eq_distintos_neg": int(
                    agg_aut["pares_eq_distintos_neg"]
                ),
                "pares_no_eq_distintos": int(
                    agg_aut["pares_no_eq_distintos"]
                ),
                "clases_equivalencia": int(
                    agg_aut["clases_equivalencia"]
                ),
                "errores_estructura": agg_aut["errores_estructura"],
                "errores_td": agg_aut["errores_td"],
                "errores_equivalencia": agg_aut["errores_equivalencia"],
                "errores_mapas_td": agg_aut["errores_mapas_td"],
                "pares_eq_mapas_24": int(agg_aut["pares_eq_mapas_24"]),
                "pares_noeq_mapas_0": int(
                    agg_aut["pares_noeq_mapas_0"]
                ),
                "ejemplos_error": agg_aut["ejemplos_error"],
            },
        },
        "h_sombra_tipos_29": {
            "condiciones": conds_sombra,
            "veredicto": veredicto_sombra,
            "agregado": {
                "casos_sombra": int(agg_sombra["casos_sombra"]),
                "casos_por_categoria": {
                    k: int(v)
                    for k, v in sorted(
                        agg_sombra["casos_por_categoria"].items()
                    )
                },
                "casos_por_categoria_2": {
                    k: int(v)
                    for k, v in sorted(
                        agg_sombra["casos_por_categoria_2"].items()
                    )
                },
                "casos_por_categoria_impar": {
                    k: int(v)
                    for k, v in sorted(
                        agg_sombra["casos_por_categoria_impar"].items()
                    )
                },
                "errores_sombra": agg_sombra["errores_sombra"],
                "errores_sombra_cero": agg_sombra["errores_sombra_cero"],
                "errores_sombra_totales": (
                    agg_sombra["errores_sombra_totales"]
                ),
                "errores_categoria": agg_sombra["errores_categoria"],
                "ejemplos_error": agg_sombra["ejemplos_error"],
            },
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_CONICAS_29: sobre S29, las conicas determinadas por "
                    "5-subconjuntos de rango 5 de V(a) tienen histograma "
                    "exacto 2052 suaves de 5; 100 suaves y 288 degeneradas "
                    "de 6; 12 degeneradas de 7; 3 suaves y 3 degeneradas "
                    "de 8; con las degeneradas de 7/8 y las suaves de 8 "
                    "clasificadas como uniones de rectas ricas y conicas "
                    "diagonales."
                ),
                (
                    "H_AUTOMORFISMO_MODULI_29: sobre S29, V(a) tiene "
                    "estructura de incidencia estandar y Aut_{PGL(3,Q)}(V(a)) "
                    "= Td ~= S4 de orden 24; V(a) es proyectivamente "
                    "equivalente a V(b) sobre Q sii b=+-a, con V(a)=V(-a) y "
                    "V(a)!=V(1/a)."
                ),
                (
                    "H_SOMBRA_TIPOS_29: sobre S29, la reduccion modulo cada "
                    "primo de frontera separa la contribucion de o2 y o1 y "
                    "produce el mapa exacto de puntos imagen en P^2(F_ell) "
                    "dependiendo solo de ell=2 y paridad, o ell impar "
                    "dividiendo p, q, p-q o p+q."
                ),
            ],
            "lectura": (
                "La lectura amplia la configuracion de V(a) en tres frentes "
                "exactos: grado 2 (conicas y sus conicas especiales), "
                "grupo de simetria proyectiva finito Td y refinamiento "
                "orbitado de las sombras modulo primos de frontera. Las "
                "leyes se confirman o refutan exclusivamente sobre S29; no "
                "se afirma equivalencia con otras geometrias, no se "
                "extrapola a valores excepcionales pequenos y no se "
                "publica nada."
            ),
            "alcance_editorial": (
                "No se modifica NOTA_2ADICO.md, SHA256SUMS.txt, "
                "custodia-toolkit ni recibos antiguos; no se anaden "
                "probes/recibos al manifiesto; no se integra 2.10/2.11; "
                "no se publica Faro/Cuerpo; no se cierra Pestana 3."
            ),
        },
        "conclusiones": [
            (
                "S29: R=142, R^R=142, S=284, disjunta de 962 previos, "
                "S26 (256), S27 (276) y S28 (272); union previa 1766."
            ),
            "H_CONICAS_29: " + veredicto_conicas + ".",
            "H_AUTOMORFISMO_MODULI_29: " + veredicto_aut + ".",
            "H_SOMBRA_TIPOS_29: " + veredicto_sombra + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones29_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_CONICAS_29:", veredicto_conicas)
    print("H_AUTOMORFISMO_MODULI_29:", veredicto_aut)
    print("H_SOMBRA_TIPOS_29:", veredicto_sombra)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
