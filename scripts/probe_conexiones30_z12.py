#!/usr/bin/env python3
"""
probe_conexiones30_z12.py — trigesima ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones29_z12.py,
probe_conexiones28_z12.py, probe_conexiones27_z12.py,
probe_conexiones26_z12.py ni sus recibos. Solo escribe
resultados/probe_conexiones30_z12.json.

Motor: se importa probe_conexiones29_z12 (SHA-256 documentado y verificado
contra el valor congelado), que a su vez importa probe_conexiones28_z12,
probe_conexiones27_z12 y probe_conexiones26_z12 (SHA-256 tambien
verificados aqui) y este ultimo solo importa comun.py (SHA-256 verificado).
No se importan P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.

PRE-REGISTRO (fijado antes de medir S30; tambien en el JSON):

  [Motivacion y estatus]
  Probe 29 verifico, sobre S29, el histograma de las 2458 conicas
  determinadas por 5-subconjuntos de rango 5 de V(a) (clasificado solo por
  numero de puntos N y suavidad) y la estructura de V(a), sus automorfismos
  Td y las sombras por tipos. En exploracion posterior en solo lectura
  sobre S29 y valores genericos (181/1, 166/1, 167/3, 1/181, 177/2, 2/177,
  183/7, 7/183), nunca usada como confirmacion, se observaron
  regularidades nuevas: (i) el refinamiento de la composicion de C(a) por
  el numero de puntos de o2 que incide en cada conica; (ii) la accion de
  Td sobre C(a) se descompone en 125 orbitas de 22 tipos exactos, con
  estabilizadores distinguibles por su perfil de ciclos sobre o2; (iii)
  la incidencia exacta con subconjuntos de o2 y la combinatoria de los
  bloques suaves de N=6; (iv) la geometria de las tres conicas diagonales
  suaves de N=8 y de sus tangentes respecto de X=V(a).
  Ningunas mediciones de S29 ni de esos valores se presentan como
  confirmacion: la confirmacion se hace exclusivamente sobre la muestra
  fresca S30 que no se mide antes de fijar este pre-registro.

  [Muestra fresca S30]
    R = { p/q : 1 <= q <= 10, 188 <= |p| <= 198, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p,q) -> (q,p) si p>0 y -> (-q,-p) si p<0. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 130, |R^R| = 130, R interseccion R^R = vacio, |S| = 260;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 92, denominador_par = 92,
               ambos_impares = 76;
    signos: S+ = 130, S- = 130.
  Prediccion de frescura: S30 es disjunta de la cadena cerrada previa a
  P29 (962 puntos de P1..P23), de S26 (256), de S27 (276), de S28 (272)
  y de S29 (284); union previa = 1766 + 284 = 2050.

  [Definiciones proyectivas y de conicas]
  Para a=p/q en S30, V(a)=to4(z16_coords(p,q)) tiene 16 clases en P^3
  con cuarta coordenada 0; se identifica con X=V(a) de 16 puntos en P^2
  tomando en cada clase el representante entero primitivo (x,y,z)
  (gcd=1, primer componente no nulo positivo). Sean
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  Las seis rectas ricas son el conjunto fijo
    RICH = { x+y=0, x-y=0, x+z=0, x-z=0, y+z=0, y-z=0 }.
  El grupo Td es el grupo de 24 transformaciones proyectivas inducidas por
  las 24 matrices monomiales enteras que preservan el tetraedro
    T = {[1:1:1], [1:-1:-1], [-1:1:-1], [-1:-1:1]} = o2;
  Td actua fielmente sobre T y es isomorfo a S4.
  Para cada 5-subconjunto F de X (4368 en total), sea M_F la matriz 5x6 de
  evaluacion de los monomios (x^2, y^2, z^2, xy, xz, yz) en F. Si
  rango(M_F)=5, F determina una conica proyectiva unica; se excluyen los F
  de rango <5. Sea C(a) el conjunto de conicas distintas asi determinadas
  (coeficientes enteros primitivos, primer no nulo positivo, orden
  A x^2 + B y^2 + C z^2 + D xy + E xz + F yz = 0). Para c en C(a):
    N(c) = numero de puntos de X que inciden en c;
    c es suave si det [[2A,D,E],[D,2B,F],[E,F,2C]] != 0;
    O2(c) = conjunto de puntos de o2 que inciden en c, #o2(c)=|O2(c)|.
  Td actua sobre las conicas por sustitucion lineal: para g en Td, la
  conica g.c tiene como conjunto de ceros g(V(c)); en coeficientes se
  normaliza a vector primitivo con primer no nulo positivo.
  Para una conica c con estabilizador Stab(c) <= Td, se identifica Td con
  su accion fiel sobre los 4 puntos de o2 y se registra el perfil de
  ciclos de Stab(c):
    perfil = tupla ordenada de (tipo_de_ciclo, numero_de_elementos),
  donde tipo_de_ciclo es la tupla ordenada de longitudes de ciclo de la
  permutacion de 4 puntos de o2.
  Para un punto de o1, su "coordenada p" es el indice i en {0,1,2} de la
  coordenada cuyo valor absoluto decimal difiere de los otros dos (los
  otros dos son iguales); existe y es unica porque |p| != |q| en D.

  [H_COMPOSICION_CONICAS_30]
  Para todo a=p/q de S30:
    (C0) De los 4368 5-subconjuntos de X, exactamente 72 tienen rango 4
         (los formados por los 4 puntos de una recta rica y 1 punto fuera
         de ella), 4296 tienen rango 5 y ninguno rango <4; se tiene
         |C(a)| = 2458 conicas distintas.
    (C1) Histograma exacto por (N(c), suave, #o2(c)):
           (5, suave, 0):    384
           (5, suave, 1):   1332
           (5, suave, 2):    288
           (5, suave, 3):     48
           (6, degenerada, 2): 240
           (6, degenerada, 3):  48
           (6, suave, 0):      40
           (6, suave, 2):      60
           (7, degenerada, 3): 12
           (8, degenerada, 4):  3
           (8, suave, 0):       3
         y ninguna otra clase; total 2458.
  Criterio: H_COMPOSICION_CONICAS_30 es VERIFICADA solo si (C0)-(C1) se
  cumplen para todos los 260 puntos de S30 con 0 errores.

  [H_ORBITAS_TD_CONICAS_30]
  Para todo a=p/q de S30:
    (O0) Td preserva C(a) (las 24 imagenes de cada conica de C(a) estan en
         C(a)).
    (O1) C(a) se descompone en exactamente 125 orbitas bajo Td. Por cada
         punto, el numero de orbitas de cada tipo
           (tamano_orbita, N, suave, #o2, orden_estabilizador, perfil)
         es exactamente:
           tam 3, N 8, deg,  #o2 4, |Stab| 8, D8   : 1
           tam 3, N 8, suave,#o2 0, |Stab| 8, D8   : 1
           tam 4, N 6, suave,#o2 0, |Stab| 6, S3   : 1
           tam 6, N 6, suave,#o2 0, |Stab| 4, V4   : 2
           tam 6, N 6, suave,#o2 2, |Stab| 4, V4   : 2
           tam 12, N 5, suave,#o2 0, |Stab| 2, C2t: 8
           tam 12, N 5, suave,#o2 1, |Stab| 2, C2t: 7
           tam 12, N 5, suave,#o2 2, |Stab| 2, C2t: 4
           tam 12, N 5, suave,#o2 3, |Stab| 2, C2t: 2
           tam 12, N 6, deg,  #o2 2, |Stab| 2, C2t: 4
           tam 12, N 6, deg,  #o2 2, |Stab| 2, C2d: 2
           tam 12, N 6, suave,#o2 0, |Stab| 2, C2t: 1
           tam 12, N 6, suave,#o2 0, |Stab| 2, C2d: 1
           tam 12, N 6, suave,#o2 2, |Stab| 2, C2t: 1
           tam 12, N 6, suave,#o2 2, |Stab| 2, C2d: 3
           tam 12, N 7, deg,  #o2 3, |Stab| 2, C2t: 1
           tam 24, N 5, suave,#o2 0, |Stab| 1, T   : 12
           tam 24, N 5, suave,#o2 1, |Stab| 1, T   : 52
           tam 24, N 5, suave,#o2 2, |Stab| 1, T   : 10
           tam 24, N 5, suave,#o2 3, |Stab| 1, T   :  1
           tam 24, N 6, deg,  #o2 2, |Stab| 1, T   :  7
           tam 24, N 6, deg,  #o2 3, |Stab| 1, T   :  2
         donde los perfiles de ciclos sobre 4 puntos de o2 son:
           T   = ( (1,1,1,1):1 )
           C2t = ( (1,1,1,1):1, (1,1,2):1 )       (transposicion)
           C2d = ( (1,1,1,1):1, (2,2):1 )         (doble transposicion)
           V4  = ( (1,1,1,1):1, (1,1,2):2, (2,2):1 )
           S3  = ( (1,1,1,1):1, (1,1,2):3, (1,3):2 )
           D8  = ( (1,1,1,1):1, (1,1,2):2, (2,2):3, (4,):2 )
         y se cumple |Stab(c)| * tamano_orbita(c) = 24 en toda orbita.
  Criterio: H_ORBITAS_TD_CONICAS_30 es VERIFICADA solo si (O0)-(O1) se
  cumplen para todos los 260 puntos de S30 con 0 errores.

  [H_INCIDENCIA_O2_30]
  Para todo a=p/q de S30:
    (I0) La incidencia exacta con subconjuntos de o2 es la siguiente.
         Para cada (N, suavidad, r) con r=|O2(c)|, todas las C(4,r)
         elecciones de r puntos de o2 aparecen con el mismo numero de
         conicas por eleccion:
           (N, suave, r)    por cada subconjunto de o2 de tamano r
           (5, suave, 0)    384   (unico subconjunto vacio)
           (5, suave, 1)    333   (cada uno de los 4 puntos)
           (5, suave, 2)     48   (cada uno de los 6 pares)
           (5, suave, 3)     12   (cada una de las 4 ternas)
           (6, suave, 0)     40   (unico subconjunto vacio)
           (6, suave, 2)     10   (cada uno de los 6 pares)
           (6, deg,   2)     40   (cada uno de los 6 pares)
           (6, deg,   3)     12   (cada una de las 4 ternas)
           (7, deg,   3)      3   (cada una de las 4 ternas)
           (8, deg,   4)      3   (unico subconjunto de tamano 4)
           (8, suave, 0)      3   (unico subconjunto vacio)
         y no hay otras incidencias; el total es 2458. En particular las
         2052 conicas suaves de N=5 se reparten 384 + 4*333 + 6*48 +
         4*12 = 2052.
    (I1) Los bloques B(c)=V(c) de las 40 conicas suaves de N=6 con o2
         vacio son 40 subconjuntos de o1 de tamano 6; cada punto de o1
         incide en exactamente 20 de ellos; el histograma de tamanos de
         interseccion B_i interseccion B_j sobre los C(40,2)=780 pares
         no ordenados es exactamente {0:12, 2:276, 3:240, 4:252}; y
         exactamente 24 de los 40 bloques tienen su complementario en o1
         tambien en la familia (12 pares complementarios).
    (I2) Las 60 conicas suaves de N=6 con |O2(c)|=2 se distribuyen 10
         sobre cada uno de los 6 pares de o2; para cada par fijo de o2,
         los 10 subconjuntos de 4 puntos de o1 asociados son distintos.
  Criterio: H_INCIDENCIA_O2_30 es VERIFICADA solo si (I0)-(I2) se cumplen
  para todos los 260 puntos de S30 con 0 errores.

  [H_DIAGONALES_30]
  Para todo a=p/q de S30, se definen las tres conicas diagonales
    D_0 = (p^2+q^2)x^2 - q^2 y^2 - q^2 z^2,
    D_1 = (p^2+q^2)y^2 - q^2 x^2 - q^2 z^2,
    D_2 = (p^2+q^2)z^2 - q^2 x^2 - q^2 y^2,
  normalizadas a coeficientes enteros primitivos con primer no nulo
  positivo. Se cumple:
    (D0) Las 3 conicas suaves de N=8 de C(a) son exactamente D_0,D_1,D_2,
         como polinomios y como conjuntos de puntos de X.
    (D1) Para cada i en {0,1,2}, D_i contiene exactamente 8 puntos de X,
         todos de o1 y ninguno de o2; los 4 puntos de o1 ausentes son
         exactamente los de coordenada p igual a i (equivalentemente,
         D_i contiene los puntos de o1 con coordenada p distinta de i).
    (D2) Para cada par i<j, D_i interseccion D_j interseccion X tiene
         exactamente 4 puntos, todos de o1, y coincide con la clase de
         coordenada p igual al indice k restante. Cada punto de o1 yace
         en exactamente 2 de las 3 diagonales.
    (D3) Para cada una de las 3*8=24 incidencias (i,u) con u en
         D_i interseccion X, la recta tangente a D_i en u (evaluacion del
         gradiente de D_i en el representante primitivo u) no contiene
         ningun otro punto de X fuera de u.
  Criterio: H_DIAGONALES_30 es VERIFICADA solo si (D0)-(D3) se cumplen
  para todos los 260 puntos de S30 con 0 errores.

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_COMPOSICION_CONICAS_30_VERIFICADA / _REFUTADA
    H_ORBITAS_TD_CONICAS_30_VERIFICADA / _REFUTADA
    H_INCIDENCIA_O2_30_VERIFICADA / _REFUTADA
    H_DIAGONALES_30_VERIFICADA / _REFUTADA

Alcance editorial: no se modifica NOTA_2ADICO.md ni SHA256SUMS.txt ni
custodia-toolkit ni recibos antiguos; no se anaden probes/recibos al
manifiesto; no se integra 2.10/2.11; no se publica Faro/Cuerpo; no se
cierra Pestana 3.
"""

import hashlib
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones30_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones29_z12 as M

P29_SHA_ESPERADO = (
    "82e94067315590fee12fb7f7392552d716ed27d3a041d6fe4d91e59b7cbb5c88"
)
P29_RECIBO_SHA_ESPERADO = (
    "3a427beae9006ba8f1b077db079d802bc50ec9b8511c5bfc1e419b32001bab8f"
)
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

P = M.P
R = M.R
Q = M.Q

N_PUNTOS_ESPERADO = 260
R_ESPERADO = 130
R_RECIP_ESPERADO = 130
PARIDADES_ESPERADAS = {
    "numerador_par": 92,
    "denominador_par": 92,
    "ambos_impares": 76,
}
SIGNOS_ESPERADOS = {"+": 130, "-": 130}
PREVIA_1766_ESPERADA = 1766
PREVIA_2050_ESPERADA = 2050
S29_ESPERADO = 284

CONICAS_POR_PUNTO = 2458
RANK4_POR_PUNTO = 72
RANK5_POR_PUNTO = 4296
ORBITAS_POR_PUNTO = 125
TANGENTES_POR_PUNTO = 24

EXP_COMP_30 = {
    (5, True, 0): 384,
    (5, True, 1): 1332,
    (5, True, 2): 288,
    (5, True, 3): 48,
    (6, False, 2): 240,
    (6, False, 3): 48,
    (6, True, 0): 40,
    (6, True, 2): 60,
    (7, False, 3): 12,
    (8, False, 4): 3,
    (8, True, 0): 3,
}

# Perfiles de ciclos sobre los 4 puntos de o2.
TRIV = (((1, 1, 1, 1), 1),)
C2T = (((1, 1, 1, 1), 1), ((1, 1, 2), 1))
C2D = (((1, 1, 1, 1), 1), ((2, 2), 1))
V4 = (((1, 1, 1, 1), 1), ((1, 1, 2), 2), ((2, 2), 1))
S3 = (((1, 1, 1, 1), 1), ((1, 1, 2), 3), ((1, 3), 2))
D8 = (
    ((1, 1, 1, 1), 1),
    ((1, 1, 2), 2),
    ((2, 2), 3),
    ((4,), 2),
)

EXP_ORBITAS_30 = {
    (3, 8, False, 4, 8, D8): 1,
    (3, 8, True, 0, 8, D8): 1,
    (4, 6, True, 0, 6, S3): 1,
    (6, 6, True, 0, 4, V4): 2,
    (6, 6, True, 2, 4, V4): 2,
    (12, 5, True, 0, 2, C2T): 8,
    (12, 5, True, 1, 2, C2T): 7,
    (12, 5, True, 2, 2, C2T): 4,
    (12, 5, True, 3, 2, C2T): 2,
    (12, 6, False, 2, 2, C2T): 4,
    (12, 6, False, 2, 2, C2D): 2,
    (12, 6, True, 0, 2, C2T): 1,
    (12, 6, True, 0, 2, C2D): 1,
    (12, 6, True, 2, 2, C2T): 1,
    (12, 6, True, 2, 2, C2D): 3,
    (12, 7, False, 3, 2, C2T): 1,
    (24, 5, True, 0, 1, TRIV): 12,
    (24, 5, True, 1, 1, TRIV): 52,
    (24, 5, True, 2, 1, TRIV): 10,
    (24, 5, True, 3, 1, TRIV): 1,
    (24, 6, False, 2, 1, TRIV): 7,
    (24, 6, False, 3, 1, TRIV): 2,
}

# Numero por cada subconjunto concreto de o2 de tamano r (clave: N, suave, r).
EXP_INCIDENCIA_O2_30 = {
    (5, True, 0): 384,
    (5, True, 1): 333,
    (5, True, 2): 48,
    (5, True, 3): 12,
    (6, True, 0): 40,
    (6, True, 2): 10,
    (6, False, 2): 40,
    (6, False, 3): 12,
    (7, False, 3): 3,
    (8, False, 4): 3,
    (8, True, 0): 3,
}

EXP_INTER_S6_O2_0 = {0: 12, 2: 276, 3: 240, 4: 252}


# ---------------------------------------------------------------------------
# Utilidades de sellos y muestra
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


def _construir_muestra_30():
    R_set = set()
    for q in range(1, 11):
        for p in list(range(-198, -187)) + list(range(188, 199)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R30 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R30 y R30^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S30")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S30 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S30 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S30 fuera de D")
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


def _construir_previa_2050():
    previa_1766, previa_962, S26, S27, S28 = M._construir_previa_1766()
    if len(previa_1766) != PREVIA_1766_ESPERADA:
        raise AssertionError("previa 1766 inesperada")
    _m29, _R29, _R29r, S29 = M._construir_muestra_29()
    if len(S29) != S29_ESPERADO:
        raise AssertionError("S29 inesperado")
    if previa_1766 & S29:
        raise AssertionError("previa 1766 y S29 no disjuntas")
    union = previa_1766 | S29
    if len(union) != PREVIA_2050_ESPERADA:
        raise AssertionError("union previa 2050 inesperada")
    return union, previa_1766, previa_962, S26, S27, S28, S29


# ---------------------------------------------------------------------------
# Geometria por punto y conicas
# ---------------------------------------------------------------------------
def _datos_punto(p, q):
    V = Q._to4(Q._z16_coords(p, q))
    MV = Q._reps_por_clave(V)
    claves = sorted(MV)
    o1keys = set(Q._proj_qphi(x) for x in Q._to4(Q._orbita_td((p, q, q))))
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
        raise AssertionError("base V(a) inesperada para %s/%s" % (p, q))
    reps = []
    for k in claves:
        r = MV[k]
        if r[3] != (0, 0) or any(r[i][1] != 0 for i in range(4)):
            raise AssertionError("clase fuera de P^2")
        reps.append(P._primitivo3((r[0][0], r[1][0], r[2][0])))
    if len(set(reps)) != 16:
        raise AssertionError("representantes repetidos")
    orb2 = [k in o2keys for k in claves]
    rich_pts = [
        tuple(i for i, u in enumerate(reps) if P._dot(w, u) == 0)
        for w in P.RICH
    ]
    return reps, orb2, rich_pts


def _generar_conicas(reps, rich_pts):
    rich_sets = [set(x) for x in rich_pts]
    linemem = [[i in rich_sets[k] for i in range(16)] for k in range(6)]
    filas = [M._fila_conica(u) for u in reps]
    conics = {}
    rank4 = 0
    rank5 = 0
    rank_err = 0
    generic_fallidos = 0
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
                rk = M._rango_filas([filas[i] for i in inds])
                if rk != 4:
                    rank_err += 1
                else:
                    rank4 += 1
                continue
            if cnt != 3:
                raise AssertionError("conteo de recta rica inesperado")
            others = [i for i in inds if not linemem[k][i]]
            if len(others) != 2:
                raise AssertionError("otros puntos esperados 2")
            rk = M._rango_filas([filas[i] for i in inds])
            if rk != 5:
                rank_err += 1
                continue
            L = P.RICH[k]
            Mline = P._primitivo3(
                P._cruz(reps[others[0]], reps[others[1]])
            )
            c = M._producto_rectas(L, Mline)
            if c is None:
                raise AssertionError("producto de rectas nulo")
            rank5 += 1
        else:
            c = M._null_conica([filas[i] for i in inds])
            if c is None:
                generic_fallidos += 1
                continue
            rank5 += 1
        if c not in conics:
            pts = tuple(
                i for i, u in enumerate(reps) if M._eval_conica(c, u) == 0
            )
            conics[c] = pts
    stats = {
        "rank4": rank4,
        "rank5": rank5,
        "rank_err": rank_err,
        "generic_fallidos": generic_fallidos,
    }
    return conics, stats


# ---------------------------------------------------------------------------
# Transformacion de conicas por Td y estabilizadores
# ---------------------------------------------------------------------------
_EXPS_CONICA = (
    (2, 0, 0),
    (0, 2, 0),
    (0, 0, 2),
    (1, 1, 0),
    (1, 0, 1),
    (0, 1, 1),
)
_IDX_EXP = {e: i for i, e in enumerate(_EXPS_CONICA)}


def _transformar_conica(c, perm, signs):
    # v_i = signs[i] * u[perm[i]]  =>  u_j = signs[q[j]] * v_{q[j]},
    # donde q[perm[i]] = i.  Se sustituye en c(u) para obtener (g.c)(v).
    q = [0, 0, 0]
    for i in range(3):
        q[perm[i]] = i
    out = [0] * 6
    for coef, e in zip(c, _EXPS_CONICA):
        if coef == 0:
            continue
        ne = [0, 0, 0]
        sgn = 1
        for j in range(3):
            if e[j]:
                ne[q[j]] += e[j]
                if signs[q[j]] == -1 and (e[j] % 2) == 1:
                    sgn = -sgn
        out[_IDX_EXP[tuple(ne)]] += coef * sgn
    can = M._canon_coeff(out)
    if can is None:
        raise AssertionError("transformacion de conica nula")
    return can


def _ciclo_perm4(perm):
    seen = [False, False, False, False]
    partes = []
    for i in range(4):
        if not seen[i]:
            l = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                l += 1
            partes.append(l)
    return tuple(sorted(partes))


def _perfil_estab(stab_perms):
    cts = Counter(_ciclo_perm4(p) for p in stab_perms)
    return tuple(sorted(cts.items()))


def _orbitas_json(counter_tipos):
    rows = []
    for k, v in counter_tipos.items():
        sz, n, sm, no2, orden, perfil = k
        rows.append(
            [
                int(sz),
                int(n),
                bool(sm),
                int(no2),
                int(orden),
                [
                    [list(ctype), int(cnt)]
                    for ctype, cnt in perfil
                ],
                int(v),
            ]
        )
    rows.sort(key=lambda r: json.dumps(r, ensure_ascii=False))
    return rows


def _evaluar_orbitas(p, q, conics, orb2, td_accion, agg):
    conjunto = set(conics)
    unseen = set(conics)
    cnt = Counter()
    while unseen:
        c0 = min(unseen)
        imgs = {}
        for perm, signs, po in td_accion:
            c2 = _transformar_conica(c0, perm, signs)
            imgs[po] = c2
            if c2 not in conjunto:
                agg["errores_td_fuera"] += 1
                if len(agg["ejemplos_error"]) < 12:
                    agg["ejemplos_error"].append(
                        ["td_fuera", int(p), int(q)]
                    )
        orb = set(imgs.values()) & conjunto
        if not orb or not orb <= unseen:
            agg["errores_particion"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["particion", int(p), int(q), len(orb)]
                )
            break
        stab = [po for po, c2 in imgs.items() if c2 == c0]
        if len(stab) * len(orb) != 24:
            agg["errores_orb_estab"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["orb_estab", int(p), int(q), len(stab), len(orb)]
                )
        perfil = _perfil_estab(stab)
        pts = conics[c0]
        n = len(pts)
        sm = M._det_conica(c0) != 0
        no2 = sum(1 for i in pts if orb2[i])
        cnt[(len(orb), n, sm, no2, len(stab), perfil)] += 1
        unseen -= orb
    if cnt != EXP_ORBITAS_30:
        agg["errores_tipos"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [
                    "tipos",
                    int(p),
                    int(q),
                    sum(cnt.values()),
                    len(cnt),
                ]
            )
    for k, v in cnt.items():
        agg["global_tipos"][k] += int(v)
        agg["global_tam_orbita"][k[0]] += int(v)
    agg["orbitas_totales"] += sum(int(v) for v in cnt.values())
    agg["clases_cubiertas"] += sum(
        int(k[0]) * int(v) for k, v in cnt.items()
    )
    agg["puntos"] += 1


# ---------------------------------------------------------------------------
# Incidencia con o2 y bloques suaves de N=6
# ---------------------------------------------------------------------------
def _evaluar_incidencia(p, q, conics, orb2, agg):
    o2_list = [i for i, b in enumerate(orb2) if b]
    o1_list = [i for i, b in enumerate(orb2) if not b]
    if len(o2_list) != 4 or len(o1_list) != 12:
        agg["errores_base_inc"] += 1
        return
    o2set = set(o2_list)
    o1set = frozenset(o1_list)

    # (I0) incidencia exacta por subconjunto concreto de o2.
    obs = Counter()
    for c, pts in conics.items():
        n = len(pts)
        sm = M._det_conica(c) != 0
        sub = tuple(i for i in pts if i in o2set)
        obs[(n, sm, sub)] += 1
    exp = Counter()
    for (n, sm, r), val in EXP_INCIDENCIA_O2_30.items():
        for sub in combinations(o2_list, r):
            exp[(n, sm, tuple(sub))] = int(val)
    if obs != exp:
        agg["errores_subconjuntos"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["subconjuntos", int(p), int(q), len(obs), len(exp)]
            )
    agg["puntos_subconjuntos"] += 1

    # (I1) bloques suaves N=6 con o2 vacio.
    b0 = [
        frozenset(pts)
        for c, pts in conics.items()
        if len(pts) == 6
        and M._det_conica(c) != 0
        and all(not orb2[i] for i in pts)
    ]
    if len(b0) != 40 or len(set(b0)) != 40:
        agg["errores_b0"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["b0_total", int(p), int(q), len(b0), len(set(b0))]
            )
    inc = Counter(i for b in b0 for i in b)
    if len(inc) != 12 or any(inc[i] != 20 for i in o1_list):
        agg["errores_b0"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["b0_incidencia", int(p), int(q)]
            )
    inter_hist = Counter()
    for i in range(len(b0)):
        for j in range(i + 1, len(b0)):
            inter_hist[len(b0[i] & b0[j])] += 1
    if dict(inter_hist) != EXP_INTER_S6_O2_0:
        agg["errores_b0"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [
                    "b0_inter",
                    int(p),
                    int(q),
                    sorted(inter_hist.items()),
                ]
            )
    b0set = set(b0)
    comp_count = sum(1 for b in b0 if (o1set - b) in b0set)
    if comp_count != 24:
        agg["errores_b0"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["b0_complementos", int(p), int(q), comp_count]
            )
    agg["bloques_b0_totales"] += len(b0)
    for k, v in inter_hist.items():
        agg["inter_b0_global"][int(k)] += int(v)
    agg["puntos_b0"] += 1

    # (I2) bloques suaves N=6 con exactamente 2 puntos de o2.
    b2 = []
    for c, pts in conics.items():
        if len(pts) != 6 or M._det_conica(c) == 0:
            continue
        if sum(1 for i in pts if orb2[i]) != 2:
            continue
        o2sub = tuple(sorted(i for i in pts if orb2[i]))
        o1sub = frozenset(i for i in pts if not orb2[i])
        b2.append((o2sub, o1sub))
    if len(b2) != 60:
        agg["errores_b2"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["b2_total", int(p), int(q), len(b2)]
            )
    pair_counts = Counter(x[0] for x in b2)
    exp_pairs = set(combinations(o2_list, 2))
    if set(pair_counts) != exp_pairs or any(
        pair_counts[pr] != 10 for pr in exp_pairs
    ):
        agg["errores_b2"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["b2_pares", int(p), int(q), sorted(pair_counts.items())]
            )
    for pr in exp_pairs:
        o1parts = [x[1] for x in b2 if x[0] == pr]
        if len(o1parts) != 10 or len(set(o1parts)) != 10:
            agg["errores_b2"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["b2_unicidad", int(p), int(q), pr, len(o1parts)]
                )
    agg["bloques_b2_totales"] += len(b2)
    agg["puntos_b2"] += 1


# ---------------------------------------------------------------------------
# Conicas diagonales y tangentes
# ---------------------------------------------------------------------------
def _coordenada_p(u):
    vals = (abs(u[0]), abs(u[1]), abs(u[2]))
    for i in range(3):
        otros = [j for j in range(3) if j != i]
        if (
            vals[otros[0]] == vals[otros[1]]
            and vals[i] != vals[otros[0]]
        ):
            return i
    return None


def _conicas_diagonales(p, q):
    p2 = p * p
    q2 = q * q
    d = p2 + q2
    out = []
    for i in range(3):
        vec = [-q2, -q2, -q2, 0, 0, 0]
        vec[i] = d
        c = M._canon_coeff(vec)
        if c is None:
            raise AssertionError("diagonal nula")
        out.append(c)
    return out


def _evaluar_diagonales(p, q, reps, orb2, conics, agg):
    o1_list = [i for i, b in enumerate(orb2) if not b]
    o2_list = [i for i, b in enumerate(orb2) if b]
    if len(o1_list) != 12 or len(o2_list) != 4:
        agg["errores_set"] += 1
        return
    o1set = set(o1_list)
    o2set = set(o2_list)
    coord = {}
    for i in o1_list:
        ci = _coordenada_p(reps[i])
        if ci is None:
            agg["errores_coord"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["coord_p", int(p), int(q), i, reps[i]]
                )
            return
        coord[i] = ci
    if any(
        sum(1 for i in o1_list if coord[i] == j) != 4
        for j in range(3)
    ):
        agg["errores_coord"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["coord_clases", int(p), int(q)]
            )

    diag = _conicas_diagonales(p, q)
    if len(set(diag)) != 3:
        agg["errores_set"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["diag_no_distintas", int(p), int(q)]
            )
        return
    obs_sm8 = set(
        c
        for c, pts in conics.items()
        if len(pts) == 8 and M._det_conica(c) != 0
    )
    if obs_sm8 != set(diag) or any(
        M._det_conica(c) == 0 or len(conics.get(c, ())) != 8
        for c in diag
    ):
        agg["errores_set"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["diag_set", int(p), int(q), len(obs_sm8)]
            )
        return
    agg["puntos_set"] += 1

    ptssets = []
    for i, c in enumerate(diag):
        pts = set(conics[c])
        ptssets.append(pts)
        exp_pts = set(idx for idx in o1_list if coord[idx] != i)
        if (
            len(pts) != 8
            or (pts & o2set)
            or (pts & o1set) != exp_pts
            or len(exp_pts) != 8
        ):
            agg["errores_inc"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["diag_pts", int(p), int(q), i, len(pts)]
                )
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        inter = ptssets[i] & ptssets[j]
        exp_inter = set(idx for idx in o1_list if coord[idx] == k)
        if len(inter) != 4 or inter != exp_inter or (inter & o2set):
            agg["errores_inc"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["diag_par", int(p), int(q), i, j, len(inter)]
                )
    for idx in o1_list:
        c = sum(1 for i in range(3) if idx in ptssets[i])
        if c != 2:
            agg["errores_inc"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["diag_por_punto", int(p), int(q), idx, c]
                )
    agg["puntos_inc"] += 1

    # (D3) tangentes.
    for i, c in enumerate(diag):
        A, B, C, D, E, F = c
        for idx in sorted(ptssets[i]):
            x, y, z = reps[idx]
            gx = 2 * A * x + D * y + E * z
            gy = D * x + 2 * B * y + F * z
            gz = E * x + F * y + 2 * C * z
            if gx == 0 and gy == 0 and gz == 0:
                agg["errores_tan"] += 1
                if len(agg["ejemplos_error"]) < 12:
                    agg["ejemplos_error"].append(
                        ["tangente_nula", int(p), int(q), i, idx]
                    )
                continue
            on = [
                k
                for k, u in enumerate(reps)
                if gx * u[0] + gy * u[1] + gz * u[2] == 0
            ]
            if on != [idx]:
                agg["errores_tan"] += 1
                if len(agg["ejemplos_error"]) < 12:
                    agg["ejemplos_error"].append(
                        ["tangente_otros", int(p), int(q), i, idx, on]
                    )
            else:
                agg["tangentes_ok"] += 1
    agg["puntos_tan"] += 1


# ---------------------------------------------------------------------------
# Autotest
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_30()
    if (
        len(R_set) != R_ESPERADO
        or len(R_recip) != R_RECIP_ESPERADO
        or len(S_set) != N_PUNTOS_ESPERADO
        or len(muestra) != N_PUNTOS_ESPERADO
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 30")
    if Counter(Q._paridad(p, q) for p, q in S_set) != PARIDADES_ESPERADAS:
        raise AssertionError("autotest paridades 30")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != SIGNOS_ESPERADOS:
        raise AssertionError("autotest signos 30")
    prev2050, *_ = _construir_previa_2050()
    if len(prev2050) != PREVIA_2050_ESPERADA or (S_set & prev2050):
        raise AssertionError("autotest frescura 30")
    casos += 1

    if P._primitivo3((0, -2, 4)) != (0, 1, -2):
        raise AssertionError("autotest primitivo3")
    if P._cruz((1, 0, 0), (0, 1, 0)) != (0, 0, 1):
        raise AssertionError("autotest cruz")
    if M._canon_coeff([2, -4, 0, 0, 0, 0]) != (1, -2, 0, 0, 0, 0):
        raise AssertionError("autotest canon_coeff")
    casos += 1

    pts_conica = [
        (3, 4, 5),
        (3, -4, 5),
        (4, 3, 5),
        (4, -3, 5),
        (1, 0, 1),
    ]
    c = M._null_conica([M._fila_conica(u) for u in pts_conica])
    if c != (1, 1, -1, 0, 0, 0):
        raise AssertionError("autotest null_conica: %r" % (c,))
    if M._det_conica(c) == 0:
        raise AssertionError("autotest conica suave")
    if M._producto_rectas((1, 0, 0), (0, 1, 0)) != (0, 0, 0, 1, 0, 0):
        raise AssertionError("autotest producto_rectas")
    if M._det_conica((0, 0, 0, 1, 0, 0)) != 0:
        raise AssertionError("autotest conica degenerada")
    casos += 1

    # Transformacion de conicas por Td: intercambio x<->y.
    if _transformar_conica((1, 2, 3, 0, 0, 0), (1, 0, 2), (1, 1, 1)) != (
        2,
        1,
        3,
        0,
        0,
        0,
    ):
        raise AssertionError("autotest transformar_conica swap")
    if _transformar_conica((1, 2, 3, 0, 0, 0), (0, 1, 2), (1, 1, 1)) != (
        1,
        2,
        3,
        0,
        0,
        0,
    ):
        raise AssertionError("autotest transformar_conica identidad")
    casos += 1

    # Td sobre o2: 24 permutaciones fieles con tipos de ciclo de S4.
    td = M._permutacion_td_sobre_o2()
    if len(td) != 24 or len(set(x[2] for x in td)) != 24:
        raise AssertionError("autotest Td sobre o2")
    cts = Counter(_ciclo_perm4(x[2]) for x in td)
    if cts != Counter(
        {
            (1, 1, 1, 1): 1,
            (1, 1, 2): 6,
            (2, 2): 3,
            (1, 3): 8,
            (4,): 6,
        }
    ):
        raise AssertionError("autotest tipos de ciclo Td: %r" % (cts,))
    casos += 1

    # Coordenada p y diagonales en un caso sintetico.
    if _coordenada_p((3, 2, 2)) != 0 or _coordenada_p((2, 3, 2)) != 1:
        raise AssertionError("autotest coordenada_p")
    if _coordenada_p((2, 2, 3)) != 2 or _coordenada_p((1, 1, 1)) is not None:
        raise AssertionError("autotest coordenada_p borde")
    diag = _conicas_diagonales(3, 2)
    if diag != [
        (13, -4, -4, 0, 0, 0),
        (4, -13, 4, 0, 0, 0),
        (4, 4, -13, 0, 0, 0),
    ]:
        raise AssertionError("autotest diagonales: %r" % (diag,))
    casos += 1

    # Coherencia aritmetica de las tablas pre-registradas.
    if sum(EXP_COMP_30.values()) != CONICAS_POR_PUNTO:
        raise AssertionError("autotest suma composicion")
    if sum(EXP_ORBITAS_30.values()) != ORBITAS_POR_PUNTO:
        raise AssertionError("autotest suma orbitas")
    if sum(k[0] * v for k, v in EXP_ORBITAS_30.items()) != CONICAS_POR_PUNTO:
        raise AssertionError("autotest peso orbitas")
    if sum(
        len(list(combinations(range(4), r))) * val
        for (n, sm, r), val in EXP_INCIDENCIA_O2_30.items()
    ) != CONICAS_POR_PUNTO:
        raise AssertionError("autotest suma incidencia o2")
    if sum(EXP_INTER_S6_O2_0.values()) != 780:
        raise AssertionError("autotest suma intersecciones b0")
    if sum(k * v for k, v in EXP_INTER_S6_O2_0.items()) != 2280:
        raise AssertionError("autotest peso intersecciones b0")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def _clave_comp(k):
    n, sm, no2 = k
    return "%d_%s_o2_%d" % (n, "suave" if sm else "deg", no2)


def main():
    p29_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones29_z12.py")
    )
    if p29_sha != P29_SHA_ESPERADO:
        raise SystemExit("SHA de probe 29 inesperado: %s" % p29_sha)
    p29_rec_sha = _sha256_archivo(
        os.path.join(ROOT, "resultados", "probe_conexiones29_z12.json")
    )
    if p29_rec_sha != P29_RECIBO_SHA_ESPERADO:
        raise SystemExit("SHA de recibo 29 inesperado: %s" % p29_rec_sha)
    p28_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones28_z12.py")
    )
    if p28_sha != P28_SHA_ESPERADO:
        raise SystemExit("SHA de probe 28 inesperado: %s" % p28_sha)
    p27_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones27_z12.py")
    )
    if p27_sha != P27_SHA_ESPERADO:
        raise SystemExit("SHA de probe 27 inesperado: %s" % p27_sha)
    p26_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones26_z12.py")
    )
    if p26_sha != P26_SHA_ESPERADO:
        raise SystemExit("SHA de probe 26 inesperado: %s" % p26_sha)
    comun_sha = _sha256_archivo(os.path.join(ROOT, "comun.py"))
    if comun_sha != COMUN_SHA_ESPERADO:
        raise SystemExit("SHA de comun.py inesperado: %s" % comun_sha)

    sellos_antes = Q._verificar_sellos()
    auto = _autotest()

    muestra, R_set, R_recip, S_set = _construir_muestra_30()
    (
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
    ) = _construir_previa_2050()

    td_accion = M._permutacion_td_sobre_o2()
    if len(td_accion) != 24 or len(set(x[2] for x in td_accion)) != 24:
        raise AssertionError("Td no actua fielmente sobre o2")

    agg_comp = {
        "puntos": 0,
        "rank4": 0,
        "rank5": 0,
        "rank_err": 0,
        "generic_fallidos": 0,
        "global_comp": Counter(),
        "errores_comp": 0,
        "errores_total": 0,
        "ejemplos_error": [],
    }
    agg_orb = {
        "puntos": 0,
        "orbitas_totales": 0,
        "clases_cubiertas": 0,
        "global_tipos": Counter(),
        "global_tam_orbita": Counter(),
        "errores_td_fuera": 0,
        "errores_particion": 0,
        "errores_orb_estab": 0,
        "errores_tipos": 0,
        "ejemplos_error": [],
    }
    agg_inc = {
        "errores_base_inc": 0,
        "puntos_subconjuntos": 0,
        "errores_subconjuntos": 0,
        "bloques_b0_totales": 0,
        "puntos_b0": 0,
        "errores_b0": 0,
        "inter_b0_global": Counter(),
        "bloques_b2_totales": 0,
        "puntos_b2": 0,
        "errores_b2": 0,
        "ejemplos_error": [],
    }
    agg_diag = {
        "errores_coord": 0,
        "puntos_set": 0,
        "errores_set": 0,
        "puntos_inc": 0,
        "errores_inc": 0,
        "puntos_tan": 0,
        "tangentes_ok": 0,
        "errores_tan": 0,
        "ejemplos_error": [],
    }
    errores_base = 0

    for nm, p, q, origen, signo, paridad in muestra:
        try:
            reps, orb2, rich_pts = _datos_punto(p, q)
        except AssertionError:
            errores_base += 1
            continue
        conics, stats = _generar_conicas(reps, rich_pts)

        # H_COMPOSICION
        agg_comp["puntos"] += 1
        agg_comp["rank4"] += int(stats["rank4"])
        agg_comp["rank5"] += int(stats["rank5"])
        agg_comp["rank_err"] += int(stats["rank_err"])
        agg_comp["generic_fallidos"] += int(stats["generic_fallidos"])
        if stats["rank_err"] != 0:
            if len(agg_comp["ejemplos_error"]) < 12:
                agg_comp["ejemplos_error"].append(
                    ["rank", int(p), int(q), int(stats["rank_err"])]
                )
        if (
            stats["rank4"] != RANK4_POR_PUNTO
            or stats["rank5"] != RANK5_POR_PUNTO
            or stats["generic_fallidos"] != 0
        ):
            agg_comp["errores_comp"] += 1
            if len(agg_comp["ejemplos_error"]) < 12:
                agg_comp["ejemplos_error"].append(
                    [
                        "rank_totales",
                        int(p),
                        int(q),
                        int(stats["rank4"]),
                        int(stats["rank5"]),
                        int(stats["generic_fallidos"]),
                    ]
                )
        comp = Counter()
        for c, pts in conics.items():
            n = len(pts)
            sm = M._det_conica(c) != 0
            no2 = sum(1 for i in pts if orb2[i])
            comp[(n, sm, no2)] += 1
        if len(conics) != CONICAS_POR_PUNTO:
            agg_comp["errores_total"] += 1
            if len(agg_comp["ejemplos_error"]) < 12:
                agg_comp["ejemplos_error"].append(
                    ["total", int(p), int(q), len(conics)]
                )
        if comp != EXP_COMP_30:
            agg_comp["errores_comp"] += 1
            if len(agg_comp["ejemplos_error"]) < 12:
                agg_comp["ejemplos_error"].append(
                    [
                        "comp",
                        int(p),
                        int(q),
                        sorted(
                            (_clave_comp(k), int(v))
                            for k, v in comp.items()
                        ),
                    ]
                )
        for k, v in comp.items():
            agg_comp["global_comp"][k] += int(v)

        # H_ORBITAS
        _evaluar_orbitas(p, q, conics, orb2, td_accion, agg_orb)

        # H_INCIDENCIA
        _evaluar_incidencia(p, q, conics, orb2, agg_inc)

        # H_DIAGONALES
        _evaluar_diagonales(p, q, reps, orb2, conics, agg_diag)

    # Condiciones de muestra.
    cond_muestra = {
        "S30_260": bool(
            len(R_set) == R_ESPERADO
            and len(R_recip) == R_RECIP_ESPERADO
            and len(S_set) == N_PUNTOS_ESPERADO
            and len(muestra) == N_PUNTOS_ESPERADO
            and len(R_set & R_recip) == 0
            and Counter(Q._paridad(p, q) for p, q in S_set)
            == PARIDADES_ESPERADAS
            and Counter("+" if p > 0 else "-" for p, q in S_set)
            == SIGNOS_ESPERADOS
            and all(
                ("+" if p > 0 else "-") == s
                for _n, p, _q, _o, s, _pa in muestra
            )
        ),
        "S30_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S30_disjunta_previa_2050": bool(
            len(previa_2050) == PREVIA_2050_ESPERADA
            and len(previa_1766) == PREVIA_1766_ESPERADA
            and len(S29) == S29_ESPERADO
            and len(S_set & previa_2050) == 0
            and len(S_set & previa_1766) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
            and len(S_set & S28) == 0
            and len(S_set & S29) == 0
        ),
    }

    exp_comp_global = Counter(
        {k: int(v) * N_PUNTOS_ESPERADO for k, v in EXP_COMP_30.items()}
    )
    cond_comp = dict(cond_muestra)
    cond_comp.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "rank4_72_rank5_4296_por_punto": bool(
                agg_comp["rank_err"] == 0
                and agg_comp["generic_fallidos"] == 0
                and agg_comp["rank4"] == RANK4_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_comp["rank5"] == RANK5_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_comp["puntos"] == N_PUNTOS_ESPERADO
            ),
            "total_2458_por_punto": bool(
                agg_comp["errores_total"] == 0
                and agg_comp["puntos"] == N_PUNTOS_ESPERADO
            ),
            "composicion_exacta_11_clases": bool(
                agg_comp["errores_comp"] == 0
                and agg_comp["global_comp"] == exp_comp_global
            ),
        }
    )
    veredicto_comp = (
        "H_COMPOSICION_CONICAS_30_VERIFICADA"
        if all(cond_comp.values())
        else "H_COMPOSICION_CONICAS_30_REFUTADA"
    )

    exp_tipos_global = Counter(
        {k: int(v) * N_PUNTOS_ESPERADO for k, v in EXP_ORBITAS_30.items()}
    )
    exp_tam_global = Counter()
    for k, v in EXP_ORBITAS_30.items():
        exp_tam_global[k[0]] += int(v) * N_PUNTOS_ESPERADO
    cond_orb = dict(cond_muestra)
    cond_orb.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "td_preserva_conicas_y_particiona_125_orbitas": bool(
                agg_orb["errores_td_fuera"] == 0
                and agg_orb["errores_particion"] == 0
                and agg_orb["orbitas_totales"]
                == ORBITAS_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_orb["clases_cubiertas"]
                == CONICAS_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_orb["puntos"] == N_PUNTOS_ESPERADO
            ),
            "tipo_de_orbita_y_estabilizador_exactos_22_clases": bool(
                agg_orb["errores_tipos"] == 0
                and agg_orb["errores_orb_estab"] == 0
                and agg_orb["global_tipos"] == exp_tipos_global
                and agg_orb["global_tam_orbita"] == exp_tam_global
            ),
        }
    )
    veredicto_orb = (
        "H_ORBITAS_TD_CONICAS_30_VERIFICADA"
        if all(cond_orb.values())
        else "H_ORBITAS_TD_CONICAS_30_REFUTADA"
    )

    exp_inter_global = Counter(
        {k: int(v) * N_PUNTOS_ESPERADO for k, v in EXP_INTER_S6_O2_0.items()}
    )
    cond_inc = dict(cond_muestra)
    cond_inc.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "incidencia_o2_exacta_por_subconjunto": bool(
                agg_inc["errores_base_inc"] == 0
                and agg_inc["errores_subconjuntos"] == 0
                and agg_inc["puntos_subconjuntos"] == N_PUNTOS_ESPERADO
            ),
            "bloques_s6_o2_0_exactos": bool(
                agg_inc["errores_b0"] == 0
                and agg_inc["puntos_b0"] == N_PUNTOS_ESPERADO
                and agg_inc["bloques_b0_totales"] == 40 * N_PUNTOS_ESPERADO
                and agg_inc["inter_b0_global"] == exp_inter_global
            ),
            "bloques_s6_o2_2_exactos": bool(
                agg_inc["errores_b2"] == 0
                and agg_inc["puntos_b2"] == N_PUNTOS_ESPERADO
                and agg_inc["bloques_b2_totales"] == 60 * N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_inc = (
        "H_INCIDENCIA_O2_30_VERIFICADA"
        if all(cond_inc.values())
        else "H_INCIDENCIA_O2_30_REFUTADA"
    )

    cond_diag = dict(cond_muestra)
    cond_diag.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "tres_diagonales_exactas": bool(
                agg_diag["errores_coord"] == 0
                and agg_diag["errores_set"] == 0
                and agg_diag["puntos_set"] == N_PUNTOS_ESPERADO
            ),
            "incidencia_clases_p_y_pares": bool(
                agg_diag["errores_inc"] == 0
                and agg_diag["puntos_inc"] == N_PUNTOS_ESPERADO
            ),
            "tangentes_solo_en_su_punto": bool(
                agg_diag["errores_tan"] == 0
                and agg_diag["puntos_tan"] == N_PUNTOS_ESPERADO
                and agg_diag["tangentes_ok"]
                == TANGENTES_POR_PUNTO * N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_diag = (
        "H_DIAGONALES_30_VERIFICADA"
        if all(cond_diag.values())
        else "H_DIAGONALES_30_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    comp_global_json = {
        _clave_comp(k): int(v)
        for k, v in sorted(agg_comp["global_comp"].items())
    }
    comp_esperado_json = {
        _clave_comp(k): int(v)
        for k, v in sorted(EXP_COMP_30.items())
    }
    incidencia_esperada_json = {
        "%d_%s_r%d" % (n, "suave" if sm else "deg", r): int(v)
        for (n, sm, r), v in sorted(EXP_INCIDENCIA_O2_30.items())
    }
    orbitas_esperadas_json = _orbitas_json(EXP_ORBITAS_30)
    orbitas_obs_json = _orbitas_json(agg_orb["global_tipos"])

    salida = {
        "probe": "probe_conexiones30_z12",
        "motor": {
            "importado": "probe_conexiones29_z12.py",
            "sha256_p29": p29_sha,
            "sha256_p29_esperado": P29_SHA_ESPERADO,
            "sha256_recibo_p29": p29_rec_sha,
            "sha256_recibo_p29_esperado": P29_RECIBO_SHA_ESPERADO,
            "sha256_p28": p28_sha,
            "sha256_p28_esperado": P28_SHA_ESPERADO,
            "sha256_p27": p27_sha,
            "sha256_p27_esperado": P27_SHA_ESPERADO,
            "sha256_p26": p26_sha,
            "sha256_p26_esperado": P26_SHA_ESPERADO,
            "sha256_comun": comun_sha,
            "sha256_comun_esperado": COMUN_SHA_ESPERADO,
            "nota": (
                "P30 importa P29 (que importa P28, P27 y P26, y este solo "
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
            "S_interseccion_previa_2050": int(len(S_set & previa_2050)),
            "S_interseccion_previa_1766": int(len(S_set & previa_1766)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
            "S_interseccion_S27": int(len(S_set & S27)),
            "S_interseccion_S28": int(len(S_set & S28)),
            "S_interseccion_S29": int(len(S_set & S29)),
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
                "1<=q<=10, 188<=|p|<=198, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
        },
        "definiciones": {
            "H_COMPOSICION_CONICAS_30": (
                "Conicas determinadas por 5-subconjuntos de rango 5 de V(a): "
                "72 subconjuntos de rango 4 excluidos, 4296 de rango 5; "
                "2458 conicas distintas; histograma exacto por (N, suavidad, "
                "#o2) en 11 clases."
            ),
            "H_ORBITAS_TD_CONICAS_30": (
                "Accion de Td (24 elementos) sobre las 2458 conicas por "
                "sustitucion lineal; 125 orbitas por punto en 22 tipos "
                "(tamano_orbita, N, suavidad, #o2, orden_estabilizador, "
                "perfil de ciclos sobre los 4 puntos de o2), con "
                "|Stab|*tamano_orbita=24."
            ),
            "H_INCIDENCIA_O2_30": (
                "Incidencia exacta de las conicas con cada subconjunto de "
                "o2 (11 clases por N/suavidad/r, con conteos uniformes por "
                "subconjunto); bloques suaves N=6 con o2 vacio (40 bloques "
                "de 6 puntos de o1, incidencia 20, intersecciones "
                "{0:12,2:276,3:240,4:252}, 24 complementarios); bloques "
                "suaves N=6 con #o2=2 (10 por par de o2, 4-subconjuntos de "
                "o1 distintos)."
            ),
            "H_DIAGONALES_30": (
                "Las tres conicas suaves N=8 son las diagonales "
                "D_i=(p^2+q^2)x_i^2-q^2(sum de las otras dos)=0; cada una "
                "contiene 8 puntos de o1 (los de coordenada p distinta de "
                "i), omite 4; cada par se corta en los 4 puntos de o1 de "
                "la coordenada p restante; cada punto de o1 yace en 2 "
                "diagonales; las 24 tangentes en sus puntos de X no "
                "contienen otro punto de X."
            ),
        },
        "h_composicion_conicas_30": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_comp.items())
            },
            "veredicto": veredicto_comp,
            "agregado": {
                "puntos": int(agg_comp["puntos"]),
                "rank4_totales": int(agg_comp["rank4"]),
                "rank5_totales": int(agg_comp["rank5"]),
                "rank_errores": int(agg_comp["rank_err"]),
                "genericos_fallidos": int(agg_comp["generic_fallidos"]),
                "conicas_globales": int(
                    CONICAS_POR_PUNTO * N_PUNTOS_ESPERADO
                ),
                "composicion_global": comp_global_json,
                "composicion_esperada_por_punto": comp_esperado_json,
                "errores_composicion": int(agg_comp["errores_comp"]),
                "errores_total": int(agg_comp["errores_total"]),
                "ejemplos_error": agg_comp["ejemplos_error"],
            },
        },
        "h_orbitas_td_conicas_30": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_orb.items())
            },
            "veredicto": veredicto_orb,
            "agregado": {
                "puntos": int(agg_orb["puntos"]),
                "orbitas_totales": int(agg_orb["orbitas_totales"]),
                "clases_cubiertas": int(agg_orb["clases_cubiertas"]),
                "orbitas_por_punto": int(ORBITAS_POR_PUNTO),
                "tipos_esperados_por_punto": orbitas_esperadas_json,
                "tipos_observados_globales": orbitas_obs_json,
                "orbitas_globales_por_tamano": {
                    str(int(k)): int(v)
                    for k, v in sorted(
                        agg_orb["global_tam_orbita"].items()
                    )
                },
                "errores_td_fuera": int(agg_orb["errores_td_fuera"]),
                "errores_particion": int(agg_orb["errores_particion"]),
                "errores_orb_estab": int(agg_orb["errores_orb_estab"]),
                "errores_tipos": int(agg_orb["errores_tipos"]),
                "ejemplos_error": agg_orb["ejemplos_error"],
            },
        },
        "h_incidencia_o2_30": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_inc.items())
            },
            "veredicto": veredicto_inc,
            "agregado": {
                "incidencia_esperada_por_subconjunto": (
                    incidencia_esperada_json
                ),
                "puntos_subconjuntos": int(agg_inc["puntos_subconjuntos"]),
                "errores_subconjuntos": int(agg_inc["errores_subconjuntos"]),
                "bloques_b0_totales": int(agg_inc["bloques_b0_totales"]),
                "puntos_b0": int(agg_inc["puntos_b0"]),
                "errores_b0": int(agg_inc["errores_b0"]),
                "inter_b0_global": {
                    str(int(k)): int(v)
                    for k, v in sorted(agg_inc["inter_b0_global"].items())
                },
                "inter_b0_esperado_por_punto": {
                    str(int(k)): int(v)
                    for k, v in sorted(EXP_INTER_S6_O2_0.items())
                },
                "bloques_b2_totales": int(agg_inc["bloques_b2_totales"]),
                "puntos_b2": int(agg_inc["puntos_b2"]),
                "errores_b2": int(agg_inc["errores_b2"]),
                "errores_base_inc": int(agg_inc["errores_base_inc"]),
                "ejemplos_error": agg_inc["ejemplos_error"],
            },
        },
        "h_diagonales_30": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_diag.items())
            },
            "veredicto": veredicto_diag,
            "agregado": {
                "puntos_set": int(agg_diag["puntos_set"]),
                "puntos_inc": int(agg_diag["puntos_inc"]),
                "puntos_tan": int(agg_diag["puntos_tan"]),
                "tangentes_ok": int(agg_diag["tangentes_ok"]),
                "tangentes_esperadas": int(
                    TANGENTES_POR_PUNTO * N_PUNTOS_ESPERADO
                ),
                "errores_coord": int(agg_diag["errores_coord"]),
                "errores_set": int(agg_diag["errores_set"]),
                "errores_inc": int(agg_diag["errores_inc"]),
                "errores_tan": int(agg_diag["errores_tan"]),
                "ejemplos_error": agg_diag["ejemplos_error"],
            },
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_COMPOSICION_CONICAS_30: sobre S30, las 2458 conicas "
                    "de V(a) tienen composicion exacta por (N, suavidad, "
                    "#o2) en 11 clases."
                ),
                (
                    "H_ORBITAS_TD_CONICAS_30: sobre S30, Td preserva C(a) "
                    "y lo descompone en 125 orbitas de 22 tipos exactos "
                    "con estabilizadores clasificados por su perfil de "
                    "ciclos sobre o2."
                ),
                (
                    "H_INCIDENCIA_O2_30: sobre S30, la incidencia con "
                    "subconjuntos concretos de o2 es uniforme y exacta, y "
                    "los bloques suaves de N=6 con 0 y 2 puntos de o2 "
                    "tienen la combinatoria exacta pre-registrada."
                ),
                (
                    "H_DIAGONALES_30: sobre S30, las tres conicas suaves "
                    "N=8 son las diagonales D_i, con intersecciones por "
                    "clases de coordenada p y tangentes que solo tocan X "
                    "en su punto."
                ),
            ],
            "lectura": (
                "La lectura profundiza el nivel de grado 2 abierto por P29: "
                "refina la composicion de conicas por orbita o2, describe "
                "la accion completa de Td sobre el conjunto de conicas "
                "con sus estabilizadores, fija la incidencia combinatoria "
                "con o2 y la geometria de las diagonales. Las leyes se "
                "confirman o refutan exclusivamente sobre S30; no se "
                "afirma equivalencia con otras geometrias, no se extrapola "
                "a valores excepcionales pequenos y no se publica nada."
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
                "S30: R=130, R^R=130, S=260, disjunta de la cadena previa "
                "1766 y de S29 (284); union previa 2050."
            ),
            "H_COMPOSICION_CONICAS_30: " + veredicto_comp + ".",
            "H_ORBITAS_TD_CONICAS_30: " + veredicto_orb + ".",
            "H_INCIDENCIA_O2_30: " + veredicto_inc + ".",
            "H_DIAGONALES_30: " + veredicto_diag + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones30_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_COMPOSICION_CONICAS_30:", veredicto_comp)
    print("H_ORBITAS_TD_CONICAS_30:", veredicto_orb)
    print("H_INCIDENCIA_O2_30:", veredicto_inc)
    print("H_DIAGONALES_30:", veredicto_diag)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
