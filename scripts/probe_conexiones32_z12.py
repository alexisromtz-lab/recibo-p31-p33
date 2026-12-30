#!/usr/bin/env python3
"""
probe_conexiones32_z12.py — trigesima segunda ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones31_z12.py,
probe_conexiones30_z12.py, probe_conexiones29_z12.py,
probe_conexiones28_z12.py, probe_conexiones27_z12.py,
probe_conexiones26_z12.py ni sus recibos. Solo escribe
resultados/probe_conexiones32_z12.json.

Motor: se importa probe_conexiones31_z12 (SHA-256 documentado y verificado
contra el valor congelado), que importa probe_conexiones30_z12,
probe_conexiones29_z12, probe_conexiones28_z12, probe_conexiones27_z12 y
probe_conexiones26_z12 (SHA-256 tambien verificados aqui) y este ultimo solo
importa comun.py (SHA-256 verificado). No se importan
P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.

PRE-REGISTRO (fijado antes de medir S32; tambien en el JSON):

  [Motivacion y estatus]
  Probe 31 verifico, sobre S31, la funcion de Hilbert de X=V(a) en P^2 en
  grados 0..8 (rangos de evaluacion 1,3,6,10,13,15,16,16,16), las cuartas
  Q_x,Q_y,Q_z, la generacion de I_d por Q_x,Q_y en grados 4..8, la unica
  relacion de grado 5 con pesos explicitos y la representacion de Td sobre
  I_4. En exploracion posterior en solo lectura, sobre puntos ya medidos de
  la cadena previa y de S31 (nunca sobre S32 y nunca usada como
  confirmacion), se observaron regularidades nuevas:
    (i) los rangos de evaluacion parecen permanecer en 16 para todo
        d >= 6, de modo que dim I_d = binom(d+2,2) - 16;
    (ii) el nucleo de la aplicacion (A,B) -> A Q_x + B Q_y en grados
         d = 8..11 parecia tener dimension dim S_{d-8}, generado por la
         relacion de Koszul (Q_y,-Q_x), sugiriendo la resolucion libre
         minima 0 -> S(-8) -> S(-4)^2 -> S -> R -> 0 de una interseccion
         completa de dos cuartas y la serie de Hilbert
         (1+2t+3t^2+4t^3+3t^4+2t^5+t^6)/(1-t);
    (iii) para d >= 6, R_d = S_d/I_d tiene dimension 16 y coincide con
          todo el espacio de funciones en X; la accion de Td sobre R_d
          seria entonces la permutacion con signos inducida en los 16
          puntos, con trazas constantes por perfil de ciclo en o2, y las
          trazas de I_d coincidirian con las de U tensor S_{d-4} menos las
          de det(U) tensor S_{d-8} (d >= 8), donde U es la representacion
          bidimensional irreducible de P31;
    (iv) el vector de pesos w de grado 5 de P31 parece equivariante bajo
         Td con el signo de proporcionalidad de los representantes.
  Ninguna medicion de S31 ni de los puntos explorados se presenta como
  confirmacion: la confirmacion se hace exclusivamente sobre la muestra
  fresca S32 que no se mide antes de fijar este pre-registro.

  [Muestra fresca S32]
    R = { p/q : 1 <= q <= 10, 216 <= |p| <= 226, gcd(|p|,q)=1,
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
  Prediccion de frescura: S32 es disjunta de la cadena cerrada previa a
  P31 (previa_2310 = 962 de P1..P23 + 256 de S26 + 276 de S27 + 272 de
  S28 + 284 de S29 + 260 de S30 = 2310 puntos), de S31 (284 puntos), de
  la union previa 2310 + 284 = 2594, y de los puntos consultados en la
  exploracion (EXPLORADOS_31 documentado en P31; los puntos adicionales
  consultados despues de P31 pertenecen ya a S31, en particular 205/1, y
  no se usaron otros puntos de S32).

  [Definiciones proyectivas y de formas]
  Para a=p/q en S32, se toman los mismos 16 representantes enteros
  primitivos de X=V(a) en P^2 que en P31 (gcd=1, primer componente no
  nulo positivo), con
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  Td es el grupo de 24 transformaciones proyectivas inducidas por las 24
  matrices monomiales enteras que preservan el tetraedro T=o2; actua
  fielmente sobre T y es isomorfo a S4. Para g=(perm,signs) en Td, la
  accion sobre puntos es (g.u)_i = signs[i] * u_{perm[i]}, y la accion
  sobre formas homogeneas de grado d es (g.f)(u)=f(g^{-1}u).
  Para cada g en Td y cada representante canonico u_i, se escribe
    g.u_i = lambda_i u_j,  lambda_i en {+1,-1}, j = pidx_g(i) en {0..15},
  y pi_g es la permutacion inducida por g sobre los 4 puntos de o2, con
  perfil de ciclo prof(g) tupla ordenada de longitudes de ciclo.

  Para cada grado d >= 0 sea S_d el espacio de formas homogeneas de grado d
  en x,y,z, con base los monomios (x^a y^b z^c), a+b+c=d. Sea E_d la
  matriz de evaluacion 16 x dim(S_d) de los 16 puntos de X; sea r_d su
  rango sobre Q e I_d el subespacio de formas de grado d que se anulan en
  X. Entonces dim(I_d)=dim(S_d)-r_d y R_d=S_d/I_d tiene dimension r_d.
  Sean A=p^2+q^2, B=q^2 y
    D_x = A x^2 - B(y^2 + z^2),
    D_y = A y^2 - B(x^2 + z^2),
    D_z = A z^2 - B(x^2 + y^2),
    Q_x = (y^2 - z^2) D_x,
    Q_y = (x^2 - z^2) D_y,
    Q_z = (x^2 - y^2) D_z.
  Para cada punto de X y su representante canonico u=(x,y,z), sea
  sigma(u)=+1 si x*y*z>0 y sigma(u)=-1 si x*y*z<0, y sea
  M(a)=|p| q^2 (p^2+2q^2). El vector entero w en Q^16 es
    w_u = sigma(u)            si u en o1,
    w_u = -M(a) sigma(u)      si u en o2.

  [H_HILBERT_ESTABILIZACION_32]
  Para todo a=p/q de S32:
    (H0) Para d=0..11 el rango de evaluacion r_d de los 16 puntos de X es
         exactamente
           r_d = 1,3,6,10,13,15,16,16,16,16,16,16
         y por tanto dim(I_d)=dim(S_d)-r_d es
           0,0,0,0,2,6,12,20,29,39,50,62
         para d=0..11. En particular r_d=16 y
         dim(I_d)=binom(d+2,2)-16 para d=6..11.
  Criterio: H_HILBERT_ESTABILIZACION_32 es VERIFICADA solo si (H0) se
  cumple para todos los 260 puntos de S32 con 0 errores.

  [H_RESOLUCION_KOSZUL_32]
  Para todo a=p/q de S32, para d=8,9,10,11, sea
    Phi_d : S_{d-4} + S_{d-4} -> S_d,  (A,B) -> A Q_x + B Q_y.
    (K0) Para todo monomio C de grado d-8 se cumple identicamente
           Phi_d(C Q_y, -C Q_x) = 0
         como polinomio en Z[x,y,z]. El subespacio de Koszul
           K_d = { (C Q_y, -C Q_x) : C en S_{d-8} }
         tiene dimension dim(S_{d-8}) (la multiplicacion por Q_y no nula
         es inyectiva en el dominio Z[x,y,z]).
    (K1) El rango de Phi_d es exactamente
           rk(Phi_d) = 2 dim(S_{d-4}) - dim(S_{d-8})
                     = dim(S_d) - 16
         con valores 29,39,50,62 en d=8,9,10,11.
    (K2) r_d=16 para d=8..11 (de H_HILBERT_ESTABILIZACION) y por tanto
         im(Phi_d)=I_d y ker(Phi_d)=K_d en esos cuatro grados.
         Esto verifica la exactitud del complejo de Koszul
           0 -> S_{d-8} -> S_{d-4} + S_{d-4} -> S_d
         y la resolucion libre minima 0 -> S(-8) -> S(-4)^2 -> S -> R -> 0
         hasta grado 11 inclusive. No se afirma nada sobre grados >11 ni
         se invoca Bezout como prueba.
  Criterio: H_RESOLUCION_KOSZUL_32 es VERIFICADA solo si (K0)-(K2) se
  cumplen para todos los 260 puntos de S32 con 0 errores.

  [H_REPRESENTACION_GRADOS_ALTOS_32]
  Para todo a=p/q de S32:
    (E0) Para d=6..10 se cumple r_d=16, de modo que R_d=S_d/I_d es
         todo el espacio Q^16 de funciones en X. La accion de Td sobre
         R_d es la permutacion con signos
           (g.v)_i = (lambda_i)^d v_{pidx_g(i)}.
    (E1) Para todo d=6..10 y todo g en Td, la traza y el determinante de
         g sobre R_d dependen solo del perfil de ciclo de g en o2, con la
         tabla exacta
           perfil        nº elementos   traza(R_d)   det(R_d)
           (1,1,1,1)          1             16           1
           (2,2)              3              0           1
           (1,1,2)            6              4           1
           (4,)               6              0           1
           (1,3)              8              1           1
         constante en d=6..10. La distribucion global de trazas de R_d
         sobre los 24 elementos de Td es {16:1, 4:6, 1:8, 0:9}.
    (E2) Para todo d=6..10 y todo g en Td, la traza de g sobre I_d,
         calculada exactamente como tr(S_d) - tr(R_d) a partir de la accion
         monomial sobre formas y de la accion (E0), depende solo de prof(g)
         y coincide con la tabla derivada de
           I_d ~ U tensor S_{d-4} - det(U) tensor S_{d-8}   (d>=8),
           I_d ~ U tensor S_{d-4}                          (d=6,7),
         donde U es la representacion bidimensional irreducible de S4 de
         P31 (traza de U: perfil (1,1,1,1):2, (2,2):2, (1,1,2):0, (4,):0,
         (1,3):-1; det(U): perfil (1,1,1,1):1, (2,2):1, (1,1,2):-1,
         (4,):-1, (1,3):1). La tabla exacta pre-registrada es
           perfil        d=6  d=7  d=8  d=9  d=10
           (1,1,1,1)      12   20   29   39    50
           (2,2)           4   -4    5   -5     6
           (1,1,2)         0    0    1    1     2
           (4,)            0    0    1   -1     0
           (1,3)           0   -1   -1    0    -1
         (las trazas de la identidad coinciden con dim(I_d) de (H0)).
  Criterio: H_REPRESENTACION_GRADOS_ALTOS_32 es VERIFICADA solo si
  (E0)-(E2) se cumplen para todos los 260 puntos de S32 con 0 errores.

  [H_EQUIVARIANZA_PESOS_32]
  Para todo a=p/q de S32, con w el vector entero de grado 5 definido
  arriba:
    (W0) w_u != 0 para los 16 puntos u de X.
    (W1) Para todo g en Td y todo punto u_i con
           g.u_i = lambda_i u_j  (lambda_i en {+1,-1}),
         se cumple w_{u_j} = lambda_i * w_{u_i}.
         En particular w define una seccion equivariante bajo Td del
         fibrado de signos de la recta proyectiva sobre X.
  Criterio: H_EQUIVARIANZA_PESOS_32 es VERIFICADA solo si (W0)-(W1) se
  cumplen para todos los 260 puntos de S32 con 0 errores.

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_HILBERT_ESTABILIZACION_32_VERIFICADA / _REFUTADA
    H_RESOLUCION_KOSZUL_32_VERIFICADA / _REFUTADA
    H_REPRESENTACION_GRADOS_ALTOS_32_VERIFICADA / _REFUTADA
    H_EQUIVARIANZA_PESOS_32_VERIFICADA / _REFUTADA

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
from math import gcd

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones32_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones31_z12 as P31

P31_SHA_ESPERADO = (
    "db680d6e56c5af21c155284162d15d676b9c2f6244797f367108f57e65d4f1ed"
)
P31_RECIBO_SHA_ESPERADO = (
    "ebebbe83fef71d196af758f18d3052669193448e1d79eb2b64c637bc535aba35"
)
P30_SHA_ESPERADO = (
    "39ef36a345962a5cbfe103851d5506a88b33af76df911d05ae9bed3e4d3c0525"
)
P30_RECIBO_SHA_ESPERADO = (
    "24c0926ead9d9e194eaa8cd04504c2e22b97d47a21aca66f056815a9cd6ae771"
)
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

M = P31.M
P = P31.P
Q = P31.Q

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
S30_ESPERADO = 260
PREVIA_2310_ESPERADA = 2310
S31_ESPERADO = 284
PREVIA_2594_ESPERADA = 2594

EXPLORADOS_POST_31 = frozenset({(205, 1)})

MAX_GRADO = 11


def _monomios(d):
    return [
        (a, b, d - a - b)
        for a in range(d + 1)
        for b in range(d + 1 - a)
    ]


MONS = {d: _monomios(d) for d in range(MAX_GRADO + 1)}
IDX = {
    d: {e: i for i, e in enumerate(MONS[d])}
    for d in range(MAX_GRADO + 1)
}

RANGOS_ESPERADOS = {
    0: 1,
    1: 3,
    2: 6,
    3: 10,
    4: 13,
    5: 15,
    6: 16,
    7: 16,
    8: 16,
    9: 16,
    10: 16,
    11: 16,
}
DIMS_I_ESPERADAS = {
    d: len(MONS[d]) - RANGOS_ESPERADOS[d]
    for d in range(MAX_GRADO + 1)
}
DIMS_I_ESPERADAS_ESPERADAS = {
    0: 0,
    1: 0,
    2: 0,
    3: 0,
    4: 2,
    5: 6,
    6: 12,
    7: 20,
    8: 29,
    9: 39,
    10: 50,
    11: 62,
}
if DIMS_I_ESPERADAS != DIMS_I_ESPERADAS_ESPERADAS:
    raise AssertionError("tabla de dimensiones I_d inconsistente")

RANKS_MAPA_ESPERADOS = {8: 29, 9: 39, 10: 50, 11: 62}
GRADOS_KOSZUL = (8, 9, 10, 11)
KOSZUL_CHECKS_POR_PUNTO = sum(len(MONS[d - 8]) for d in GRADOS_KOSZUL)

# Tabla pre-registrada de la representacion de Td sobre R_d e I_d.
REP_R_TABLA = {
    (1, 1, 1, 1): {
        "count": 1,
        "traza_R": 16,
        "det_R": 1,
        "traza_I": {6: 12, 7: 20, 8: 29, 9: 39, 10: 50},
    },
    (2, 2): {
        "count": 3,
        "traza_R": 0,
        "det_R": 1,
        "traza_I": {6: 4, 7: -4, 8: 5, 9: -5, 10: 6},
    },
    (1, 1, 2): {
        "count": 6,
        "traza_R": 4,
        "det_R": 1,
        "traza_I": {6: 0, 7: 0, 8: 1, 9: 1, 10: 2},
    },
    (4,): {
        "count": 6,
        "traza_R": 0,
        "det_R": 1,
        "traza_I": {6: 0, 7: 0, 8: 1, 9: -1, 10: 0},
    },
    (1, 3): {
        "count": 8,
        "traza_R": 1,
        "det_R": 1,
        "traza_I": {6: 0, 7: -1, 8: -1, 9: 0, 10: -1},
    },
}
GRADOS_REP = (6, 7, 8, 9, 10)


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


def _construir_muestra_32():
    R_set = set()
    for q in range(1, 11):
        for p in list(range(-226, -215)) + list(range(216, 227)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R32 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R32 y R32^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S32")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S32 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S32 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S32 fuera de D")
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


def _construir_previa_2594():
    (
        previa_2310,
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
        S30,
    ) = P31._construir_previa_2310()
    if len(previa_2310) != PREVIA_2310_ESPERADA:
        raise AssertionError("previa 2310 inesperada")
    _m31, _R31, _R31r, S31 = P31._construir_muestra_31()
    if len(S31) != S31_ESPERADO:
        raise AssertionError("S31 inesperado")
    if previa_2310 & S31:
        raise AssertionError("previa 2310 y S31 no disjuntas")
    union = previa_2310 | S31
    if len(union) != PREVIA_2594_ESPERADA:
        raise AssertionError("union previa 2594 inesperada")
    return (
        union,
        previa_2310,
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
        S30,
        S31,
    )


# ---------------------------------------------------------------------------
# Algebra lineal exacta y polinomios
# ---------------------------------------------------------------------------
def _rangos_evaluacion(reps, maxd=MAX_GRADO):
    ranks = []
    for d in range(maxd + 1):
        ms = MONS[d]
        rows = []
        for u in reps:
            x, y, z = u
            rows.append(
                [
                    (x ** a) * (y ** b) * (z ** c)
                    for a, b, c in ms
                ]
            )
        ranks.append(M._rango_filas(rows))
    return ranks


def _matriz_mapa(qx, qy, d):
    ms = MONS[d]
    idx = IDX[d]
    m4 = MONS[d - 4]
    cols = 2 * len(m4)
    rows = [[0] * cols for _ in ms]
    for j, m in enumerate(m4):
        for poly, off in ((qx, 0), (qy, len(m4))):
            for e, coef in poly.items():
                ee = (e[0] + m[0], e[1] + m[1], e[2] + m[2])
                rows[idx[ee]][off + j] += coef
    return rows


def _rango_mapa(qx, qy, d):
    return M._rango_filas(_matriz_mapa(qx, qy, d))


def _koszul_en_kernel(qx, qy, d):
    # Comprueba Phi_d(C*Q_y, -C*Q_x)=0 para todo monomio C de grado d-8.
    ok = True
    n = 0
    for C in MONS[d - 8]:
        n += 1
        p1 = P31._mul_poly({C: 1}, qy)
        p2 = P31._mul_poly({C: 1}, qx)
        if P31._mul_poly(p1, qx) != P31._mul_poly(p2, qy):
            ok = False
    return ok, n


def _canon_eps(v):
    x, y, z = v
    g = gcd(gcd(abs(x), abs(y)), abs(z))
    if g == 0:
        raise AssertionError("vector nulo en canon_eps")
    x //= g
    y //= g
    z //= g
    eps = 1
    for c in (x, y, z):
        if c != 0:
            if c < 0:
                x, y, z = -x, -y, -z
                eps = -eps
            break
    return (x, y, z), eps


def _traza_s_d(d, inv, signs):
    # Traza de g sobre S_d como suma de coeficientes diagonales de la accion
    # monomial (g.f)(u)=f(g^{-1}u) en la base de monomios.
    tr = 0
    for e in MONS[d]:
        ne = [0, 0, 0]
        sgn = 1
        for k, ee in enumerate(e):
            if ee:
                target = inv[k]
                ne[target] += ee
                if signs[inv[k]] == -1 and (ee % 2) == 1:
                    sgn = -sgn
        if ne[0] == e[0] and ne[1] == e[1] and ne[2] == e[2]:
            tr += sgn
    return tr


def _signo_permutacion(perm):
    seen = [False] * len(perm)
    sgn = 1
    for i in range(len(perm)):
        if not seen[i]:
            j = i
            l = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                l += 1
            if l % 2 == 0:
                sgn = -sgn
    return sgn


def _preparar_accion_td(reps, td_accion):
    idx = {u: i for i, u in enumerate(reps)}
    info = []
    invs = []
    for perm, signs, pi in td_accion:
        prof = P31.P30._ciclo_perm4(pi)
        inv = [0, 0, 0]
        for i in range(3):
            inv[perm[i]] = i
        pidx = []
        lams = []
        for u in reps:
            v = [signs[k] * u[perm[k]] for k in range(3)]
            wc, lam = _canon_eps(v)
            if wc not in idx:
                return None
            pidx.append(idx[wc])
            lams.append(lam)
        if sorted(pidx) != list(range(len(reps))):
            return None
        info.append((prof, pidx, lams))
        invs.append(inv)
    return info, invs


def _perfil_str(prof):
    return "(" + ",".join(str(int(x)) for x in prof) + ")"


# ---------------------------------------------------------------------------
# Autotest
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_32()
    if (
        len(R_set) != R_ESPERADO
        or len(R_recip) != R_RECIP_ESPERADO
        or len(S_set) != N_PUNTOS_ESPERADO
        or len(muestra) != N_PUNTOS_ESPERADO
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 32")
    if Counter(Q._paridad(p, q) for p, q in S_set) != PARIDADES_ESPERADAS:
        raise AssertionError("autotest paridades 32")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != SIGNOS_ESPERADOS:
        raise AssertionError("autotest signos 32")
    prev2594, *resto = _construir_previa_2594()
    if len(prev2594) != PREVIA_2594_ESPERADA:
        raise AssertionError("autotest previa 2594")
    if S_set & prev2594:
        raise AssertionError("autotest frescura previa 2594")
    if S_set & P31.EXPLORADOS_31:
        raise AssertionError("autotest S32 toca explorados 31")
    if S_set & EXPLORADOS_POST_31:
        raise AssertionError("autotest S32 toca explorados post 31")
    if not all((-p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre signo 32")
    if not all(Q._reciproco(p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre reciproco 32")
    casos += 1

    for d in range(MAX_GRADO + 1):
        if len(MONS[d]) != (d + 1) * (d + 2) // 2:
            raise AssertionError("autotest numero de monomios")
        if DIMS_I_ESPERADAS[d] != len(MONS[d]) - RANGOS_ESPERADOS[d]:
            raise AssertionError("autotest dimensiones I_d")
    for d, r in RANKS_MAPA_ESPERADOS.items():
        if r != DIMS_I_ESPERADAS[d]:
            raise AssertionError("autotest ranks mapa")
        if r != 2 * len(MONS[d - 4]) - len(MONS[d - 8]):
            raise AssertionError("autotest formula Koszul")
    if KOSZUL_CHECKS_POR_PUNTO != 20:
        raise AssertionError("autotest checks Koszul")
    casos += 1

    if len(REP_R_TABLA) != 5 or sum(
        e["count"] for e in REP_R_TABLA.values()
    ) != 24:
        raise AssertionError("autotest tabla REP R")
    for prof, e in REP_R_TABLA.items():
        if e["count"] <= 0 or e["det_R"] != 1:
            raise AssertionError("autotest entrada tabla REP R")
        for d in GRADOS_REP:
            if d not in e["traza_I"]:
                raise AssertionError("autotest grados traza I")
        if any(d not in GRADOS_REP for d in e["traza_I"]):
            raise AssertionError("autotest grados inesperados en traza_I")
    id_entry = REP_R_TABLA[(1, 1, 1, 1)]
    for d in GRADOS_REP:
        if id_entry["traza_I"][d] != DIMS_I_ESPERADAS[d]:
            raise AssertionError("autotest traza identidad I")
    casos += 1

    # Chequeo simbolico de la relacion de Koszul con p=3,q=2.
    p, q = 3, 2
    qx, qy, _qz = P31._cuarticas(p, q)
    ok, n = _koszul_en_kernel(qx, qy, 8)
    if not ok or n != 1:
        raise AssertionError("autotest Koszul d=8")
    ok, n = _koszul_en_kernel(qx, qy, 9)
    if not ok or n != 3:
        raise AssertionError("autotest Koszul d=9")
    if _rango_mapa(qx, qy, 8) != 29:
        raise AssertionError("autotest rango mapa d=8")
    casos += 1

    # Chequeo de la accion de Td y de la traza S_d sobre un punto ya medido.
    reps, orb2, _rich = P31.P30._datos_punto(205, 1)
    td_accion = M._permutacion_td_sobre_o2()
    prep = _preparar_accion_td(reps, td_accion)
    if prep is None:
        raise AssertionError("autotest accion Td")
    info, invs = prep
    prof_counts = Counter(
        P31.P30._ciclo_perm4(pi) for _p, _s, pi in td_accion
    )
    if prof_counts != Counter(
        {prof: e["count"] for prof, e in REP_R_TABLA.items()}
    ):
        raise AssertionError("autotest perfiles Td")
    d_prueba = 7
    for (prof, pidx, lams), inv, (perm, signs, pi) in zip(
        info, invs, td_accion
    ):
        trR = sum(
            (lams[i] if d_prueba % 2 else 1)
            for i in range(16)
            if pidx[i] == i
        )
        trS = _traza_s_d(d_prueba, inv, signs)
        if trS - trR != REP_R_TABLA[prof]["traza_I"][d_prueba]:
            raise AssertionError("autotest traza I d=7")
        if trR != REP_R_TABLA[prof]["traza_R"]:
            raise AssertionError("autotest traza R d=7")
    w = P31._pesos_cb(reps, orb2, 205, 1)
    for _prof, pidx, lams in info:
        for i in range(16):
            if w[pidx[i]] != lams[i] * w[i]:
                raise AssertionError("autotest pesos equivariantes")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    p31_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones31_z12.py")
    )
    if p31_sha != P31_SHA_ESPERADO:
        raise SystemExit("SHA de probe 31 inesperado: %s" % p31_sha)
    p31_rec_sha = _sha256_archivo(
        os.path.join(ROOT, "resultados", "probe_conexiones31_z12.json")
    )
    if p31_rec_sha != P31_RECIBO_SHA_ESPERADO:
        raise SystemExit("SHA de recibo 31 inesperado: %s" % p31_rec_sha)
    p30_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones30_z12.py")
    )
    if p30_sha != P30_SHA_ESPERADO:
        raise SystemExit("SHA de probe 30 inesperado: %s" % p30_sha)
    p30_rec_sha = _sha256_archivo(
        os.path.join(ROOT, "resultados", "probe_conexiones30_z12.json")
    )
    if p30_rec_sha != P30_RECIBO_SHA_ESPERADO:
        raise SystemExit("SHA de recibo 30 inesperado: %s" % p30_rec_sha)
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

    muestra, R_set, R_recip, S_set = _construir_muestra_32()
    (
        previa_2594,
        previa_2310,
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
        S30,
        S31,
    ) = _construir_previa_2594()

    td_accion = M._permutacion_td_sobre_o2()
    if len(td_accion) != 24 or len(set(x[2] for x in td_accion)) != 24:
        raise AssertionError("Td no actua fielmente sobre o2")

    agg_hil = {
        "puntos": 0,
        "errores_ranks": 0,
        "ranks_por_grado": {d: Counter() for d in range(MAX_GRADO + 1)},
        "ejemplos_error": [],
    }
    agg_kos = {
        "puntos": 0,
        "errores_koszul": 0,
        "checks_koszul": 0,
        "errores_ranks": 0,
        "errores_rank_eval": 0,
        "ranks_por_grado": {d: Counter() for d in GRADOS_KOSZUL},
        "ejemplos_error": [],
    }
    agg_rep = {
        "puntos": 0,
        "errores_rho_R": 0,
        "errores_det_R": 0,
        "errores_rho_I": 0,
        "errores_rank16": 0,
        "traza_R_global": {d: Counter() for d in GRADOS_REP},
        "traza_I_global": {d: Counter() for d in GRADOS_REP},
        "det_R_global": {d: Counter() for d in GRADOS_REP},
        "ejemplos_error": [],
    }
    agg_w = {
        "puntos": 0,
        "errores_nulo": 0,
        "errores_equiv": 0,
        "comprobaciones": 0,
        "ejemplos_error": [],
    }
    errores_base = 0
    errores_accion = 0

    for nm, p, q, origen, signo, paridad in muestra:
        try:
            reps, orb2, rich_pts = P31.P30._datos_punto(p, q)
        except AssertionError:
            errores_base += 1
            continue

        ranks = _rangos_evaluacion(reps)
        agg_hil["puntos"] += 1
        mal_rank = False
        for d, r in enumerate(ranks):
            agg_hil["ranks_por_grado"][d][r] += 1
            if r != RANGOS_ESPERADOS[d]:
                mal_rank = True
        if mal_rank:
            agg_hil["errores_ranks"] += 1
            if len(agg_hil["ejemplos_error"]) < 12:
                agg_hil["ejemplos_error"].append(
                    ["ranks", int(p), int(q), list(ranks)]
                )

        qx, qy, qz = P31._cuarticas(p, q)
        agg_kos["puntos"] += 1
        mal_kos_rank = False
        mal_eval_rank = False
        for d in GRADOS_KOSZUL:
            rmap = _rango_mapa(qx, qy, d)
            agg_kos["ranks_por_grado"][d][rmap] += 1
            if rmap != RANKS_MAPA_ESPERADOS[d]:
                mal_kos_rank = True
            if ranks[d] != RANGOS_ESPERADOS[d]:
                mal_eval_rank = True
            ok, n = _koszul_en_kernel(qx, qy, d)
            agg_kos["checks_koszul"] += int(n)
            if not ok:
                agg_kos["errores_koszul"] += 1
                if len(agg_kos["ejemplos_error"]) < 12:
                    agg_kos["ejemplos_error"].append(
                        ["koszul", int(p), int(q), d]
                    )
        if mal_kos_rank:
            agg_kos["errores_ranks"] += 1
            if len(agg_kos["ejemplos_error"]) < 12:
                agg_kos["ejemplos_error"].append(
                    [
                        "rank_mapa",
                        int(p),
                        int(q),
                        [int(agg_kos["ranks_por_grado"][d].total())
                         for d in GRADOS_KOSZUL],
                    ]
                )
        if mal_eval_rank:
            agg_kos["errores_rank_eval"] += 1
            if len(agg_kos["ejemplos_error"]) < 12:
                agg_kos["ejemplos_error"].append(
                    ["rank_eval", int(p), int(q), list(ranks)]
                )

        prep = _preparar_accion_td(reps, td_accion)
        if prep is None:
            errores_accion += 1
            continue
        info, invs = prep

        agg_rep["puntos"] += 1
        for d in GRADOS_REP:
            if ranks[d] != 16:
                agg_rep["errores_rank16"] += 1
                if len(agg_rep["ejemplos_error"]) < 12:
                    agg_rep["ejemplos_error"].append(
                        ["rank16", int(p), int(q), d, int(ranks[d])]
                    )
        for (prof, pidx, lams), inv, (perm, signs, pi) in zip(
            info, invs, td_accion
        ):
            exp = REP_R_TABLA[prof]
            sgn_perm = _signo_permutacion(pidx)
            for d in GRADOS_REP:
                par = d % 2
                trR = sum(
                    (lams[i] if par else 1)
                    for i in range(16)
                    if pidx[i] == i
                )
                prod_lam = 1
                for lam in lams:
                    prod_lam *= (lam if par else 1)
                detR = sgn_perm * prod_lam
                if trR != exp["traza_R"]:
                    agg_rep["errores_rho_R"] += 1
                    if len(agg_rep["ejemplos_error"]) < 12:
                        agg_rep["ejemplos_error"].append(
                            ["traza_R", int(p), int(q), d,
                             _perfil_str(prof), int(trR)]
                        )
                if detR != exp["det_R"]:
                    agg_rep["errores_det_R"] += 1
                    if len(agg_rep["ejemplos_error"]) < 12:
                        agg_rep["ejemplos_error"].append(
                            ["det_R", int(p), int(q), d,
                             _perfil_str(prof), int(detR)]
                        )
                trS = _traza_s_d(d, inv, signs)
                trI = trS - trR
                if trI != exp["traza_I"][d]:
                    agg_rep["errores_rho_I"] += 1
                    if len(agg_rep["ejemplos_error"]) < 12:
                        agg_rep["ejemplos_error"].append(
                            ["traza_I", int(p), int(q), d,
                             _perfil_str(prof), int(trI)]
                        )
                agg_rep["traza_R_global"][d][trR] += 1
                agg_rep["traza_I_global"][d][trI] += 1
                agg_rep["det_R_global"][d][detR] += 1

        w = P31._pesos_cb(reps, orb2, p, q)
        agg_w["puntos"] += 1
        if any(x == 0 for x in w):
            agg_w["errores_nulo"] += 1
            if len(agg_w["ejemplos_error"]) < 12:
                agg_w["ejemplos_error"].append(
                    ["vector_nulo", int(p), int(q)]
                )
        for prof, pidx, lams in info:
            for i in range(16):
                agg_w["comprobaciones"] += 1
                if w[pidx[i]] != lams[i] * w[i]:
                    agg_w["errores_equiv"] += 1
                    if len(agg_w["ejemplos_error"]) < 12:
                        agg_w["ejemplos_error"].append(
                            ["equivarianza", int(p), int(q),
                             _perfil_str(prof), i]
                        )

    cond_muestra = {
        "S32_260": bool(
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
        "S32_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S32_disjunta_previa_2594": bool(
            len(previa_2594) == PREVIA_2594_ESPERADA
            and len(previa_2310) == PREVIA_2310_ESPERADA
            and len(previa_2050) == PREVIA_2050_ESPERADA
            and len(previa_1766) == PREVIA_1766_ESPERADA
            and len(S30) == S30_ESPERADO
            and len(S31) == S31_ESPERADO
            and len(S_set & previa_2594) == 0
            and len(S_set & previa_2310) == 0
            and len(S_set & previa_2050) == 0
            and len(S_set & previa_1766) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
            and len(S_set & S28) == 0
            and len(S_set & S29) == 0
            and len(S_set & S30) == 0
            and len(S_set & S31) == 0
        ),
        "S32_disjunta_explorados_31_y_post": bool(
            len(S_set & P31.EXPLORADOS_31) == 0
            and len(S_set & EXPLORADOS_POST_31) == 0
        ),
        "accion_Td_sobre_puntos_permutacion": bool(
            errores_accion == 0
        ),
    }

    # H_HILBERT_ESTABILIZACION
    cond_hil = dict(cond_muestra)
    cond_hil.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "rangos_exactos_d0_d11": bool(
                agg_hil["errores_ranks"] == 0
                and agg_hil["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_hil["ranks_por_grado"][d]
                    == Counter({RANGOS_ESPERADOS[d]: N_PUNTOS_ESPERADO})
                    for d in range(MAX_GRADO + 1)
                )
            ),
        }
    )
    veredicto_hil = (
        "H_HILBERT_ESTABILIZACION_32_VERIFICADA"
        if all(cond_hil.values())
        else "H_HILBERT_ESTABILIZACION_32_REFUTADA"
    )

    # H_RESOLUCION_KOSZUL
    cond_kos = dict(cond_muestra)
    cond_kos.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "koszul_en_kernel_d8_d11": bool(
                agg_kos["errores_koszul"] == 0
                and agg_kos["checks_koszul"]
                == KOSZUL_CHECKS_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg_kos["puntos"] == N_PUNTOS_ESPERADO
            ),
            "rangos_mapa_exactos_d8_d11": bool(
                agg_kos["errores_ranks"] == 0
                and agg_kos["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_kos["ranks_por_grado"][d]
                    == Counter({RANKS_MAPA_ESPERADOS[d]: N_PUNTOS_ESPERADO})
                    for d in GRADOS_KOSZUL
                )
            ),
            "rango_evaluacion_16_d8_d11": bool(
                agg_kos["errores_rank_eval"] == 0
                and agg_kos["puntos"] == N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_kos = (
        "H_RESOLUCION_KOSZUL_32_VERIFICADA"
        if all(cond_kos.values())
        else "H_RESOLUCION_KOSZUL_32_REFUTADA"
    )

    # Expectativas globales de la representacion.
    exp_R_global = Counter()
    exp_I_global = {d: Counter() for d in GRADOS_REP}
    exp_det_global = Counter()
    for prof, e in REP_R_TABLA.items():
        n = int(e["count"])
        exp_R_global[e["traza_R"]] += n
        exp_det_global[e["det_R"]] += n
        for d in GRADOS_REP:
            exp_I_global[d][e["traza_I"][d]] += n
    exp_R_global = Counter(
        {k: v * N_PUNTOS_ESPERADO for k, v in exp_R_global.items()}
    )
    exp_det_global = Counter(
        {k: v * N_PUNTOS_ESPERADO for k, v in exp_det_global.items()}
    )
    exp_I_global_total = {
        d: Counter(
            {k: v * N_PUNTOS_ESPERADO for k, v in c.items()}
        )
        for d, c in exp_I_global.items()
    }

    # H_REPRESENTACION_GRADOS_ALTOS
    cond_rep = dict(cond_muestra)
    cond_rep.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "r_d_16_en_d6_d10": bool(
                agg_rep["errores_rank16"] == 0
                and agg_rep["puntos"] == N_PUNTOS_ESPERADO
            ),
            "traza_y_det_R_exactos_d6_d10": bool(
                agg_rep["errores_rho_R"] == 0
                and agg_rep["errores_det_R"] == 0
                and agg_rep["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_rep["traza_R_global"][d] == exp_R_global
                    and agg_rep["det_R_global"][d] == exp_det_global
                    for d in GRADOS_REP
                )
            ),
            "traza_I_exacta_d6_d10": bool(
                agg_rep["errores_rho_I"] == 0
                and agg_rep["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_rep["traza_I_global"][d]
                    == exp_I_global_total[d]
                    for d in GRADOS_REP
                )
            ),
        }
    )
    veredicto_rep = (
        "H_REPRESENTACION_GRADOS_ALTOS_32_VERIFICADA"
        if all(cond_rep.values())
        else "H_REPRESENTACION_GRADOS_ALTOS_32_REFUTADA"
    )

    # H_EQUIVARIANZA_PESOS
    cond_w = dict(cond_muestra)
    cond_w.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "w_no_nulo_en_X": bool(
                agg_w["errores_nulo"] == 0
                and agg_w["puntos"] == N_PUNTOS_ESPERADO
            ),
            "equivarianza_exacta_bajo_Td": bool(
                agg_w["errores_equiv"] == 0
                and agg_w["comprobaciones"]
                == 24 * 16 * N_PUNTOS_ESPERADO
                and agg_w["puntos"] == N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_w = (
        "H_EQUIVARIANZA_PESOS_32_VERIFICADA"
        if all(cond_w.values())
        else "H_EQUIVARIANZA_PESOS_32_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    # Serializacion exacta sin floats.
    ranks_json = {
        str(d): {
            str(int(r)): int(v)
            for r, v in sorted(agg_hil["ranks_por_grado"][d].items())
        }
        for d in range(MAX_GRADO + 1)
    }
    ranks_esperados_json = {
        str(d): int(r) for d, r in sorted(RANGOS_ESPERADOS.items())
    }
    kos_ranks_json = {
        str(d): {
            str(int(r)): int(v)
            for r, v in sorted(agg_kos["ranks_por_grado"][d].items())
        }
        for d in GRADOS_KOSZUL
    }
    kos_ranks_esperados_json = {
        str(d): int(r) for d, r in sorted(RANKS_MAPA_ESPERADOS.items())
    }
    rep_tabla_json = []
    for prof, e in sorted(
        REP_R_TABLA.items(), key=lambda kv: _perfil_str(kv[0])
    ):
        rep_tabla_json.append(
            {
                "perfil": _perfil_str(prof),
                "count": int(e["count"]),
                "traza_R": int(e["traza_R"]),
                "det_R": int(e["det_R"]),
                "traza_I": {
                    str(d): int(e["traza_I"][d]) for d in GRADOS_REP
                },
            }
        )
    traza_R_obs = {
        str(d): {
            str(int(k)): int(v)
            for k, v in sorted(agg_rep["traza_R_global"][d].items())
        }
        for d in GRADOS_REP
    }
    traza_I_obs = {
        str(d): {
            str(int(k)): int(v)
            for k, v in sorted(agg_rep["traza_I_global"][d].items())
        }
        for d in GRADOS_REP
    }
    det_R_obs = {
        str(d): {
            str(int(k)): int(v)
            for k, v in sorted(agg_rep["det_R_global"][d].items())
        }
        for d in GRADOS_REP
    }
    exp_R_json = {
        str(int(k)): int(v) for k, v in sorted(exp_R_global.items())
    }
    exp_I_json = {
        str(d): {
            str(int(k)): int(v)
            for k, v in sorted(exp_I_global_total[d].items())
        }
        for d in GRADOS_REP
    }
    exp_det_json = {
        str(int(k)): int(v) for k, v in sorted(exp_det_global.items())
    }

    salida = {
        "probe": "probe_conexiones32_z12",
        "motor": {
            "importado": "probe_conexiones31_z12.py",
            "sha256_p31": p31_sha,
            "sha256_p31_esperado": P31_SHA_ESPERADO,
            "sha256_recibo_p31": p31_rec_sha,
            "sha256_recibo_p31_esperado": P31_RECIBO_SHA_ESPERADO,
            "sha256_p30": p30_sha,
            "sha256_p30_esperado": P30_SHA_ESPERADO,
            "sha256_recibo_p30": p30_rec_sha,
            "sha256_recibo_p30_esperado": P30_RECIBO_SHA_ESPERADO,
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
                "P32 importa P31 (que importa P30, P29, P28, P27 y P26, "
                "y este solo importa comun.py); no importa "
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
            "S_interseccion_previa_2594": int(len(S_set & previa_2594)),
            "S_interseccion_previa_2310": int(len(S_set & previa_2310)),
            "S_interseccion_previa_2050": int(len(S_set & previa_2050)),
            "S_interseccion_previa_1766": int(len(S_set & previa_1766)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
            "S_interseccion_S27": int(len(S_set & S27)),
            "S_interseccion_S28": int(len(S_set & S28)),
            "S_interseccion_S29": int(len(S_set & S29)),
            "S_interseccion_S30": int(len(S_set & S30)),
            "S_interseccion_S31": int(len(S_set & S31)),
            "S_interseccion_explorados_31": int(
                len(S_set & P31.EXPLORADOS_31)
            ),
            "S_interseccion_explorados_post_31": int(
                len(S_set & EXPLORADOS_POST_31)
            ),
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
                "1<=q<=10, 216<=|p|<=226, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
            "explorados_31": [
                [int(p), int(q)] for p, q in sorted(P31.EXPLORADOS_31)
            ],
            "explorados_post_31": [
                [int(p), int(q)] for p, q in sorted(EXPLORADOS_POST_31)
            ],
        },
        "definiciones": {
            "H_HILBERT_ESTABILIZACION_32": (
                "Rangos de evaluacion de los 16 puntos de X en P^2 para "
                "d=0..11: 1,3,6,10,13,15,16,16,16,16,16,16; "
                "dim I_d=0,0,0,0,2,6,12,20,29,39,50,62; en particular "
                "r_d=16 y dim I_d=binom(d+2,2)-16 para d=6..11."
            ),
            "H_RESOLUCION_KOSZUL_32": (
                "Phi_d(A,B)=A Q_x+B Q_y; para d=8..11 la relacion de Koszul "
                "Phi_d(C Q_y,-C Q_x)=0 es identica para todo monomio C de "
                "grado d-8, rk(Phi_d)=2 dim S_{d-4}-dim S_{d-8}="
                "29,39,50,62 y r_d=16, luego ker(Phi_d)=K_d e im(Phi_d)=I_d "
                "y la resolucion minima 0->S(-8)->S(-4)^2->S->R->0 es "
                "exacta hasta grado 11."
            ),
            "H_REPRESENTACION_GRADOS_ALTOS_32": (
                "Para d=6..10, r_d=16 y R_d=Q^16 con la accion de Td por "
                "permutacion con signos (g.v)_i=(lambda_i)^d v_{pidx(i)}; "
                "traza y determinante de R_d constantes por perfil "
                "(16,0,4,0,1) y det 1; traza de I_d=tr S_d-tr R_d con la "
                "tabla exacta pre-registrada derivada de U tensor S_{d-4} "
                "- det(U) tensor S_{d-8}."
            ),
            "H_EQUIVARIANZA_PESOS_32": (
                "w_u!=0 y si g.u_i=lambda_i u_j entonces w_{u_j}="
                "lambda_i w_{u_i} para todo g en Td y todo u en X."
            ),
        },
        "h_hilbert_estabilizacion_32": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_hil.items())
            },
            "veredicto": veredicto_hil,
            "agregado": {
                "puntos": int(agg_hil["puntos"]),
                "ranks_por_grado": ranks_json,
                "ranks_esperados": ranks_esperados_json,
                "dims_I_esperadas": {
                    str(d): int(v)
                    for d, v in sorted(DIMS_I_ESPERADAS.items())
                },
                "errores_ranks": int(agg_hil["errores_ranks"]),
                "ejemplos_error": agg_hil["ejemplos_error"],
            },
        },
        "h_resolucion_koszul_32": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_kos.items())
            },
            "veredicto": veredicto_kos,
            "agregado": {
                "puntos": int(agg_kos["puntos"]),
                "checks_koszul": int(agg_kos["checks_koszul"]),
                "errores_koszul": int(agg_kos["errores_koszul"]),
                "errores_ranks": int(agg_kos["errores_ranks"]),
                "errores_rank_eval": int(agg_kos["errores_rank_eval"]),
                "ranks_por_grado": kos_ranks_json,
                "ranks_esperados": kos_ranks_esperados_json,
                "ejemplos_error": agg_kos["ejemplos_error"],
            },
        },
        "h_representacion_grados_altos_32": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_rep.items())
            },
            "veredicto": veredicto_rep,
            "agregado": {
                "puntos": int(agg_rep["puntos"]),
                "errores_rho_R": int(agg_rep["errores_rho_R"]),
                "errores_det_R": int(agg_rep["errores_det_R"]),
                "errores_rho_I": int(agg_rep["errores_rho_I"]),
                "errores_rank16": int(agg_rep["errores_rank16"]),
                "tabla_esperada_por_punto": rep_tabla_json,
                "traza_R_global_observada": traza_R_obs,
                "traza_R_global_esperada": exp_R_json,
                "det_R_global_observado": det_R_obs,
                "det_R_global_esperado": exp_det_json,
                "traza_I_global_observada": traza_I_obs,
                "traza_I_global_esperada": exp_I_json,
                "ejemplos_error": agg_rep["ejemplos_error"],
            },
        },
        "h_equivarianza_pesos_32": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_w.items())
            },
            "veredicto": veredicto_w,
            "agregado": {
                "puntos": int(agg_w["puntos"]),
                "comprobaciones": int(agg_w["comprobaciones"]),
                "errores_nulo": int(agg_w["errores_nulo"]),
                "errores_equiv": int(agg_w["errores_equiv"]),
                "ejemplos_error": agg_w["ejemplos_error"],
            },
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_HILBERT_ESTABILIZACION_32: sobre S32, los 16 puntos "
                    "de X tienen rangos de evaluacion "
                    "1,3,6,10,13,15,16,16,16,16,16,16 en grados 0..11 y "
                    "dim I_d=0,0,0,0,2,6,12,20,29,39,50,62."
                ),
                (
                    "H_RESOLUCION_KOSZUL_32: sobre S32, Phi_d(A,B)=A Q_x+"
                    "B Q_y tiene kernel generado por la relacion de Koszul "
                    "(C Q_y,-C Q_x) y rango 29,39,50,62 en d=8..11, de modo "
                    "que la resolucion minima de R=S/I es exacta hasta "
                    "grado 11."
                ),
                (
                    "H_REPRESENTACION_GRADOS_ALTOS_32: sobre S32, para "
                    "d=6..10, R_d=Q^16 con accion de Td por permutacion con "
                    "signos, traza y determinante por perfil constantes, y "
                    "traza de I_d=tr S_d-tr R_d con la tabla exacta "
                    "derivada de U tensor S_{d-4} - det(U) tensor S_{d-8}."
                ),
                (
                    "H_EQUIVARIANZA_PESOS_32: sobre S32, w es no nulo en "
                    "todo X y w_{u_j}=lambda_i w_{u_i} cuando "
                    "g.u_i=lambda_i u_j, para todo g en Td."
                ),
            ],
            "lectura": (
                "El probe abre el nivel de la resolucion libre y de la "
                "estructura de Gorenstein de X=V(a) en P^2: si las leyes "
                "se confirman, X es interseccion completa de dos cuartas "
                "Q_x,Q_y con resolucion minima 0->S(-8)->S(-4)^2->S->R->0, "
                "serie de Hilbert (1+2t+3t^2+4t^3+3t^4+2t^5+t^6)/(1-t) y "
                "caracter de I_d/R_d dado por U tensor S_{d-4}-det(U) "
                "tensor S_{d-8}. Las leyes se confirman o refutan "
                "exclusivamente sobre S32; no se afirma exactitud en "
                "grados >11, no se extrapola a valores excepcionales "
                "pequenos, no se identifica X con otra geometria y no se "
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
                "S32: R=130, R^R=130, S=260, disjunta de la cadena "
                "previa 2594 (previa2310+S31) y de los puntos explorados."
            ),
            "H_HILBERT_ESTABILIZACION_32: " + veredicto_hil + ".",
            "H_RESOLUCION_KOSZUL_32: " + veredicto_kos + ".",
            "H_REPRESENTACION_GRADOS_ALTOS_32: " + veredicto_rep + ".",
            "H_EQUIVARIANZA_PESOS_32: " + veredicto_w + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones32_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_HILBERT_ESTABILIZACION_32:", veredicto_hil)
    print("H_RESOLUCION_KOSZUL_32:", veredicto_kos)
    print("H_REPRESENTACION_GRADOS_ALTOS_32:", veredicto_rep)
    print("H_EQUIVARIANZA_PESOS_32:", veredicto_w)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
