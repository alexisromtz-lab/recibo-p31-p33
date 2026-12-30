#!/usr/bin/env python3
"""
probe_conexiones31_z12.py — trigesima primera ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones30_z12.py,
probe_conexiones29_z12.py, probe_conexiones28_z12.py,
probe_conexiones27_z12.py, probe_conexiones26_z12.py ni sus recibos.
Solo escribe resultados/probe_conexiones31_z12.json.

Motor: se importa probe_conexiones30_z12 (SHA-256 documentado y verificado
contra el valor congelado), que importa probe_conexiones29_z12,
probe_conexiones28_z12, probe_conexiones27_z12 y probe_conexiones26_z12
(SHA-256 tambien verificados aqui) y este ultimo solo importa comun.py
(SHA-256 verificado). No se importan P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.

PRE-REGISTRO (fijado antes de medir S31; tambien en el JSON):

  [Motivacion y estatus]
  Probe 30 verifico, sobre S30, la composicion de las 2458 conicas de V(a),
  la accion de Td sobre ellas, la incidencia con o2 y la geometria de las
  tres conicas diagonales suaves D_i de N=8. En exploracion posterior en
  solo lectura, sobre puntos ya medidos de la cadena previa y unos pocos
  puntos de control fuera de S31 (incluido 199/1, que queda contaminado
  para esta muestra), nunca usada como confirmacion, se observaron
  regularidades nuevas en el espacio de formas que se anulan en X=V(a):
    (i) la funcion de Hilbert de X en P^2 parece estabilizarse en 16 a
        partir del grado 6, con rangos de evaluacion 1,3,6,10,13,15,16,16;
    (ii) existen tres cuartas explicitas Q_x,Q_y,Q_z con Q_x-Q_y+Q_z=0
         identicamente, que se anulan en X y cuyo espacio generado tiene
         dimension 2;
    (iii) los multiplos de Q_x,Q_y parecen generar el ideal de X en los
          grados bajos;
    (iv) existe una unica relacion lineal entre las 16 evaluaciones en
         grado 5, con pesos explicitos en o1 y o2;
    (v) Td actua sobre el plano span{Q_x,Q_y} como la representacion
        bidimensional irreducible de S4 con nucleo V4.
  Ninguna medicion de S30 ni de los puntos explorados se presenta como
  confirmacion: la confirmacion se hace exclusivamente sobre la muestra
  fresca S31 que no se mide antes de fijar este pre-registro.

  [Muestra fresca S31]
    R = { p/q : 1 <= q <= 10, 205 <= |p| <= 215, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p,q) -> (q,p) si p>0 y -> (-q,-p) si p<0. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 142, |R^R| = 142, R interseccion R^R = vacio, |S| = 284;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 94, denominador_par = 94,
               ambos_impares = 96;
    signos: S+ = 142, S- = 142.
  Prediccion de frescura: S31 es disjunta de la cadena cerrada previa a
  P30 (previa_1766 = 962 de P1..P23 + 256 de S26 + 276 de S27 + 272 de S28
  + 284 de S29 = 2050 puntos), de S30 (260), de la union previa
  2050 + 260 = 2310, y de los puntos consultados en la exploracion
  (conjunto EXPLORADOS_31 documentado en el codigo, que incluye 199/1).

  [Definiciones proyectivas y de formas]
  Para a=p/q en S31, V(a)=to4(z16_coords(p,q)) tiene 16 clases en P^3
  con cuarta coordenada 0; se identifica con X=V(a) de 16 puntos en P^2
  tomando en cada clase el representante entero primitivo (x,y,z)
  (gcd=1, primer componente no nulo positivo). Sean
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  El grupo Td es el grupo de 24 transformaciones proyectivas inducidas por
  las 24 matrices monomiales enteras que preservan el tetraedro
    T = {[1:1:1], [1:-1:-1], [-1:1:-1], [-1:-1:1]} = o2;
  Td actua fielmente sobre T y es isomorfo a S4.
  Para cada g=(perm,signs) en Td, la accion sobre puntos es
    (g.u)_i = signs[i] * u_{perm[i]},
  y la accion sobre formas es (g.f)(u)=f(g^{-1}u). Si pi_g es la
  permutacion inducida por g sobre los 4 puntos de o2, su perfil de ciclo
  es la tupla ordenada de longitudes de ciclo de pi_g.

  Para cada grado d >= 0 sea S_d el espacio de formas homogeneas de grado d
  en x,y,z, con base los monomios (x^a y^b z^c), a+b+c=d. Sea E_d la
  matriz de evaluacion 16 x dim(S_d) de los 16 puntos de X; sea r_d su
  rango sobre Q e I_d el subespacio de formas de grado d que se anulan
  en X. Entonces dim(I_d) = dim(S_d) - r_d.

  Sean A = p^2 + q^2 y B = q^2, y definanse las tres conicas diagonales
  de P30:
    D_x = A x^2 - B(y^2 + z^2),
    D_y = A y^2 - B(x^2 + z^2),
    D_z = A z^2 - B(x^2 + y^2).
  Se definen las tres cuartas enteras:
    Q_x = (y^2 - z^2) D_x,
    Q_y = (x^2 - z^2) D_y,
    Q_z = (x^2 - y^2) D_z.
  Para cada punto de X y su representante canonico u=(x,y,z), sea
    sigma(u) = +1 si x*y*z > 0, y sigma(u) = -1 si x*y*z < 0.
  Sea M(a) = |p| * q^2 * (p^2 + 2 q^2). Se define el vector entero w en
  Q^16:
    w_u = sigma(u)            si u en o1,
    w_u = -M(a) * sigma(u)    si u en o2.

  [H_FUNCION_HILBERT_31]
  Para todo a=p/q de S31:
    (H0) Para d=0,1,2,3,4,5,6,7,8 se tiene
           dim(S_d) = 1,3,6,10,15,21,28,36,45
         y el rango de evaluacion r_d de los 16 puntos de X es exactamente
           r_d = 1,3,6,10,13,15,16,16,16.
         Equivalentemente, dim(I_d) = dim(S_d)-r_d es
           0,0,0,0,2,6,12,20,29
         para d=0..8. En particular la funcion de Hilbert de X vale
           1,3,6,10,13,15,16,16,16
         en grados 0..8.
  Criterio: H_FUNCION_HILBERT_31 es VERIFICADA solo si (H0) se cumple
  para todos los 284 puntos de S31 con 0 errores.

  [H_CUARTICAS_31]
  Para todo a=p/q de S31, con Q_x,Q_y,Q_z definidas arriba:
    (Q0) Q_x - Q_y + Q_z = 0 identicamente como polinomio en Z[x,y,z], y
         Q_x,Q_y,Q_z se anulan en los 16 puntos de X.
    (Q1) Q_x y Q_y son linealmente independientes sobre Q y dim(I_4)=2;
         por tanto I_4 = span_Q{Q_x,Q_y} = span_Q{Q_x,Q_y,Q_z}.
  Criterio: H_CUARTICAS_31 es VERIFICADA solo si (Q0)-(Q1) se cumplen
  para todos los 284 puntos de S31 con 0 errores.

  [H_GENERACION_31]
  Para todo a=p/q de S31 y para d=4,5,6,7,8:
    (G0) Sea G_d = span_Q{ A*Q_x + B*Q_y : A,B en S_{d-4} }.
         Se cumple G_d contenido en I_d y
           dim(G_d) = dim(S_d) - r_d = 2,6,12,20,29
         para d=4,5,6,7,8 respectivamente; por tanto G_d = I_d en esos
         cinco grados. Esto verifica que el ideal de X esta generado en
         grado 4 por Q_x,Q_y hasta grado 8 inclusive; no se afirma aqui
         la igualdad de ideales en grados mayores ni se invoca Bezout
         como prueba.
  Criterio: H_GENERACION_31 es VERIFICADA solo si (G0) se cumple para
  todos los 284 puntos de S31 con 0 errores.

  [H_DEPENDENCIA_GRADO_5_31]
  Para todo a=p/q de S31, con w definido arriba:
    (B0) r_5 = 15; por tanto el espacio de relaciones lineales
           R_5 = { v en Q^16 : sum_u v_u f(u) = 0 para toda f en S_5 }
         tiene dimension 16 - r_5 = 1.
    (B1) El vector entero w es no nulo y pertenece a R_5, es decir,
           sum_u w_u * x^a y^b z^c = 0
         para todo monomio x^a y^b z^c de grado 5 (21 monomios). Como
         dim(R_5)=1, w genera R_5.
  Criterio: H_DEPENDENCIA_GRADO_5_31 es VERIFICADA solo si (B0)-(B1) se
  cumplen para todos los 284 puntos de S31 con 0 errores.

  [H_REPRESENTACION_TD_31]
  Para todo a=p/q de S31, con I_4=span_Q{Q_x,Q_y}:
    (R0) I_4 es invariante bajo Td: para cada g en Td, g.Q_x y g.Q_y son
         combinaciones Q-lineales de Q_x,Q_y. Se escribe la matriz 2x2
         rho(g) = [[a,c],[b,d]] en la base ordenada (Q_x,Q_y) mediante
           g.Q_x = a Q_x + b Q_y,   g.Q_y = c Q_x + d Q_y.
    (R1) La imagen de rho tiene exactamente 6 matrices distintas, y el
         nucleo de rho es exactamente el subgrupo V4 de 4 elementos
         formado por la identidad (perfil (1,1,1,1)) y los 3 elementos
         con perfil de ciclo (2,2) sobre o2; es decir, rho(g)=I_2
         exactamente para esos 4 elementos, y rho(g) != I_2 para los
         otros 20.
    (R2) La tabla exacta por perfil de ciclo sobre o2 es:
           perfil        nº elementos   traza(rho)   det(rho)   rho=I?
           (1,1,1,1)          1             2           1        si
           (2,2)              3             2           1        si
           (1,1,2)            6             0          -1        no
           (4,)               6             0          -1        no
           (1,3)              8            -1           1        no
         Equivalentemente, la distribucion global de trazas es
         {2:4, 0:12, -1:8} y la de determinantes es {1:12, -1:12}.
         Esta es la representacion irreducible bidimensional de S4
         (particion (2,2)), con nucleo V4 y cociente S4/V4 ~= S3.
  Criterio: H_REPRESENTACION_TD_31 es VERIFICADA solo si (R0)-(R2) se
  cumplen para todos los 284 puntos de S31 con 0 errores.

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_FUNCION_HILBERT_31_VERIFICADA / _REFUTADA
    H_CUARTICAS_31_VERIFICADA / _REFUTADA
    H_GENERACION_31_VERIFICADA / _REFUTADA
    H_DEPENDENCIA_GRADO_5_31_VERIFICADA / _REFUTADA
    H_REPRESENTACION_TD_31_VERIFICADA / _REFUTADA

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
from math import gcd

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones31_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones30_z12 as P30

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

M = P30.M
P = P30.P
Q = P30.Q

N_PUNTOS_ESPERADO = 284
R_ESPERADO = 142
R_RECIP_ESPERADO = 142
PARIDADES_ESPERADAS = {
    "numerador_par": 94,
    "denominador_par": 94,
    "ambos_impares": 96,
}
SIGNOS_ESPERADOS = {"+": 142, "-": 142}
PREVIA_1766_ESPERADA = 1766
PREVIA_2050_ESPERADA = 2050
S30_ESPERADO = 260
PREVIA_2310_ESPERADA = 2310

# Puntos consultados en exploracion posterior a P30. 199/1 no pertenece a
# la cadena previa pero fue medido en la exploracion; se excluye de S31.
EXPLORADOS_31 = frozenset(
    {
        (188, 1),
        (189, 1),
        (191, 1),
        (193, 1),
        (197, 1),
        (199, 1),
        (187, 3),
        (181, 7),
        (-188, 1),
        (-187, 3),
        (2, 1),
        (-2, 1),
        (3, 2),
        (-3, 2),
        (191, 4),
        (194, 5),
        (198, 5),
        (143, 2),
        (141, 1),
        (137, 3),
        (151, 7),
    }
)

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
}
DIMS_I_ESPERADAS = {
    0: 0,
    1: 0,
    2: 0,
    3: 0,
    4: 2,
    5: 6,
    6: 12,
    7: 20,
    8: 29,
}
DIMS_GEN_ESPERADAS = {
    4: 2,
    5: 6,
    6: 12,
    7: 20,
    8: 29,
}

# Tabla pre-registrada de la representacion de Td sobre I_4.
REP_TABLA = {
    (1, 1, 1, 1): {
        "count": 1,
        "trace": Fraction(2),
        "det": Fraction(1),
        "ident": True,
    },
    (2, 2): {
        "count": 3,
        "trace": Fraction(2),
        "det": Fraction(1),
        "ident": True,
    },
    (1, 1, 2): {
        "count": 6,
        "trace": Fraction(0),
        "det": Fraction(-1),
        "ident": False,
    },
    (4,): {
        "count": 6,
        "trace": Fraction(0),
        "det": Fraction(-1),
        "ident": False,
    },
    (1, 3): {
        "count": 8,
        "trace": Fraction(-1),
        "det": Fraction(1),
        "ident": False,
    },
}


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


def _construir_muestra_31():
    R_set = set()
    for q in range(1, 11):
        for p in list(range(-215, -204)) + list(range(205, 216)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R31 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R31 y R31^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S31")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S31 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S31 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S31 fuera de D")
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


def _construir_previa_2310():
    (
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
    ) = P30._construir_previa_2050()
    if len(previa_2050) != PREVIA_2050_ESPERADA:
        raise AssertionError("previa 2050 inesperada")
    _m30, _R30, _R30r, S30 = P30._construir_muestra_30()
    if len(S30) != S30_ESPERADO:
        raise AssertionError("S30 inesperado")
    if previa_2050 & S30:
        raise AssertionError("previa 2050 y S30 no disjuntas")
    union = previa_2050 | S30
    if len(union) != PREVIA_2310_ESPERADA:
        raise AssertionError("union previa 2310 inesperada")
    return (
        union,
        previa_2050,
        previa_1766,
        previa_962,
        S26,
        S27,
        S28,
        S29,
        S30,
    )


# ---------------------------------------------------------------------------
# Monomios, polinomios exactos y algebra lineal sobre enteros
# ---------------------------------------------------------------------------
def _monomios(d):
    return [
        (a, b, d - a - b)
        for a in range(d + 1)
        for b in range(d + 1 - a)
    ]


MONS = {d: _monomios(d) for d in range(9)}
IDX = {d: {e: i for i, e in enumerate(MONS[d])} for d in range(9)}


def _mul_poly(poly1, poly2):
    out = {}
    for e1, c1 in poly1.items():
        for e2, c2 in poly2.items():
            e = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2])
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c != 0}


def _cuarticas(p, q):
    A = p * p + q * q
    B = q * q
    d_x = {(2, 0, 0): A, (0, 2, 0): -B, (0, 0, 2): -B}
    d_y = {(2, 0, 0): -B, (0, 2, 0): A, (0, 0, 2): -B}
    d_z = {(2, 0, 0): -B, (0, 2, 0): -B, (0, 0, 2): A}
    par_x = {(0, 2, 0): 1, (0, 0, 2): -1}
    par_y = {(2, 0, 0): 1, (0, 0, 2): -1}
    par_z = {(2, 0, 0): 1, (0, 2, 0): -1}
    return (
        _mul_poly(par_x, d_x),
        _mul_poly(par_y, d_y),
        _mul_poly(par_z, d_z),
    )


def _eval_poly(poly, u):
    x, y, z = u
    s = 0
    for (a, b, c), coef in poly.items():
        s += coef * (x ** a) * (y ** b) * (z ** c)
    return s


def _vector_poly(poly, d):
    return [poly.get(e, 0) for e in MONS[d]]


def _transformar_cuarta(poly, perm, signs):
    # v_i = signs[i] * u[perm[i]]  =>  u_j = signs[q[j]] * v_{q[j]},
    # donde q[perm[i]] = i.  Se sustituye en poly(u) para obtener (g.poly)(v).
    inv = [0, 0, 0]
    for i in range(3):
        inv[perm[i]] = i
    out = {}
    for (a, b, c), coef in poly.items():
        if coef == 0:
            continue
        ne = [0, 0, 0]
        sgn = 1
        for k, e in enumerate((a, b, c)):
            if e:
                target = inv[k]
                ne[target] += e
                if signs[inv[k]] == -1 and (e % 2) == 1:
                    sgn = -sgn
        key = (ne[0], ne[1], ne[2])
        out[key] = out.get(key, 0) + coef * sgn
    return {e: c for e, c in out.items() if c != 0}


def _pivote_base(u, v):
    n = len(u)
    for i in range(n):
        for j in range(i + 1, n):
            det = u[i] * v[j] - u[j] * v[i]
            if det != 0:
                return i, j, det
    return None


def _coord_en_base(u, v, w, pivote):
    i, j, det = pivote
    a = Fraction(w[i] * v[j] - w[j] * v[i], det)
    b = Fraction(u[i] * w[j] - u[j] * w[i], det)
    for k in range(len(u)):
        if a * u[k] + b * v[k] != w[k]:
            return None
    return a, b


def _rangos_evaluacion(reps):
    ranks = []
    for d in range(9):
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


def _dimensiones_generadas(qx, qy):
    dims = []
    for d in range(4, 9):
        ms = MONS[d]
        idx = IDX[d]
        rows = []
        for m in MONS[d - 4]:
            for poly in (qx, qy):
                row = [0] * len(ms)
                for e, coef in poly.items():
                    ee = (e[0] + m[0], e[1] + m[1], e[2] + m[2])
                    row[idx[ee]] += coef
                rows.append(row)
        dims.append(M._rango_filas(rows))
    return dims


def _pesos_cb(reps, orb2, p, q):
    Mval = abs(p) * q * q * (p * p + 2 * q * q)
    w = []
    for u, is_o2 in zip(reps, orb2):
        prod = u[0] * u[1] * u[2]
        if prod == 0:
            raise AssertionError("coordenada nula en punto de X")
        sg = 1 if prod > 0 else -1
        w.append(-Mval * sg if is_o2 else sg)
    return w


def _perfil_str(prof):
    return "(" + ",".join(str(int(x)) for x in prof) + ")"


def _frac_str(fr):
    if fr.denominator == 1:
        return str(int(fr.numerator))
    return "%d/%d" % (int(fr.numerator), int(fr.denominator))


# ---------------------------------------------------------------------------
# Evaluacion de la representacion de Td sobre I_4
# ---------------------------------------------------------------------------
def _evaluar_representacion(p, q, qx, qy, td_accion, agg):
    vx = _vector_poly(qx, 4)
    vy = _vector_poly(qy, 4)
    pivote = _pivote_base(vx, vy)
    if pivote is None:
        agg["errores_estabilidad"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["base_dependiente", int(p), int(q)]
            )
        return

    mats = set()
    prof_counts = Counter()
    prof_traza = defaultdict(Counter)
    prof_det = defaultdict(Counter)
    prof_ident = defaultdict(Counter)

    for perm, signs, pi in td_accion:
        prof = P30._ciclo_perm4(pi)
        im0 = _transformar_cuarta(qx, perm, signs)
        im1 = _transformar_cuarta(qy, perm, signs)
        vec0 = _vector_poly(im0, 4)
        vec1 = _vector_poly(im1, 4)
        c0 = _coord_en_base(vx, vy, vec0, pivote)
        c1 = _coord_en_base(vx, vy, vec1, pivote)
        if c0 is None or c1 is None:
            agg["errores_estabilidad"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["I4_no_estable", int(p), int(q)]
                )
            return
        a, b = c0
        c, d = c1
        mat = (a, b, c, d)
        mats.add(mat)
        tr = a + d
        det = a * d - b * c
        es_identidad = a == 1 and b == 0 and c == 0 and d == 1
        prof_counts[prof] += 1
        prof_traza[prof][tr] += 1
        prof_det[prof][det] += 1
        prof_ident[prof][bool(es_identidad)] += 1

    agg["matrices_distintas_hist"][len(mats)] += 1
    if len(mats) != 6:
        agg["errores_imagen"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                ["imagen", int(p), int(q), len(mats)]
            )

    tabla_ok = set(prof_counts) == set(REP_TABLA)
    if tabla_ok:
        for prof, exp in REP_TABLA.items():
            n = exp["count"]
            if prof_counts[prof] != n:
                tabla_ok = False
            if prof_traza[prof] != Counter({exp["trace"]: n}):
                tabla_ok = False
            if prof_det[prof] != Counter({exp["det"]: n}):
                tabla_ok = False
            if prof_ident[prof] != Counter({exp["ident"]: n}):
                tabla_ok = False
    if not tabla_ok:
        agg["errores_tabla"] += 1
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [
                    "tabla",
                    int(p),
                    int(q),
                    sorted(
                        (_perfil_str(k), int(v))
                        for k, v in prof_counts.items()
                    ),
                ]
            )

    for prof, n in prof_counts.items():
        agg["conteo_perfil_global"][prof] += int(n)
    for prof, ctr in prof_traza.items():
        for tr, n in ctr.items():
            agg["traza_perfil_global"][(prof, tr)] += int(n)
    for prof, ctr in prof_det.items():
        for det, n in ctr.items():
            agg["det_perfil_global"][(prof, det)] += int(n)
    for prof, ctr in prof_ident.items():
        for ident, n in ctr.items():
            agg["ident_perfil_global"][(prof, bool(ident))] += int(n)
    agg["puntos"] += 1


# ---------------------------------------------------------------------------
# Autotest
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_31()
    if (
        len(R_set) != R_ESPERADO
        or len(R_recip) != R_RECIP_ESPERADO
        or len(S_set) != N_PUNTOS_ESPERADO
        or len(muestra) != N_PUNTOS_ESPERADO
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 31")
    if Counter(Q._paridad(p, q) for p, q in S_set) != PARIDADES_ESPERADAS:
        raise AssertionError("autotest paridades 31")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != SIGNOS_ESPERADOS:
        raise AssertionError("autotest signos 31")
    prev2310, *_ = _construir_previa_2310()
    if len(prev2310) != PREVIA_2310_ESPERADA or (S_set & prev2310):
        raise AssertionError("autotest frescura 31")
    if S_set & EXPLORADOS_31:
        raise AssertionError("autotest S31 toca explorados 31")
    if not all((-p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre signo 31")
    if not all(Q._reciproco(p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre reciproco 31")
    casos += 1

    for d in range(9):
        if len(MONS[d]) != (d + 1) * (d + 2) // 2:
            raise AssertionError("autotest numero de monomios")
        if len(MONS[d]) - RANGOS_ESPERADOS[d] != DIMS_I_ESPERADAS[d]:
            raise AssertionError("autotest dimensiones I_d")
    if len(MONS[5]) != 21 or len(MONS[4]) != 15:
        raise AssertionError("autotest monomios 4 y 5")
    if len(REP_TABLA) != 5 or sum(v["count"] for v in REP_TABLA.values()) != 24:
        raise AssertionError("autotest tabla REP")
    if sum(v["count"] for v in REP_TABLA.values() if v["ident"]) != 4:
        raise AssertionError("autotest nucleo REP")
    casos += 1

    # Relacion simbolica de las tres cuartas y evaluacion en puntos de X.
    p, q = 3, 2
    qx, qy, qz = _cuarticas(p, q)
    rel = {}
    for poly, scale in ((qx, 1), (qy, -1), (qz, 1)):
        for e, c in poly.items():
            rel[e] = rel.get(e, 0) + scale * c
    if {e: c for e, c in rel.items() if c != 0}:
        raise AssertionError("autotest relacion cuarticas")
    pts_prueba = [
        (p, q, q),
        (q, p, q),
        (q, q, p),
        (-p, q, q),
        (q, -p, q),
        (q, q, -p),
    ]
    for u in pts_prueba:
        if (
            _eval_poly(qx, u) != 0
            or _eval_poly(qy, u) != 0
            or _eval_poly(qz, u) != 0
        ):
            raise AssertionError("autotest anulacion cuarticas")
    if _eval_poly(qx, (1, 2, 3)) == 0:
        raise AssertionError("autotest cuartica no nula")
    if M._rango_filas([_vector_poly(qx, 4), _vector_poly(qy, 4)]) != 2:
        raise AssertionError("autotest independencia cuarticas")
    casos += 1

    # Transformacion de cuartas: identidad y permutacion x<->y.
    qx3 = _cuarticas(3, 2)[0]
    if _transformar_cuarta(qx3, (0, 1, 2), (1, 1, 1)) != qx3:
        raise AssertionError("autotest transformacion identidad")
    qy3 = _cuarticas(3, 2)[1]
    tr_swap = _transformar_cuarta(qx3, (1, 0, 2), (1, 1, 1))
    if tr_swap == {}:
        raise AssertionError("autotest transformacion swap nula")
    if _eval_poly(tr_swap, (2, 3, 5)) != _eval_poly(qx3, (3, 2, 5)):
        raise AssertionError("autotest transformacion swap")
    casos += 1

    # Vector de pesos de grado 5 para un punto sintetico: M(3/2)=204.
    w = _pesos_cb(
        [(3, 2, 2), (1, 1, 1)],
        [False, True],
        3,
        2,
    )
    if 3 * 2 * 2 * 2 > 0:
        sg0 = 1
    else:
        sg0 = -1
    if w != [sg0, -204]:
        raise AssertionError("autotest pesos CB: %r" % (w,))
    casos += 1

    if _rango_filas_prueba() != 2:
        raise AssertionError("autotest rango")
    casos += 1

    return {"casos": int(casos), "ok": True}


def _rango_filas_prueba():
    return M._rango_filas(
        [
            [1, 2, 3],
            [2, 4, 6],
            [0, 1, 1],
        ]
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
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

    muestra, R_set, R_recip, S_set = _construir_muestra_31()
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
    ) = _construir_previa_2310()

    td_accion = M._permutacion_td_sobre_o2()
    if len(td_accion) != 24 or len(set(x[2] for x in td_accion)) != 24:
        raise AssertionError("Td no actua fielmente sobre o2")

    agg_hil = {
        "puntos": 0,
        "errores_ranks": 0,
        "ranks_por_grado": {d: Counter() for d in range(9)},
        "ejemplos_error": [],
    }
    agg_cuar = {
        "puntos": 0,
        "errores_relacion": 0,
        "errores_anulacion": 0,
        "evaluaciones_cuarticas": 0,
        "errores_independencia": 0,
        "errores_dim_I4": 0,
        "ejemplos_error": [],
    }
    agg_gen = {
        "puntos": 0,
        "errores_dim": 0,
        "errores_contencion": 0,
        "dims_global": {d: Counter() for d in range(4, 9)},
        "ejemplos_error": [],
    }
    agg_cb = {
        "puntos": 0,
        "errores_rango5": 0,
        "errores_vector_nulo": 0,
        "monomiales_5": 0,
        "errores_ortogonalidad": 0,
        "ejemplos_error": [],
    }
    agg_rep = {
        "puntos": 0,
        "errores_estabilidad": 0,
        "errores_imagen": 0,
        "errores_tabla": 0,
        "conteo_perfil_global": Counter(),
        "traza_perfil_global": Counter(),
        "det_perfil_global": Counter(),
        "ident_perfil_global": Counter(),
        "matrices_distintas_hist": Counter(),
        "ejemplos_error": [],
    }
    errores_base = 0

    for nm, p, q, origen, signo, paridad in muestra:
        try:
            reps, orb2, rich_pts = P30._datos_punto(p, q)
        except AssertionError:
            errores_base += 1
            continue

        # H_FUNCION_HILBERT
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

        # H_CUARTICAS
        qx, qy, qz = _cuarticas(p, q)
        agg_cuar["puntos"] += 1
        rel = {}
        for poly, scale in ((qx, 1), (qy, -1), (qz, 1)):
            for e, c in poly.items():
                rel[e] = rel.get(e, 0) + scale * c
        if {e: c for e, c in rel.items() if c != 0}:
            agg_cuar["errores_relacion"] += 1
            if len(agg_cuar["ejemplos_error"]) < 12:
                agg_cuar["ejemplos_error"].append(
                    ["relacion", int(p), int(q)]
                )
        anula_xy_ok = True
        anula_ok = True
        for tag, poly in (("Qx", qx), ("Qy", qy), ("Qz", qz)):
            for idx_u, u in enumerate(reps):
                agg_cuar["evaluaciones_cuarticas"] += 1
                if _eval_poly(poly, u) != 0:
                    anula_ok = False
                    if tag in ("Qx", "Qy"):
                        anula_xy_ok = False
                    if len(agg_cuar["ejemplos_error"]) < 12:
                        agg_cuar["ejemplos_error"].append(
                            ["anulacion", int(p), int(q), tag, int(idx_u)]
                        )
                    break
        if not anula_ok:
            agg_cuar["errores_anulacion"] += 1
        vx = _vector_poly(qx, 4)
        vy = _vector_poly(qy, 4)
        if not anula_xy_ok and len(agg_gen["ejemplos_error"]) < 12:
            agg_gen["ejemplos_error"].append(
                ["contencion_qx_qy", int(p), int(q)]
            )
        if M._rango_filas([vx, vy]) != 2:
            agg_cuar["errores_independencia"] += 1
            if len(agg_cuar["ejemplos_error"]) < 12:
                agg_cuar["ejemplos_error"].append(
                    ["independencia", int(p), int(q)]
                )
        if len(MONS[4]) - ranks[4] != 2:
            agg_cuar["errores_dim_I4"] += 1
            if len(agg_cuar["ejemplos_error"]) < 12:
                agg_cuar["ejemplos_error"].append(
                    ["dim_I4", int(p), int(q), len(MONS[4]) - ranks[4]]
                )

        # H_GENERACION
        dims_gen = _dimensiones_generadas(qx, qy)
        agg_gen["puntos"] += 1
        mal_dim = False
        for d, dim in zip(range(4, 9), dims_gen):
            agg_gen["dims_global"][d][dim] += 1
            if dim != DIMS_GEN_ESPERADAS[d] or dim != len(MONS[d]) - ranks[d]:
                mal_dim = True
        if mal_dim:
            agg_gen["errores_dim"] += 1
            if len(agg_gen["ejemplos_error"]) < 12:
                agg_gen["ejemplos_error"].append(
                    ["dims_gen", int(p), int(q), list(dims_gen)]
                )
        if not anula_xy_ok:
            agg_gen["errores_contencion"] += 1

        # H_DEPENDENCIA_GRADO_5
        agg_cb["puntos"] += 1
        if ranks[5] != 15:
            agg_cb["errores_rango5"] += 1
            if len(agg_cb["ejemplos_error"]) < 12:
                agg_cb["ejemplos_error"].append(
                    ["rango5", int(p), int(q), int(ranks[5])]
                )
        w = _pesos_cb(reps, orb2, p, q)
        if not any(w):
            agg_cb["errores_vector_nulo"] += 1
            if len(agg_cb["ejemplos_error"]) < 12:
                agg_cb["ejemplos_error"].append(
                    ["vector_nulo", int(p), int(q)]
                )
        viol = 0
        for a, b, c in MONS[5]:
            agg_cb["monomiales_5"] += 1
            s = 0
            for i in range(16):
                u = reps[i]
                s += w[i] * (u[0] ** a) * (u[1] ** b) * (u[2] ** c)
            if s != 0:
                viol += 1
        agg_cb["errores_ortogonalidad"] += int(viol)
        if viol:
            if len(agg_cb["ejemplos_error"]) < 12:
                agg_cb["ejemplos_error"].append(
                    ["ortogonalidad", int(p), int(q), int(viol)]
                )

        # H_REPRESENTACION_TD
        _evaluar_representacion(p, q, qx, qy, td_accion, agg_rep)

    cond_muestra = {
        "S31_284": bool(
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
        "S31_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S31_disjunta_previa_2310": bool(
            len(previa_2310) == PREVIA_2310_ESPERADA
            and len(previa_2050) == PREVIA_2050_ESPERADA
            and len(previa_1766) == PREVIA_1766_ESPERADA
            and len(S30) == S30_ESPERADO
            and len(S_set & previa_2310) == 0
            and len(S_set & previa_2050) == 0
            and len(S_set & previa_1766) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
            and len(S_set & S28) == 0
            and len(S_set & S29) == 0
            and len(S_set & S30) == 0
        ),
        "S31_disjunta_explorados_31": bool(
            len(S_set & EXPLORADOS_31) == 0
        ),
    }

    # H_FUNCION_HILBERT
    cond_hil = dict(cond_muestra)
    cond_hil.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "rangos_exactos_d0_d8": bool(
                agg_hil["errores_ranks"] == 0
                and agg_hil["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_hil["ranks_por_grado"][d]
                    == Counter({RANGOS_ESPERADOS[d]: N_PUNTOS_ESPERADO})
                    for d in range(9)
                )
            ),
        }
    )
    veredicto_hil = (
        "H_FUNCION_HILBERT_31_VERIFICADA"
        if all(cond_hil.values())
        else "H_FUNCION_HILBERT_31_REFUTADA"
    )

    # H_CUARTICAS
    cond_cuar = dict(cond_muestra)
    cond_cuar.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "relacion_identica_y_anulacion_en_X": bool(
                agg_cuar["errores_relacion"] == 0
                and agg_cuar["errores_anulacion"] == 0
                and agg_cuar["puntos"] == N_PUNTOS_ESPERADO
                and agg_cuar["evaluaciones_cuarticas"]
                == 3 * 16 * N_PUNTOS_ESPERADO
            ),
            "Qx_Qy_independientes_y_dim_I4_2": bool(
                agg_cuar["errores_independencia"] == 0
                and agg_cuar["errores_dim_I4"] == 0
                and agg_cuar["puntos"] == N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_cuar = (
        "H_CUARTICAS_31_VERIFICADA"
        if all(cond_cuar.values())
        else "H_CUARTICAS_31_REFUTADA"
    )

    # H_GENERACION
    cond_gen = dict(cond_muestra)
    cond_gen.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "Qx_Qy_anulan_en_X": bool(
                agg_gen["errores_contencion"] == 0
                and agg_gen["puntos"] == N_PUNTOS_ESPERADO
            ),
            "dimensiones_generadas_exactas_d4_d8": bool(
                agg_gen["errores_dim"] == 0
                and agg_gen["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg_gen["dims_global"][d]
                    == Counter({DIMS_GEN_ESPERADAS[d]: N_PUNTOS_ESPERADO})
                    for d in range(4, 9)
                )
            ),
        }
    )
    veredicto_gen = (
        "H_GENERACION_31_VERIFICADA"
        if all(cond_gen.values())
        else "H_GENERACION_31_REFUTADA"
    )

    # H_DEPENDENCIA_GRADO_5
    cond_cb = dict(cond_muestra)
    cond_cb.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "rango_5_15_relacion_unidimensional": bool(
                agg_cb["errores_rango5"] == 0
                and agg_cb["puntos"] == N_PUNTOS_ESPERADO
            ),
            "vector_explicito_no_nulo_y_ortogonal_grado_5": bool(
                agg_cb["errores_vector_nulo"] == 0
                and agg_cb["errores_ortogonalidad"] == 0
                and agg_cb["monomiales_5"]
                == 21 * N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_cb = (
        "H_DEPENDENCIA_GRADO_5_31_VERIFICADA"
        if all(cond_cb.values())
        else "H_DEPENDENCIA_GRADO_5_31_REFUTADA"
    )

    # H_REPRESENTACION_TD
    exp_conteo_global = Counter()
    exp_traza_global = Counter()
    exp_det_global = Counter()
    exp_ident_global = Counter()
    for prof, exp in REP_TABLA.items():
        n = int(exp["count"]) * N_PUNTOS_ESPERADO
        exp_conteo_global[prof] += n
        exp_traza_global[(prof, exp["trace"])] += n
        exp_det_global[(prof, exp["det"])] += n
        exp_ident_global[(prof, bool(exp["ident"]))] += n
    cond_rep = dict(cond_muestra)
    cond_rep.update(
        {
            "clases_base_16": bool(errores_base == 0),
            "I4_estable_bajo_Td": bool(
                agg_rep["errores_estabilidad"] == 0
                and agg_rep["puntos"] == N_PUNTOS_ESPERADO
            ),
            "imagen_de_rho_de_tamano_6": bool(
                agg_rep["errores_imagen"] == 0
                and agg_rep["matrices_distintas_hist"]
                == Counter({6: N_PUNTOS_ESPERADO})
            ),
            "tabla_perfil_traza_det_kernel_V4": bool(
                agg_rep["errores_tabla"] == 0
                and agg_rep["puntos"] == N_PUNTOS_ESPERADO
                and agg_rep["conteo_perfil_global"] == exp_conteo_global
                and agg_rep["traza_perfil_global"] == exp_traza_global
                and agg_rep["det_perfil_global"] == exp_det_global
                and agg_rep["ident_perfil_global"] == exp_ident_global
            ),
        }
    )
    veredicto_rep = (
        "H_REPRESENTACION_TD_31_VERIFICADA"
        if all(cond_rep.values())
        else "H_REPRESENTACION_TD_31_REFUTADA"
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
        for d in range(9)
    }
    ranks_esperados_json = {
        str(d): int(r) for d, r in sorted(RANGOS_ESPERADOS.items())
    }
    dims_gen_json = {
        str(d): {
            str(int(k)): int(v)
            for k, v in sorted(agg_gen["dims_global"][d].items())
        }
        for d in range(4, 9)
    }
    dims_gen_esperadas_json = {
        str(d): int(v) for d, v in sorted(DIMS_GEN_ESPERADAS.items())
    }
    rep_tabla_json = [
        {
            "perfil": _perfil_str(prof),
            "count": int(exp["count"]),
            "trace": _frac_str(exp["trace"]),
            "det": _frac_str(exp["det"]),
            "ident": bool(exp["ident"]),
        }
        for prof, exp in sorted(
            REP_TABLA.items(),
            key=lambda kv: _perfil_str(kv[0]),
        )
    ]
    rep_conteo_obs = {
        _perfil_str(prof): int(v)
        for prof, v in sorted(
            agg_rep["conteo_perfil_global"].items(),
            key=lambda kv: _perfil_str(kv[0]),
        )
    }
    rep_traza_obs = {}
    for (prof, tr), v in sorted(
        agg_rep["traza_perfil_global"].items(),
        key=lambda kv: (_perfil_str(kv[0][0]), _frac_str(kv[0][1])),
    ):
        pstr = _perfil_str(prof)
        rep_traza_obs.setdefault(pstr, {})[_frac_str(tr)] = int(v)
    rep_det_obs = {}
    for (prof, det), v in sorted(
        agg_rep["det_perfil_global"].items(),
        key=lambda kv: (_perfil_str(kv[0][0]), _frac_str(kv[0][1])),
    ):
        pstr = _perfil_str(prof)
        rep_det_obs.setdefault(pstr, {})[_frac_str(det)] = int(v)
    rep_ident_obs = {}
    for (prof, ident), v in sorted(
        agg_rep["ident_perfil_global"].items(),
        key=lambda kv: (_perfil_str(kv[0][0]), bool(kv[0][1])),
    ):
        pstr = _perfil_str(prof)
        rep_ident_obs.setdefault(pstr, {})[
            "true" if ident else "false"
        ] = int(v)
    rep_esperado_global = {
        "conteo": {
            _perfil_str(prof): int(v)
            for prof, v in sorted(
                exp_conteo_global.items(),
                key=lambda kv: _perfil_str(kv[0]),
            )
        },
        "traza": {},
        "det": {},
        "ident": {},
    }
    for (prof, tr), v in exp_traza_global.items():
        rep_esperado_global["traza"].setdefault(
            _perfil_str(prof), {}
        )[_frac_str(tr)] = int(v)
    for (prof, det), v in exp_det_global.items():
        rep_esperado_global["det"].setdefault(
            _perfil_str(prof), {}
        )[_frac_str(det)] = int(v)
    for (prof, ident), v in exp_ident_global.items():
        rep_esperado_global["ident"].setdefault(
            _perfil_str(prof), {}
        )["true" if ident else "false"] = int(v)

    salida = {
        "probe": "probe_conexiones31_z12",
        "motor": {
            "importado": "probe_conexiones30_z12.py",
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
                "P31 importa P30 (que importa P29, P28, P27 y P26, y "
                "este solo importa comun.py); no importa "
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
            "S_interseccion_previa_2310": int(len(S_set & previa_2310)),
            "S_interseccion_previa_2050": int(len(S_set & previa_2050)),
            "S_interseccion_previa_1766": int(len(S_set & previa_1766)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
            "S_interseccion_S27": int(len(S_set & S27)),
            "S_interseccion_S28": int(len(S_set & S28)),
            "S_interseccion_S29": int(len(S_set & S29)),
            "S_interseccion_S30": int(len(S_set & S30)),
            "S_interseccion_explorados_31": int(
                len(S_set & EXPLORADOS_31)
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
                "1<=q<=10, 205<=|p|<=215, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
            "explorados_31": [
                [int(p), int(q)] for p, q in sorted(EXPLORADOS_31)
            ],
        },
        "definiciones": {
            "H_FUNCION_HILBERT_31": (
                "Rangos de evaluacion de los 16 puntos de X en P^2 para "
                "monomios de grados 0..8: 1,3,6,10,13,15,16,16,16; "
                "dim I_d = 0,0,0,0,2,6,12,20,29."
            ),
            "H_CUARTICAS_31": (
                "Cuartas Q_x=(y^2-z^2)D_x, Q_y=(x^2-z^2)D_y, "
                "Q_z=(x^2-y^2)D_z con D_i las diagonales de P30: "
                "Q_x-Q_y+Q_z=0 identicamente, las tres se anulan en X, "
                "Q_x,Q_y son independientes y dim I_4=2."
            ),
            "H_GENERACION_31": (
                "Para d=4..8, los multiplos de Q_x,Q_y de grado d generan "
                "I_d, con dimensiones 2,6,12,20,29; igualdad verificada "
                "solo hasta grado 8."
            ),
            "H_DEPENDENCIA_GRADO_5_31": (
                "r_5=15 y la unica relacion lineal entre las 16 "
                "evaluaciones en grado 5 esta generada por w_u=sigma(u) "
                "en o1 y w_u=-|p|q^2(p^2+2q^2)sigma(u) en o2, con "
                "sigma(u)=signo(xyz) en representantes canonicos."
            ),
            "H_REPRESENTACION_TD_31": (
                "Td actua sobre I_4=span(Q_x,Q_y) por la representacion "
                "irreducible bidimensional de S4 (particion (2,2)), con "
                "imagen de tamano 6, nucleo V4 (identidad y los 3 "
                "elementos de perfil (2,2)), y tabla exacta de traza, "
                "determinante e identidad por perfil de ciclo en o2."
            ),
        },
        "h_funcion_hilbert_31": {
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
        "h_cuarticas_31": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_cuar.items())
            },
            "veredicto": veredicto_cuar,
            "agregado": {
                "puntos": int(agg_cuar["puntos"]),
                "evaluaciones_cuarticas": int(
                    agg_cuar["evaluaciones_cuarticas"]
                ),
                "errores_relacion": int(agg_cuar["errores_relacion"]),
                "errores_anulacion": int(agg_cuar["errores_anulacion"]),
                "errores_independencia": int(
                    agg_cuar["errores_independencia"]
                ),
                "errores_dim_I4": int(agg_cuar["errores_dim_I4"]),
                "ejemplos_error": agg_cuar["ejemplos_error"],
            },
        },
        "h_generacion_31": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_gen.items())
            },
            "veredicto": veredicto_gen,
            "agregado": {
                "puntos": int(agg_gen["puntos"]),
                "dims_global": dims_gen_json,
                "dims_esperadas": dims_gen_esperadas_json,
                "errores_dim": int(agg_gen["errores_dim"]),
                "errores_contencion": int(agg_gen["errores_contencion"]),
                "ejemplos_error": agg_gen["ejemplos_error"],
            },
        },
        "h_dependencia_grado_5_31": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_cb.items())
            },
            "veredicto": veredicto_cb,
            "agregado": {
                "puntos": int(agg_cb["puntos"]),
                "monomiales_5": int(agg_cb["monomiales_5"]),
                "errores_rango5": int(agg_cb["errores_rango5"]),
                "errores_vector_nulo": int(agg_cb["errores_vector_nulo"]),
                "errores_ortogonalidad": int(
                    agg_cb["errores_ortogonalidad"]
                ),
                "ejemplos_error": agg_cb["ejemplos_error"],
            },
        },
        "h_representacion_td_31": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_rep.items())
            },
            "veredicto": veredicto_rep,
            "agregado": {
                "puntos": int(agg_rep["puntos"]),
                "errores_estabilidad": int(
                    agg_rep["errores_estabilidad"]
                ),
                "errores_imagen": int(agg_rep["errores_imagen"]),
                "errores_tabla": int(agg_rep["errores_tabla"]),
                "matrices_distintas_hist": {
                    str(int(k)): int(v)
                    for k, v in sorted(
                        agg_rep["matrices_distintas_hist"].items()
                    )
                },
                "tabla_esperada_por_punto": rep_tabla_json,
                "conteo_perfil_global_observado": rep_conteo_obs,
                "traza_perfil_global_observada": rep_traza_obs,
                "det_perfil_global_observada": rep_det_obs,
                "ident_perfil_global_observada": rep_ident_obs,
                "global_esperado": rep_esperado_global,
                "ejemplos_error": agg_rep["ejemplos_error"],
            },
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_FUNCION_HILBERT_31: sobre S31, los 16 puntos de "
                    "X=V(a) tienen rangos de evaluacion "
                    "1,3,6,10,13,15,16,16,16 en grados 0..8."
                ),
                (
                    "H_CUARTICAS_31: sobre S31, las cuartas explicitas "
                    "Q_x,Q_y,Q_z cumplen Q_x-Q_y+Q_z=0, se anulan en X, "
                    "Q_x,Q_y son independientes y dim I_4=2."
                ),
                (
                    "H_GENERACION_31: sobre S31, los multiplos de Q_x,Q_y "
                    "de grado d=4..8 generan I_d con dimensiones "
                    "2,6,12,20,29."
                ),
                (
                    "H_DEPENDENCIA_GRADO_5_31: sobre S31, la unica "
                    "relacion lineal entre las evaluaciones en grado 5 "
                    "tiene pesos explicitos sigma(u) en o1 y "
                    "-|p|q^2(p^2+2q^2)sigma(u) en o2."
                ),
                (
                    "H_REPRESENTACION_TD_31: sobre S31, Td actua sobre "
                    "I_4 como la representacion 2D irreducible de S4 "
                    "con nucleo V4, imagen de tamano 6 y tabla exacta "
                    "de traza y determinante por perfil de ciclo en o2."
                ),
            ],
            "lectura": (
                "La lectura abre el nivel de las formas homogeneas y de "
                "la funcion de Hilbert de X=V(a) en P^2: identifica el "
                "espacio I_4, su generacion en grados bajos, la unica "
                "relacion de grado 5 entre los 16 puntos y la accion de "
                "Td sobre I_4. Las leyes se confirman o refutan "
                "exclusivamente sobre S31; no se extrapola a valores "
                "excepcionales pequenos, no se afirma que la igualdad "
                "de ideales valga en grados mayores que 8, no se "
                "identifica X con otra geometria y no se publica nada."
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
                "S31: R=142, R^R=142, S=284, disjunta de la cadena "
                "previa 2310 (previa1766+S26+S27+S28+S29+S30) y de los "
                "puntos explorados (incluido 199/1)."
            ),
            "H_FUNCION_HILBERT_31: " + veredicto_hil + ".",
            "H_CUARTICAS_31: " + veredicto_cuar + ".",
            "H_GENERACION_31: " + veredicto_gen + ".",
            "H_DEPENDENCIA_GRADO_5_31: " + veredicto_cb + ".",
            "H_REPRESENTACION_TD_31: " + veredicto_rep + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones31_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_FUNCION_HILBERT_31:", veredicto_hil)
    print("H_CUARTICAS_31:", veredicto_cuar)
    print("H_GENERACION_31:", veredicto_gen)
    print("H_DEPENDENCIA_GRADO_5_31:", veredicto_cb)
    print("H_REPRESENTACION_TD_31:", veredicto_rep)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
