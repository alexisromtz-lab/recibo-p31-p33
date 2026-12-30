#!/usr/bin/env python3
"""
probe_conexiones33_z12.py — trigesimo tercer probe de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO SOBRE MUESTRA FRESCA S33; NO ES REPLICA
DE CONTROL. Incluye una extension simbolica pre-registrada sobre el lugar
excepcional de parametros (H_LUGAR_EXCEPCIONAL_33).

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probes ni recibos anteriores (P26..P32,
exploracion_caracter_w_32). Solo escribe
resultados/probe_conexiones33_z12.json.

Motor: se importa probe_conexiones32_z12 (SHA-256 documentado y verificado
contra el valor congelado), que importa probe_conexiones31_z12 y este la
cadena P30, P29, P28, P27, P26 y comun.py (todos verificados aqui contra
sus SHA-256 congelados). Se verifica tambien el SHA-256 de la exploracion
no confirmatoria exploracion_caracter_w_32.py y de su recibo.

PRE-REGISTRO (fijado antes de medir propiedades de S33; tambien en el JSON):

  [Motivacion y estatus]
  P32 verifico sobre S32 (260 puntos) la funcion de Hilbert en grados 0..11,
  la resolucion de Koszul exacta hasta grado 11, la representacion de Td en
  grados 6..10 y la equivarianza de los pesos w de grado 5. La exploracion
  posterior en solo lectura sobre S32 ya medida (exploracion_caracter_w_32;
  SHA-256 del script f0148f8d6f4e550ba6df1e6b041383c41eb84909725e363fd7de5aa611b40712
  y del recibo c785254621b872dcd642222eb6bc30e6e99fb1e72bb1de1f81980f5195d9487d)
  fijo, de forma NO confirmatoria, que bajo la accion firmada natural de
  grado 5, (g.v)_i = lambda_i^5 v_{pidx_g(i)}, el vector w es invariante
  (caracter trivial) en los 260 puntos de S32, que el caracter signo (signo
  de la accion sobre o2 via S3 en las 3 parejas 2+2, igual a det(g)) queda
  ausente, y que en R_5 = S_5/I_5 el trivial aparece con multiplicidad 1 y
  el signo con multiplicidad 0 (en Q^16 el trivial tiene multiplicidad 2).
  Esa exploracion no se usa como confirmacion: la confirmacion se hace
  exclusivamente sobre la muestra fresca S33, no medida antes de fijar este
  pre-registro.
  La extension simbolica H_LUGAR_EXCEPCIONAL_33 es un calculo algebraico
  pre-registrado sobre P^1 de parametros; no depende de S33 ni se presenta
  como medicion de muestra fresca.

  [Muestra fresca S33]
    R = { p/q : 31 <= q <= 40, 264 <= |p| <= 274, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde a=p/q -> a^R=q/p
  normalizado con denominador positivo. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 130, |R^R| = 130, R interseccion R^R = vacio, |S| = 260;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 92, denominador_par = 92,
               ambos_impares = 76;
    signos: S+ = 130, S- = 130;
    conjuntos de denominadores y de |p|: 21 valores distintos cada uno,
      minimo 31, maximo 274.
  Prediccion de frescura: S33 es disjunta de la cadena cerrada previa a
  P32 (previa_2594), de S32 (260 puntos), de la union previa_2854 =
  previa_2594 + S32, de EXPLORADOS_31 y de EXPLORADOS_POST_31 = {205/1}.
  La exploracion no consulto puntos nuevos: solo S32 y 205/1.

  [Definiciones proyectivas y de formas]
  Para a=p/q en S33 se toman los mismos 16 representantes enteros primitivos
  de X=V(a) en P^2 que en P31/P32 (gcd=1, primer componente no nulo
  positivo), con
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  Td es el grupo de 24 matrices monomiales que preservan el tetraedro
  T={(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}; actua fielmente sobre T y es
  isomorfo a S4. Para g en Td y u_i representante canonico se escribe
    g.u_i = lambda_i u_j,  lambda_i en {+1,-1}, j=pidx_g(i).
  Sean A=p^2+q^2, B=q^2 y
    D_x = A x^2 - B(y^2+z^2),
    D_y = A y^2 - B(x^2+z^2),
    Q_x = (y^2-z^2) D_x,
    Q_y = (x^2-z^2) D_y.
  Sea sigma(u)=+1 si xyz>0 y sigma(u)=-1 si xyz<0; sea
  M(a)=|p| q^2 (p^2+2q^2), y sea w en Q^16 dado por
    w_u = sigma(u)            si u en o1,
    w_u = -M(a) sigma(u)      si u en o2.
  Para d>=0, S_d es el espacio de formas homogeneas de grado d, E_d la
  matriz de evaluacion 16 x dim(S_d), r_d su rango sobre Q, I_d su nucleo y
  R_d = S_d/I_d.

  [H_SATURACION_BEZOUT_33]
  Para todo a=p/q de S33:
    (B0) Q_x = (y^2-z^2)D_x y Q_y = (x^2-z^2)D_y exactamente en
         Z[x,y,z], y gcd(Q_x,Q_y)=1 en Q[x,y,z], certificado por:
           D_x y D_y cuadricas ternarias de rango 3 (A!=0 y B!=0),
           D_x y D_y no proporcionales (A+B!=0),
           D_x(y=+-z)=A x^2-2B z^2 y D_y(x=+-z)=A y^2-2B z^2 no nulos,
           D_x(x=+-z)=(A-B)z^2-B y^2 y D_y(y=+-z)=(A-B)z^2-B x^2 no nulos,
           y las formas lineales y-z, y+z, x-z, x+z son dos a dos no
           asociadas. (Las cuadricas de rango 3 son irreducibles sobre C;
           con las no-divisibilidades anteriores no hay factor comun.)
    (B1) X=V(a) consta de exactamente 16 representantes distintos en P^2:
         |o1|=12, |o2|=4, o1 interseccion o2 = vacio.
    (B2) Q_x y Q_y se anulan en los 16 puntos de X.
    (B3) Para d=12,13,14 el rango de evaluacion es r_d=16 y
         dim(I_d)=binom(d+2,2)-16 son exactamente 75, 89, 104
         (binom(14,2)=91, binom(15,2)=105, binom(16,2)=120).
  Por (B0)-(B2), en P^2 dos cuartas sin componente comun se cortan en
  4*4=16 puntos contados con multiplicidad (Bezout); como X ya aporta 16
  puntos distintos comunes a Q_x,Q_y, todos tienen multiplicidad 1 y no
  hay otros. Por tanto (Q_x,Q_y) es una sucesion regular, S/(Q_x,Q_y) es
  Cohen-Macaulay de dimension 1 y el ideal (Q_x,Q_y) es saturado; (B3)
  verifica en grados 12..14 la consecuencia Hilbert esperada. Esto
  convierte la universalidad sobre D en un enunciado exacto por Bezout,
  con las cautelas de (H_LUGAR_EXCEPCIONAL_33) sobre la frontera.
  Criterio: H_SATURACION_BEZOUT_33 es VERIFICADA solo si (B0)-(B3) se
  cumplen para todos los 260 puntos de S33 con 0 errores.

  [H_CARACTER_W_33]
  Para todo a=p/q de S33:
    (W0) w_u != 0 para los 16 puntos; w es ortogonal a las 21 evaluaciones
         monomiales de grado 5; r_5=15. Luego w genera el espacio
         unidimensional de relaciones de grado 5 (multiplicidad 1).
    (W1) Para todo g en Td, todo i en 0..15 y j=pidx_g(i):
           w_{u_j} = lambda_i w_{u_i}
         (equivarianza; 24*16 comprobaciones por punto).
    (W2) Bajo la accion firmada de grado 5, (g*v)_i=lambda_i v_{pidx_g(i)},
         se cumple g*w=w para todo g en Td: el caracter de la linea span(w)
         es el trivial.
    (W3) En la representacion fiel R_5 (dim 15), identificada con la
         imagen de evaluacion E_5, la traza de g es tr_R5(g)=tr_Q16(g)-1,
         con la tabla exacta por perfil de ciclo de g en o2:
           perfil        nº elementos   traza_Q16   traza_R5
           (1,1,1,1)          1             16          15
           (2,2)              3              0          -1
           (1,1,2)            6              4           3
           (4,)               6              0          -1
           (1,3)              8              1           0
         y las multiplicidades de los caracteres trivial y signo son
           en R_5:  trivial 1, signo 0;
           en Q^16: trivial 2, signo 0.
         (El caracter signo es sign(pi_g) en S4; su media ponderada con
         tr_R5 es 0, como se verifica exactamente dividiendo por 24.)
  Criterio: H_CARACTER_W_33 es VERIFICADA solo si (W0)-(W3) se cumplen
  para todos los 260 puntos de S33 con 0 errores.

  [H_UNIFORMIDAD_RANGO_MAYOR_33]
  Para todo a=p/q de S33:
    (U0) Los rangos de evaluacion r_d para d=0..11 son exactamente
           1,3,6,10,13,15,16,16,16,16,16,16
         y dim(I_d)=binom(d+2,2)-r_d para d=0..14 es exactamente
           0,0,0,0,2,6,12,20,29,39,50,62,75,89,104.
    (U1) Para d=8,9,10,11, con Phi_d(A,B)=A Q_x+B Q_y:
           Phi_d(C Q_y,-C Q_x)=0 para todo monomio C de grado d-8
           (20 comprobaciones por punto; 5200 en S33),
         y rk(Phi_d) es exactamente 29,39,50,62. Como el nucleo de Koszul
         tiene dimension dim S_{d-8}, el complejo de Koszul es exacto en
         d=8..11; la resolucion libre minima es
           0 -> S(-8) -> S(-4)^2 -> S -> R -> 0
         con tabla de Betti (1, 2, 1) en grados 0, 4, 8 y serie de Hilbert
         (1+2t+3t^2+4t^3+3t^4+2t^5+t^6)/(1-t).
    (U2) Para d=6..10, R_d=Q^16 con accion de Td por permutacion con
         signos (g.v)_i=(lambda_i)^d v_{pidx_g(i)}; la traza y el
         determinante de R_d dependen solo del perfil de g en o2 con
           perfil      nº   traza(R_d)   det(R_d)
           (1,1,1,1)    1       16           1
           (2,2)        3        0           1
           (1,1,2)      6        4           1
           (4,)         6        0           1
           (1,3)        8        1           1
         constante en d=6..10, distribucion global de trazas
         {16:1, 4:6, 1:8, 0:9}; y tr(I_d)=tr(S_d)-tr(R_d) coincide con la
         tabla por perfil de P32:
           perfil        d=6  d=7  d=8  d=9  d=10
           (1,1,1,1)      12   20   29   39    50
           (2,2)           4   -4    5   -5     6
           (1,1,2)         0    0    1    1     2
           (4,)            0    0    1   -1     0
           (1,3)           0   -1   -1    0    -1
         derivada de I_d ~ U tensor S_{d-4} - det(U) tensor S_{d-8}
         (d>=8) e I_d ~ U tensor S_{d-4} (d=6,7), con U la representacion
         bidimensional irreducible de S4 de P31.
  Criterio: H_UNIFORMIDAD_RANGO_MAYOR_33 es VERIFICADA solo si (U0)-(U2)
  se cumplen para todos los 260 puntos de S33 con 0 errores.

  [H_RECIPROCIDAD_33]
  Para todo a en S33:
    (R0) a^R esta en S33, a -> a^R es involucion sin puntos fijos en D,
         y S33 se reparte en 130 pares {a,a^R}.
    (R1) La signatura estructural de a coincide exactamente con la de a^R:
         rangos r_d (d=0..14), dimensiones dim I_d, rangos de Phi_d
         (d=8..11), certificado gcd, cardinal de X, multiplicidades de
         caracter de w (1,0) y tabla de trazas de R_5.
  Criterio: H_RECIPROCIDAD_33 es VERIFICADA solo si (R0)-(R1) se cumplen
  con 0 discrepancias en los 130 pares.

  [H_LUGAR_EXCEPCIONAL_33] (extension simbolica pre-registrada)
  En P^1 con coordenadas homogeneas [p:q] y a=p/q:
    (E0) Identidades simbolicas en Z[p,q,x,y,z]:
           Q_x = (y^2-z^2)(A x^2 - B(y^2+z^2))
               = A x^2 y^2 - A x^2 z^2 - B y^4 + B z^4,
           Q_y = (x^2-z^2)(A y^2 - B(x^2+z^2))
               = A x^2 y^2 - B x^4 - A y^2 z^2 + B z^4.
    (E1) Para todo [p:q] en P^1 se cumple gcd(Q_x,Q_y)=1 en Q[x,y,z].
         Certificado para q!=0: A=p^2+q^2!=0, B=q^2!=0,
         A+B=p^2+2q^2!=0, A-B=p^2, y las restricciones
           D_x(x=+-z)=p^2 z^2 - q^2 y^2,
           D_x(y=+-z)=(p^2+q^2)x^2 - 2q^2 z^2,
           D_y(y=+-z)=p^2 z^2 - q^2 x^2,
           D_y(x=+-z)=(p^2+q^2)y^2 - 2q^2 z^2
         son no nulas (para q!=0 y p=0 la primera es -q^2 y^2 !=0, etc.).
         En q=0 (a=infinito), Q_x=x^2(y^2-z^2) y Q_y=y^2(x^2-z^2);
         evaluando en puntos testigos se certifica que x no divide Q_y,
         y no divide Q_x, y+-z no dividen Q_y y x+-z no dividen Q_x, luego
         gcd=1. Por tanto el lugar excepcional de gcd(Q_x,Q_y) es vacio.
    (E2) La condicion de 16 puntos distintos en o1 union o2 para a=p/q es
         exactamente p*q*(p^2-q^2) != 0, es decir a en D=P^1\\{0,1,-1,inf}.
         El polinomio excepcional es p*q*(p-q)*(p+q)=p^3 q - p q^3, de
         grado 4, con raices proyectivas exactamente
           a=0 ([0:1]), a=1 ([1:1]), a=-1 ([-1:1]), a=infinito ([1:0]).
         Cuentas exactas en la frontera (o2 se toma como el limite
         tetraedrico T={[1:+-1:+-1]}, |T|=4):
           a       |o1|  |o2|  |o1 int o2|  |o1 union o2|
           0         6     4        0            10
           1         4     4        4             4
          -1         4     4        4             4
           infinito  3     4        0             7
         (En a=1 y a=-1, o1=o2=T; en a=0 y a=infinito son disjuntos con
         los cardinales indicados.) No se afirma nada sobre la particion de
         multiplicidades de interseccion en la frontera; solo que gcd=1
         alli y que la condicion de 16 puntos distintos falla exactamente
         en esos cuatro parametros.
  Criterio: H_LUGAR_EXCEPCIONAL_33 es VERIFICADA solo si (E0)-(E2) se
  certifican exactamente y las cuentas de frontera coinciden con la tabla.

  [Criterio de veredicto]
  Cada hipotesis de S33 es VERIFICADA solo si todas sus condiciones se
  cumplen con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_SATURACION_BEZOUT_33_VERIFICADA / _REFUTADA
    H_CARACTER_W_33_VERIFICADA / _REFUTADA
    H_UNIFORMIDAD_RANGO_MAYOR_33_VERIFICADA / _REFUTADA
    H_RECIPROCIDAD_33_VERIFICADA / _REFUTADA
    H_LUGAR_EXCEPCIONAL_33_VERIFICADA / _REFUTADA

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
OUT = os.path.join(ROOT, "resultados", "probe_conexiones33_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones32_z12 as P32
import probe_conexiones31_z12 as P31
import probe_conexiones28_z12 as P28

P32_SHA_ESPERADO = (
    "65c0f4617fbbf7c0ae2cd75c817bec6606a4df1f3c74644c006cd89fe99f312b"
)
P32_RECIBO_SHA_ESPERADO = (
    "be4caa9e5b2fca34c9ce72c32222f35b3b5dbaefebf64aaed203a74d7c38955d"
)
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
EXPLORACION_SHA_ESPERADO = (
    "f0148f8d6f4e550ba6df1e6b041383c41eb84909725e363fd7de5aa611b40712"
)
EXPLORACION_RECIBO_SHA_ESPERADO = (
    "c785254621b872dcd642222eb6bc30e6e99fb1e72bb1de1f81980f5195d9487d"
)

M = P32.M
Q = P32.Q
P = P32.P

PRIMO_MOD = 1000000007

N_PUNTOS_ESPERADO = 260
R_ESPERADO = 130
R_RECIP_ESPERADO = 130
PARIDADES_ESPERADAS = {
    "numerador_par": 92,
    "denominador_par": 92,
    "ambos_impares": 76,
}
SIGNOS_ESPERADOS = {"+": 130, "-": 130}
DENOM_CONJUNTO_COUNT = 21
DENOM_MIN = 31
DENOM_MAX = 274
NUMABS_CONJUNTO_COUNT = 21
NUMABS_MIN = 31
NUMABS_MAX = 274
PREVIA_2594_ESPERADA = 2594
S32_ESPERADO = 260
PREVIA_2854_ESPERADA = 2854

Q_MIN, Q_MAX = 31, 40
P_MIN, P_MAX = 264, 274

MAX_GRADO = 14


def _binom(d):
    return (d + 1) * (d + 2) // 2


RANGOS_ESPERADOS = {
    0: 1,
    1: 3,
    2: 6,
    3: 10,
    4: 13,
    5: 15,
}
for _d in range(6, MAX_GRADO + 1):
    RANGOS_ESPERADOS[_d] = 16
DIMS_I_ESPERADAS = {
    d: _binom(d) - RANGOS_ESPERADOS[d]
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
    12: 75,
    13: 89,
    14: 104,
}
if DIMS_I_ESPERADAS != DIMS_I_ESPERADAS_ESPERADAS:
    raise AssertionError("tabla de dimensiones I_d inconsistente")

RANKS_MAPA_ESPERADOS = {8: 29, 9: 39, 10: 50, 11: 62}
GRADOS_KOSZUL = (8, 9, 10, 11)
KOSZUL_CHECKS_POR_PUNTO = sum(len(P32.MONS[d - 8]) for d in GRADOS_KOSZUL)
if KOSZUL_CHECKS_POR_PUNTO != 20:
    raise AssertionError("checks Koszul inesperados")

GRADOS_REP = (6, 7, 8, 9, 10)
REP_R_TABLA = P32.REP_R_TABLA

PROFILES = ((1, 1, 1, 1), (2, 2), (1, 1, 2), (4,), (1, 3))
COUNT_TD = {
    (1, 1, 1, 1): 1,
    (2, 2): 3,
    (1, 1, 2): 6,
    (4,): 6,
    (1, 3): 8,
}
TRAZA_R5_TABLA = {
    (1, 1, 1, 1): 15,
    (2, 2): -1,
    (1, 1, 2): 3,
    (4,): -1,
    (1, 3): 0,
}
TRAZA_Q16_TABLA = {
    prof: TRAZA_R5_TABLA[prof] + 1 for prof in PROFILES
}
if sum(COUNT_TD.values()) != 24:
    raise AssertionError("conteo de perfiles Td inesperado")


def _sha256_archivo(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 16)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Muestra fresca S33 y cadena previa
# ---------------------------------------------------------------------------
def _construir_muestra_33():
    R_set = set()
    for q in range(Q_MIN, Q_MAX + 1):
        for p in list(range(-P_MAX, -P_MIN + 1)) + list(
            range(P_MIN, P_MAX + 1)
        ):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R33 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R33 y R33^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S33")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S33 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S33 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S33 fuera de D")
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


def _construir_previa_2854():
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
    ) = P32._construir_previa_2594()
    if len(previa_2594) != PREVIA_2594_ESPERADA:
        raise AssertionError("previa 2594 inesperada")
    _m32, _R32, _R32r, S32 = P32._construir_muestra_32()
    if len(S32) != S32_ESPERADO:
        raise AssertionError("S32 inesperado")
    if previa_2594 & S32:
        raise AssertionError("previa 2594 y S32 no disjuntas")
    union = previa_2594 | S32
    if len(union) != PREVIA_2854_ESPERADA:
        raise AssertionError("union previa 2854 inesperada")
    return (
        union,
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
        S32,
    )


# ---------------------------------------------------------------------------
# Rangos exactos: Bareiss para matrices pequenas; certificado modular exacto
# ---------------------------------------------------------------------------
def _rango_mod(rows, mod=PRIMO_MOD):
    A = [[int(x) % mod for x in r] for r in rows]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    if n == 0:
        return 0
    r = 0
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
        inv = pow(A[r][c], mod - 2, mod)
        rowr = A[r]
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                rowi = A[i]
                coef = (f * inv) % mod
                for j in range(c, n):
                    rowi[j] = (rowi[j] - coef * rowr[j]) % mod
        r += 1
        if r == m:
            break
    return r


def _rango_certificado(rows, cota_superior, mod=PRIMO_MOD):
    """Devuelve (rango_exacto, meta).

    Si rank_Fp(rows) == cota_superior y se sabe que rank_Q(rows) <=
    cota_superior, entonces rank_Q(rows) == cota_superior exactamente:
    rank_Fp <= rank_Q y la cota superior cierra la desigualdad.
    Si no, se calcula el rango exacto por Bareiss (fallback).
    """
    r_mod = _rango_mod(rows, mod)
    if r_mod == cota_superior:
        return int(cota_superior), {
            "metodo": "modular",
            "primo": int(mod),
            "rank_mod": int(r_mod),
            "cota_superior": int(cota_superior),
            "fallback": False,
        }
    r_ex = M._rango_filas(rows)
    return int(r_ex), {
        "metodo": "bareiss",
        "primo": int(mod),
        "rank_mod": int(r_mod),
        "cota_superior": int(cota_superior),
        "fallback": True,
    }


def _matriz_evaluacion(reps, d):
    ms = P32._monomios(d)
    rows = []
    for x, y, z in reps:
        rows.append(
            [
                (x ** a) * (y ** b) * (z ** c)
                for a, b, c in ms
            ]
        )
    return rows


def _rangos_punto(reps):
    """Rangos r_d exactos d=0..14 con certificado modular donde procede."""
    ranks = []
    metas = {}
    fallbacks = 0
    for d in range(MAX_GRADO + 1):
        rows = _matriz_evaluacion(reps, d)
        if d <= 5:
            r = M._rango_filas(rows)
            meta = {
                "metodo": "bareiss",
                "primo": int(PRIMO_MOD),
                "rank_mod": None,
                "cota_superior": None,
                "fallback": False,
            }
        else:
            r, meta = _rango_certificado(rows, 16, PRIMO_MOD)
        if meta["fallback"]:
            fallbacks += 1
        ranks.append(int(r))
        metas[d] = meta
    return ranks, metas, fallbacks


# ---------------------------------------------------------------------------
# Certificado de gcd(Q_x,Q_y)=1 para a en D (y para q!=0 en general)
# ---------------------------------------------------------------------------
def _certificado_gcd(p, q):
    A = p * p + q * q
    B = q * q
    dx = {(2, 0, 0): A, (0, 2, 0): -B, (0, 0, 2): -B}
    dy = {(2, 0, 0): -B, (0, 2, 0): A, (0, 0, 2): -B}
    qx_esp = P31._mul_poly(
        {(0, 2, 0): 1, (0, 0, 2): -1}, dx
    )
    qy_esp = P31._mul_poly(
        {(2, 0, 0): 1, (0, 0, 2): -1}, dy
    )
    qx, qy, _qz = P31._cuarticas(p, q)
    return {
        "factorizacion": bool(qx == qx_esp and qy == qy_esp),
        "irreducibles_rango3": bool(A != 0 and B != 0),
        "no_proporcionales": bool(A + B != 0),
        "dx_yz_no_nulo": bool(A != 0 or B != 0),
        "dy_xz_no_nulo": bool(A != 0 or B != 0),
        "dx_xz_no_nulo": bool(A - B != 0 or B != 0),
        "dy_yz_no_nulo": bool(A - B != 0 or B != 0),
        "lineas_distintas": bool(_lineas_distintas()),
    }


def _lineas_distintas():
    lineas = (
        (0, 1, -1),  # y - z
        (0, 1, 1),   # y + z
        (1, 0, -1),  # x - z
        (1, 0, 1),   # x + z
    )
    for i in range(len(lineas)):
        for j in range(i + 1, len(lineas)):
            a = lineas[i]
            b = lineas[j]
            if (
                a[0] * b[1] - a[1] * b[0] == 0
                and a[0] * b[2] - a[2] * b[0] == 0
                and a[1] * b[2] - a[2] * b[1] == 0
            ):
                return False
    return True


def _cert_gcd_todo(d):
    return all(bool(v) for v in d.values())


# ---------------------------------------------------------------------------
# Polinomios simbolicos en Z[p,q] y Z[p,q][x,y,z] para H5
# ---------------------------------------------------------------------------
def _p2_add(a, b, signo=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + signo * c
    return {e: c for e, c in out.items() if c != 0}


def _p2_mul(a, b):
    out = {}
    for (i1, j1), c1 in a.items():
        for (i2, j2), c2 in b.items():
            e = (i1 + i2, j1 + j2)
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c != 0}


def _p3_add(a, b, signo=1):
    out = {e: dict(c) for e, c in a.items()}
    for e, cb in b.items():
        if e not in out:
            out[e] = {}
        out[e] = _p2_add(out[e], cb, signo)
        if not out[e]:
            del out[e]
    return out


def _p3_mul(a, b):
    out = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            e = (e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2])
            prod = _p2_mul(c1, c2)
            if e not in out:
                out[e] = prod
            else:
                out[e] = _p2_add(out[e], prod, 1)
    return {e: c for e, c in out.items() if c}


def _p3_escalar(poly, esc):
    return {
        e: _p2_mul(c, esc) for e, c in poly.items() if _p2_mul(c, esc)
    }


def _p3_const(c):
    return {(0, 0, 0): {(0, 0): int(c)}}


def _p3_var(idx):
    e = [0, 0, 0]
    e[idx] = 1
    return {tuple(e): {(0, 0): 1}}


def _p3_monomio(exps):
    return {tuple(exps): {(0, 0): 1}}


def _verificar_lugar_excepcional():
    # P2 basicos
    p2 = {(1, 0): 1}
    q2 = {(0, 1): 1}
    A_p2 = _p2_add(_p2_mul(p2, p2), _p2_mul(q2, q2), 1)
    B_p2 = _p2_mul(q2, q2)
    A_menos_B = _p2_add(A_p2, B_p2, -1)
    A_mas_B = _p2_add(A_p2, B_p2, 1)
    det_D = _p2_mul(A_p2, _p2_mul(B_p2, B_p2))

    # Poly3 symbolic: A, B, variables
    A3 = _p3_add({(0, 0, 0): A_p2}, {}, 1)
    B3 = {(0, 0, 0): B_p2}
    x = _p3_var(0)
    y = _p3_var(1)
    z = _p3_var(2)
    x2 = _p3_mul(x, x)
    y2 = _p3_mul(y, y)
    z2 = _p3_mul(z, z)
    y4 = _p3_mul(y2, y2)
    z4 = _p3_mul(z2, z2)

    D_x3 = _p3_add(
        _p3_add(_p3_escalar(x2, A_p2), _p3_escalar(y2, B_p2), -1),
        _p3_escalar(z2, B_p2),
        -1,
    )
    D_y3 = _p3_add(
        _p3_add(_p3_escalar(y2, A_p2), _p3_escalar(x2, B_p2), -1),
        _p3_escalar(z2, B_p2),
        -1,
    )
    fac_x = _p3_add(y2, z2, -1)
    fac_y = _p3_add(x2, z2, -1)
    Qx_fac = _p3_mul(fac_x, D_x3)
    Qy_fac = _p3_mul(fac_y, D_y3)

    # Desarrollo independiente: Qx = A x2y2 - A x2z2 - B y4 + B z4
    Qx_exp = _p3_add(
        _p3_add(
            _p3_add(
                _p3_escalar(_p3_mul(x2, y2), A_p2),
                _p3_escalar(_p3_mul(x2, z2), A_p2),
                -1,
            ),
            _p3_escalar(y4, B_p2),
            -1,
        ),
        _p3_escalar(z4, B_p2),
        1,
    )
    # Qy = A x2y2 - B x4 - A y2z2 + B z4
    x4 = _p3_mul(x2, x2)
    Qy_exp = _p3_add(
        _p3_add(
            _p3_add(
                _p3_escalar(_p3_mul(x2, y2), A_p2),
                _p3_escalar(x4, B_p2),
                -1,
            ),
            _p3_escalar(_p3_mul(y2, z2), A_p2),
            -1,
        ),
        _p3_escalar(z4, B_p2),
        1,
    )
    factorizacion_simbolica = bool(Qx_fac == Qx_exp and Qy_fac == Qy_exp)

    # Polinomio excepcional p*q*(p-q)*(p+q) = p^3 q - p q^3
    p_menos_q = _p2_add(p2, q2, -1)
    p_mas_q = _p2_add(p2, q2, 1)
    pol_exc = _p2_mul(
        _p2_mul(p2, q2),
        _p2_mul(p_menos_q, p_mas_q),
    )
    pol_exc_esp = {(3, 1): 1, (1, 3): -1}
    pol_exc_ok = bool(pol_exc == pol_exc_esp)
    boundary_vals = [(0, 1), (1, 1), (-1, 1), (1, 0)]
    boundary_roots = []
    for p, q in boundary_vals:
        val = (p ** 3) * q - p * (q ** 3)
        if val == 0:
            boundary_roots.append([int(p), int(q)])
    pol_exc_raices = bool(
        len(boundary_roots) == 4
        and pol_exc_ok
        and all(
            (p ** 3) * q - p * (q ** 3) != 0
            for p, q in [(1, 2), (2, 1), (1, -2), (2, -1), (3, 2)]
        )
    )

    identidades = {
        "A_es_p2_mas_q2": A_p2 == {(2, 0): 1, (0, 2): 1},
        "B_es_q2": B_p2 == {(0, 2): 1},
        "A_menos_B_es_p2": A_menos_B == {(2, 0): 1},
        "A_mas_B_es_p2_mas_2q2": A_mas_B
        == {(2, 0): 1, (0, 2): 2},
        "det_Dx_Dy_es_A_B2": det_D
        == {(2, 4): 1, (0, 6): 1},
    }
    identidades_ok = bool(all(identidades.values()))

    # Frontera: o2 limite = tetraedro T
    T = {
        P28._primitivo3(v) for v in Q._orbita_td((1, 1, 1))
    }
    T_esperado = {
        (1, -1, -1),
        (1, -1, 1),
        (1, 1, -1),
        (1, 1, 1),
    }
    T_ok = bool(T == T_esperado and len(T) == 4)

    frontera_esperada = {
        (0, 1): {"o1": 6, "o2": 4, "inter": 0, "union": 10},
        (1, 1): {"o1": 4, "o2": 4, "inter": 4, "union": 4},
        (-1, 1): {"o1": 4, "o2": 4, "inter": 4, "union": 4},
        (1, 0): {"o1": 3, "o2": 4, "inter": 0, "union": 7},
    }
    frontera = []
    frontera_ok = T_ok
    gcd_frontera_ok = True
    for p, q in boundary_vals:
        o1 = {
            P28._primitivo3(v)
            for v in Q._orbita_td((p, q, q))
        }
        o2 = set(T)
        inter = o1 & o2
        union = o1 | o2
        dato = {
            "p": int(p),
            "q": int(q),
            "o1": int(len(o1)),
            "o2": int(len(o2)),
            "inter": int(len(inter)),
            "union": int(len(union)),
        }
        esperado = frontera_esperada[(p, q)]
        if not (
            dato["o1"] == esperado["o1"]
            and dato["o2"] == esperado["o2"]
            and dato["inter"] == esperado["inter"]
            and dato["union"] == esperado["union"]
        ):
            frontera_ok = False
        if q != 0:
            cert = _certificado_gcd(p, q)
            dato["gcd_cert"] = {k: bool(v) for k, v in sorted(cert.items())}
            dato["gcd_uno"] = bool(_cert_gcd_todo(cert))
            if not dato["gcd_uno"]:
                gcd_frontera_ok = False
        else:
            # q = 0: Q_x=x^2(y^2-z^2), Q_y=y^2(x^2-z^2)
            qx0, qy0, _qz0 = P31._cuarticas(1, 0)
            qx_esp = P31._mul_poly(
                {(2, 0, 0): 1},
                {(0, 2, 0): 1, (0, 0, 2): -1},
            )
            qy_esp = P31._mul_poly(
                {(0, 2, 0): 1},
                {(2, 0, 0): 1, (0, 0, 2): -1},
            )
            factor_ok = bool(qx0 == qx_esp and qy0 == qy_esp)
            testigos = {
                "x_no_divide_Qy": P31._eval_poly(qy0, (0, 1, 2)) != 0,
                "y_no_divide_Qx": P31._eval_poly(qx0, (1, 0, 2)) != 0,
                "y_m_z_no_divide_Qy": P31._eval_poly(
                    qy0, (2, 1, 1)
                )
                != 0,
                "y_p_z_no_divide_Qy": P31._eval_poly(
                    qy0, (2, 1, -1)
                )
                != 0,
                "x_m_z_no_divide_Qx": P31._eval_poly(
                    qx0, (1, 2, 1)
                )
                != 0,
                "x_p_z_no_divide_Qx": P31._eval_poly(
                    qx0, (1, 2, -1)
                )
                != 0,
            }
            gcd_inf_ok = bool(
                factor_ok and all(bool(v) for v in testigos.values())
            )
            dato["gcd_factorizacion_q0"] = factor_ok
            dato["gcd_testigos_q0"] = {
                k: bool(v) for k, v in sorted(testigos.items())
            }
            dato["gcd_uno"] = gcd_inf_ok
            if not gcd_inf_ok:
                gcd_frontera_ok = False
        frontera.append(dato)

    condiciones = {
        "factorizacion_simbolica_cuarticas": bool(
            factorizacion_simbolica
        ),
        "polinomio_excepcional_factorizado": bool(pol_exc_raices),
        "identidades_cuadricas_simbolicas": bool(identidades_ok),
        "frontera_cuenta_exacta": bool(frontera_ok),
        "gcd_en_frontera": bool(gcd_frontera_ok),
    }
    agregado = {
        "factorizacion_simbolica": {
            "Qx_igual_factor": bool(Qx_fac == Qx_exp),
            "Qy_igual_factor": bool(Qy_fac == Qy_exp),
            "Qx_desarrollo": (
                "A x^2 y^2 - A x^2 z^2 - B y^4 + B z^4"
            ),
            "Qy_desarrollo": (
                "A x^2 y^2 - B x^4 - A y^2 z^2 + B z^4"
            ),
        },
        "polinomio_excepcional": {
            "expresion": "p^3 q - p q^3",
            "factorizacion": "p*q*(p-q)*(p+q)",
            "coeficientes": [
                [3, 1, 1],
                [1, 3, -1],
            ],
            "raices_proyectivas": boundary_roots,
            "testigos_no_raiz": [
                [1, 2],
                [2, 1],
                [1, -2],
                [2, -1],
                [3, 2],
            ],
        },
        "identidades_cuadricas": {
            "A": "p^2 + q^2",
            "B": "q^2",
            "A_menos_B": "p^2",
            "A_mas_B": "p^2 + 2 q^2",
            "det_Dx_Dy": "A B^2 = (p^2 + q^2) q^4 = p^2 q^4 + q^6",
            "checks": {k: bool(v) for k, v in sorted(identidades.items())},
        },
        "frontera": frontera,
        "lectura": (
            "gcd(Q_x,Q_y)=1 para todo [p:q] en P^1(Q); el lugar "
            "excepcional de gcd es vacio. La condicion de 16 puntos "
            "distintos en o1 union o2 falla exactamente en "
            "B={0,1,-1,infinito}, raices de p q (p^2-q^2). En B los "
            "cardinales de la union son 10,4,4,7. Para todo a en D, "
            "Bezout y saturacion dan el enunciado exacto uniforme; en B "
            "no se afirma la particion de multiplicidades."
        ),
    }
    return condiciones, agregado


# ---------------------------------------------------------------------------
# Autotest
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_33()
    if (
        len(R_set) != R_ESPERADO
        or len(R_recip) != R_RECIP_ESPERADO
        or len(S_set) != N_PUNTOS_ESPERADO
        or len(muestra) != N_PUNTOS_ESPERADO
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 33")
    if Counter(Q._paridad(p, q) for p, q in S_set) != PARIDADES_ESPERADAS:
        raise AssertionError("autotest paridades 33")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != SIGNOS_ESPERADOS:
        raise AssertionError("autotest signos 33")
    dens = sorted(set(q for p, q in S_set))
    nums = sorted(set(abs(p) for p, q in S_set))
    if not (
        len(dens) == DENOM_CONJUNTO_COUNT
        and dens[0] == DENOM_MIN
        and dens[-1] == DENOM_MAX
        and len(nums) == NUMABS_CONJUNTO_COUNT
        and nums[0] == NUMABS_MIN
        and nums[-1] == NUMABS_MAX
    ):
        raise AssertionError("autotest rangos denominador/numerador 33")
    prev2854, *resto = _construir_previa_2854()
    if len(prev2854) != PREVIA_2854_ESPERADA:
        raise AssertionError("autotest previa 2854")
    if S_set & prev2854:
        raise AssertionError("autotest frescura previa 2854")
    if S_set & P31.EXPLORADOS_31:
        raise AssertionError("autotest S33 toca explorados 31")
    if S_set & P32.EXPLORADOS_POST_31:
        raise AssertionError("autotest S33 toca explorados post 31")
    if not all((-p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre signo 33")
    if not all(Q._reciproco(p, q) in S_set for p, q in S_set):
        raise AssertionError("autotest cierre reciproco 33")
    casos += 1

    if _rango_mod([[1, 2], [2, 4]]) != 1:
        raise AssertionError("autotest rank_mod 1")
    if _rango_mod([[1, 0], [0, 1]]) != 2:
        raise AssertionError("autotest rank_mod 2")
    if _rango_mod([[0, 0], [0, 0]]) != 0:
        raise AssertionError("autotest rank_mod 0")
    casos += 1

    cert = _certificado_gcd(205, 1)
    if not _cert_gcd_todo(cert):
        raise AssertionError("autotest certificado gcd en 205/1")
    cert_inf = _certificado_gcd(1, 0)
    if not cert_inf["factorizacion"]:
        raise AssertionError("autotest factorizacion gcd en infinito")
    casos += 1

    reps, orb2, _rich = P31.P30._datos_punto(205, 1)
    ranks, _metas, _fb = _rangos_punto(reps)
    if ranks != [RANGOS_ESPERADOS[d] for d in range(MAX_GRADO + 1)]:
        raise AssertionError("autotest rangos d0..14 en 205/1")
    qx, qy, _qz = P31._cuarticas(205, 1)
    for d in GRADOS_KOSZUL:
        rmap, meta = _rango_certificado(
            P32._matriz_mapa(qx, qy, d),
            RANKS_MAPA_ESPERADOS[d],
            PRIMO_MOD,
        )
        if rmap != RANKS_MAPA_ESPERADOS[d]:
            raise AssertionError("autotest rank mapa en 205/1")
    td_accion = M._permutacion_td_sobre_o2()
    info, _invs = P32._preparar_accion_td(reps, td_accion)
    w = P31._pesos_cb(reps, orb2, 205, 1)
    for (prof, pidx, lams), (perm, signs, pi) in zip(info, td_accion):
        if sum(
            lams[i] for i in range(16) if pidx[i] == i
        ) - 1 != TRAZA_R5_TABLA[prof]:
            raise AssertionError("autotest traza R5 en 205/1")
        for i in range(16):
            if w[pidx[i]] != lams[i] * w[i]:
                raise AssertionError("autotest W1 en 205/1")
            if lams[i] * w[pidx[i]] != w[i]:
                raise AssertionError("autotest W2 en 205/1")
    casos += 1

    cond_h5, _agg_h5 = _verificar_lugar_excepcional()
    if not all(cond_h5.values()):
        raise AssertionError("autotest lugar excepcional")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    hashes = [
        ("probe_conexiones32_z12.py", P32_SHA_ESPERADO),
        ("resultados/probe_conexiones32_z12.json", P32_RECIBO_SHA_ESPERADO),
        ("probe_conexiones31_z12.py", P31_SHA_ESPERADO),
        ("resultados/probe_conexiones31_z12.json", P31_RECIBO_SHA_ESPERADO),
        ("probe_conexiones30_z12.py", P30_SHA_ESPERADO),
        ("resultados/probe_conexiones30_z12.json", P30_RECIBO_SHA_ESPERADO),
        ("probe_conexiones29_z12.py", P29_SHA_ESPERADO),
        ("resultados/probe_conexiones29_z12.json", P29_RECIBO_SHA_ESPERADO),
        ("probe_conexiones28_z12.py", P28_SHA_ESPERADO),
        ("probe_conexiones27_z12.py", P27_SHA_ESPERADO),
        ("probe_conexiones26_z12.py", P26_SHA_ESPERADO),
        ("comun.py", COMUN_SHA_ESPERADO),
        ("exploracion_caracter_w_32.py", EXPLORACION_SHA_ESPERADO),
        (
            "resultados/exploracion_caracter_w_32.json",
            EXPLORACION_RECIBO_SHA_ESPERADO,
        ),
    ]
    hashes_obs = {}
    for rel, esp in hashes:
        obs = _sha256_archivo(os.path.join(ROOT, rel))
        hashes_obs[rel] = obs
        if obs != esp:
            raise SystemExit("SHA inesperado de %s: %s" % (rel, obs))

    sellos_antes = Q._verificar_sellos()
    auto = _autotest()

    muestra, R_set, R_recip, S_set = _construir_muestra_33()
    (
        prev2854,
        prev2594,
        prev2310,
        prev2050,
        prev1766,
        prev962,
        S26,
        S27,
        S28,
        S29,
        S30,
        S31,
        S32,
    ) = _construir_previa_2854()

    td_accion = M._permutacion_td_sobre_o2()
    if len(td_accion) != 24 or len(set(x[2] for x in td_accion)) != 24:
        raise AssertionError("Td no actua fielmente sobre o2")

    agg = {
        "puntos": 0,
        "errores_base": 0,
        "errores_distintos": 0,
        "errores_orbitas": 0,
        "errores_vanishing": 0,
        "errores_gcd_factorizacion": 0,
        "errores_gcd_irreducibles": 0,
        "errores_gcd_no_prop": 0,
        "errores_gcd_restr": 0,
        "errores_gcd_lineas": 0,
        "errores_w_nulo": 0,
        "errores_w_orth": 0,
        "errores_w_equiv": 0,
        "comprobaciones_w_equiv": 0,
        "errores_w_invar": 0,
        "comprobaciones_w_invar": 0,
        "errores_w_traza": 0,
        "errores_ranks": 0,
        "errores_rank_d12_d14": 0,
        "errores_mapa": 0,
        "errores_koszul": 0,
        "checks_koszul": 0,
        "errores_rep_rho_R": 0,
        "errores_rep_det_R": 0,
        "errores_rep_rho_I": 0,
        "fallbacks_rank": 0,
        "ranks_por_grado": {
            d: Counter() for d in range(MAX_GRADO + 1)
        },
        "dims_por_grado": {
            d: Counter() for d in range(MAX_GRADO + 1)
        },
        "map_ranks": {d: Counter() for d in GRADOS_KOSZUL},
        "traza_R5_por_perfil": {
            prof: Counter() for prof in PROFILES
        },
        "traza_R_global": {d: Counter() for d in GRADOS_REP},
        "traza_I_global": {d: Counter() for d in GRADOS_REP},
        "det_R_global": {d: Counter() for d in GRADOS_REP},
        "mult_triv_R5": Counter(),
        "mult_sign_R5": Counter(),
        "mult_triv_Q16": Counter(),
        "mult_sign_Q16": Counter(),
        "ejemplos_error": [],
    }
    signatures = {}

    for nm, p, q, origen, signo, paridad in muestra:
        try:
            reps, orb2, _rich = P31.P30._datos_punto(p, q)
        except AssertionError:
            agg["errores_base"] += 1
            continue
        agg["puntos"] += 1

        # H1: distintos y orbitas
        if len(reps) != 16 or len(set(reps)) != 16 or sum(orb2) != 4:
            agg["errores_distintos"] += 1
        o1keys = set(
            Q._proj_qphi(x)
            for x in Q._to4(Q._orbita_td((p, q, q)))
        )
        o2keys = set(
            Q._proj_qphi(x)
            for x in Q._to4(Q._orbita_td((-2 * q, -2 * q, -2 * q)))
        )
        if not (
            len(o1keys) == 12
            and len(o2keys) == 4
            and not (o1keys & o2keys)
        ):
            agg["errores_orbitas"] += 1

        # H1: certificado gcd
        cert = _certificado_gcd(p, q)
        if not cert["factorizacion"]:
            agg["errores_gcd_factorizacion"] += 1
        if not cert["irreducibles_rango3"]:
            agg["errores_gcd_irreducibles"] += 1
        if not cert["no_proporcionales"]:
            agg["errores_gcd_no_prop"] += 1
        if not (
            cert["dx_yz_no_nulo"]
            and cert["dy_xz_no_nulo"]
            and cert["dx_xz_no_nulo"]
            and cert["dy_yz_no_nulo"]
        ):
            agg["errores_gcd_restr"] += 1
        if not cert["lineas_distintas"]:
            agg["errores_gcd_lineas"] += 1

        # H1: Q_x,Q_y se anulan en X
        qx, qy, qz = P31._cuarticas(p, q)
        mal_vanish = False
        for u in reps:
            if P31._eval_poly(qx, u) != 0 or P31._eval_poly(qy, u) != 0:
                mal_vanish = True
                break
        if mal_vanish:
            agg["errores_vanishing"] += 1

        # Rangos d=0..14
        ranks, _metas, fb = _rangos_punto(reps)
        agg["fallbacks_rank"] += int(fb)
        mal_rank = False
        for d, r in enumerate(ranks):
            agg["ranks_por_grado"][d][int(r)] += 1
            dim_i = _binom(d) - int(r)
            agg["dims_por_grado"][d][int(dim_i)] += 1
            if r != RANGOS_ESPERADOS[d]:
                mal_rank = True
                if d in (12, 13, 14):
                    agg["errores_rank_d12_d14"] += 1
        if mal_rank:
            agg["errores_ranks"] += 1
            if len(agg["ejemplos_error"]) < 12:
                agg["ejemplos_error"].append(
                    ["ranks", int(p), int(q), [int(x) for x in ranks]]
                )

        # Accion Td sobre X
        prep = P32._preparar_accion_td(reps, td_accion)
        if prep is None:
            agg["errores_base"] += 1
            continue
        info, invs = prep

        # H2: w
        w = P31._pesos_cb(reps, orb2, p, q)
        if any(x == 0 for x in w):
            agg["errores_w_nulo"] += 1
        mons5 = P32.MONS[5]
        viol_orth = 0
        for a, b, c in mons5:
            s_val = 0
            for i, u in enumerate(reps):
                s_val += w[i] * (u[0] ** a) * (u[1] ** b) * (u[2] ** c)
            if s_val != 0:
                viol_orth += 1
        if viol_orth:
            agg["errores_w_orth"] += viol_orth
        for (prof, pidx, lams), (perm, signs, pi) in zip(
            info, td_accion
        ):
            trQ = 0
            for i in range(16):
                if pidx[i] == i:
                    trQ += lams[i]
            trR5 = trQ - 1
            agg["traza_R5_por_perfil"][prof][int(trR5)] += 1
            if trR5 != TRAZA_R5_TABLA[prof]:
                agg["errores_w_traza"] += 1
            for i in range(16):
                agg["comprobaciones_w_equiv"] += 1
                if w[pidx[i]] != lams[i] * w[i]:
                    agg["errores_w_equiv"] += 1
                agg["comprobaciones_w_invar"] += 1
                if lams[i] * w[pidx[i]] != w[i]:
                    agg["errores_w_invar"] += 1
        s_triv_q16 = 0
        s_sign_q16 = 0
        s_triv_r5 = 0
        s_sign_r5 = 0
        for (prof, pidx, lams), (perm, signs, pi) in zip(
            info, td_accion
        ):
            trQ = sum(
                lams[i] for i in range(16) if pidx[i] == i
            )
            trR5 = trQ - 1
            sg = P32._signo_permutacion(pi)
            s_triv_q16 += trQ
            s_sign_q16 += sg * trQ
            s_triv_r5 += trR5
            s_sign_r5 += sg * trR5
        if (
            s_triv_q16 % 24
            or s_sign_q16 % 24
            or s_triv_r5 % 24
            or s_sign_r5 % 24
        ):
            raise AssertionError("medias de caracter no enteras en S33")
        mt_r5 = s_triv_r5 // 24
        ms_r5 = s_sign_r5 // 24
        mt_q16 = s_triv_q16 // 24
        ms_q16 = s_sign_q16 // 24
        agg["mult_triv_R5"][int(mt_r5)] += 1
        agg["mult_sign_R5"][int(ms_r5)] += 1
        agg["mult_triv_Q16"][int(mt_q16)] += 1
        agg["mult_sign_Q16"][int(ms_q16)] += 1

        # H3: Koszul + map ranks
        map_ranks_point = []
        for d in GRADOS_KOSZUL:
            ok_k, n_k = P32._koszul_en_kernel(qx, qy, d)
            agg["checks_koszul"] += int(n_k)
            if not ok_k:
                agg["errores_koszul"] += 1
            cota = (
                2 * len(P32.MONS[d - 4]) - len(P32.MONS[d - 8])
            )
            if cota != RANKS_MAPA_ESPERADOS[d]:
                raise AssertionError("cota Koszul inesperada")
            rmap, _meta_m = _rango_certificado(
                P32._matriz_mapa(qx, qy, d), cota, PRIMO_MOD
            )
            map_ranks_point.append(int(rmap))
            agg["map_ranks"][d][int(rmap)] += 1
            if rmap != RANKS_MAPA_ESPERADOS[d]:
                agg["errores_mapa"] += 1
                if len(agg["ejemplos_error"]) < 12:
                    agg["ejemplos_error"].append(
                        ["mapa", int(p), int(q), int(d), int(rmap)]
                    )

        # H3: representacion Td d=6..10
        for (prof, pidx, lams), inv, (perm, signs, pi) in zip(
            info, invs, td_accion
        ):
            exp = REP_R_TABLA[prof]
            sgn_perm = P32._signo_permutacion(pidx)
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
                    agg["errores_rep_rho_R"] += 1
                if detR != exp["det_R"]:
                    agg["errores_rep_det_R"] += 1
                trS = P32._traza_s_d(d, inv, signs)
                trI = trS - trR
                if trI != exp["traza_I"][d]:
                    agg["errores_rep_rho_I"] += 1
                agg["traza_R_global"][d][int(trR)] += 1
                agg["traza_I_global"][d][int(trI)] += 1
                agg["det_R_global"][d][int(detR)] += 1

        # Firma para H4
        signatures[(p, q)] = (
            tuple(int(x) for x in ranks),
            tuple(int(_binom(d) - x) for d, x in enumerate(ranks)),
            tuple(map_ranks_point),
            bool(_cert_gcd_todo(cert)),
            int(len(set(reps))),
            int(sum(orb2)),
            int(mt_r5),
            int(ms_r5),
            tuple(
                sorted(
                    (
                        P32._perfil_str(prof),
                        int(TRAZA_R5_TABLA[prof]),
                    )
                    for prof in PROFILES
                )
            ),
        )

    # H4: comparacion de firmas reciprocas
    pairs = 0
    fixed = 0
    mismatches = 0
    missing = 0
    for p, q in sorted(R_set):
        pr, qr = Q._reciproco(p, q)
        pairs += 1
        if (pr, qr) == (p, q):
            fixed += 1
        if (pr, qr) not in S_set:
            missing += 1
            continue
        if signatures.get((p, q)) != signatures.get((pr, qr)):
            mismatches += 1

    # H5 simbolico
    cond_h5, agg_h5 = _verificar_lugar_excepcional()

    # Condiciones base de muestra
    dens = sorted(set(q for p, q in S_set))
    nums = sorted(set(abs(p) for p, q in S_set))
    cond_muestra = {
        "S33_260": bool(
            len(R_set) == R_ESPERADO
            and len(R_recip) == R_RECIP_ESPERADO
            and len(S_set) == N_PUNTOS_ESPERADO
            and len(muestra) == N_PUNTOS_ESPERADO
            and len(R_set & R_recip) == 0
            and Counter(Q._paridad(p, q) for p, q in S_set)
            == PARIDADES_ESPERADAS
            and Counter("+" if p > 0 else "-" for p, q in S_set)
            == SIGNOS_ESPERADOS
            and len(dens) == DENOM_CONJUNTO_COUNT
            and dens[0] == DENOM_MIN
            and dens[-1] == DENOM_MAX
            and len(nums) == NUMABS_CONJUNTO_COUNT
            and nums[0] == NUMABS_MIN
            and nums[-1] == NUMABS_MAX
        ),
        "S33_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S33_disjunta_previa_2854": bool(
            len(prev2854) == PREVIA_2854_ESPERADA
            and len(prev2594) == PREVIA_2594_ESPERADA
            and len(prev2310) == 2310
            and len(prev2050) == 2050
            and len(prev1766) == 1766
            and len(prev962) == 962
            and len(S26) == 256
            and len(S27) == 276
            and len(S28) == 272
            and len(S29) == 284
            and len(S30) == 260
            and len(S31) == 284
            and len(S32) == S32_ESPERADO
            and len(S_set & prev2854) == 0
            and len(S_set & prev2594) == 0
            and len(S_set & prev2310) == 0
            and len(S_set & prev2050) == 0
            and len(S_set & prev1766) == 0
            and len(S_set & prev962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
            and len(S_set & S28) == 0
            and len(S_set & S29) == 0
            and len(S_set & S30) == 0
            and len(S_set & S31) == 0
            and len(S_set & S32) == 0
        ),
        "S33_disjunta_explorados_31_y_post": bool(
            len(S_set & P31.EXPLORADOS_31) == 0
            and len(S_set & P32.EXPLORADOS_POST_31) == 0
        ),
        "accion_Td_sobre_puntos_permutacion": bool(
            agg["puntos"] == N_PUNTOS_ESPERADO
            and agg["errores_base"] == 0
        ),
    }

    # H1
    cond_h1 = dict(cond_muestra)
    cond_h1.update(
        {
            "clases_base_16": bool(
                agg["puntos"] == N_PUNTOS_ESPERADO
                and agg["errores_base"] == 0
                and agg["errores_distintos"] == 0
                and agg["errores_orbitas"] == 0
            ),
            "gcd_unitario_por_certificado": bool(
                agg["errores_gcd_factorizacion"] == 0
                and agg["errores_gcd_irreducibles"] == 0
                and agg["errores_gcd_no_prop"] == 0
                and agg["errores_gcd_restr"] == 0
                and agg["errores_gcd_lineas"] == 0
            ),
            "cuarticas_anulan_en_X": bool(
                agg["errores_vanishing"] == 0
            ),
            "rangos_d12_d14_16": bool(
                agg["errores_rank_d12_d14"] == 0
                and all(
                    agg["ranks_por_grado"][d]
                    == Counter({16: N_PUNTOS_ESPERADO})
                    for d in (12, 13, 14)
                )
            ),
            "dimensiones_d12_d14": bool(
                all(
                    agg["dims_por_grado"][d]
                    == Counter(
                        {DIMS_I_ESPERADAS[d]: N_PUNTOS_ESPERADO}
                    )
                    for d in (12, 13, 14)
                )
            ),
        }
    )
    veredicto_h1 = (
        "H_SATURACION_BEZOUT_33_VERIFICADA"
        if all(cond_h1.values())
        else "H_SATURACION_BEZOUT_33_REFUTADA"
    )

    # H2
    exp_traza_perfil = {
        prof: Counter(
            {TRAZA_R5_TABLA[prof]: N_PUNTOS_ESPERADO * COUNT_TD[prof]}
        )
        for prof in PROFILES
    }
    cond_h2 = dict(cond_muestra)
    cond_h2.update(
        {
            "w_no_nulo_y_relacion_unica": bool(
                agg["errores_w_nulo"] == 0
                and agg["errores_w_orth"] == 0
                and agg["ranks_por_grado"][5]
                == Counter({15: N_PUNTOS_ESPERADO})
            ),
            "equivarianza_Td": bool(
                agg["errores_w_equiv"] == 0
                and agg["comprobaciones_w_equiv"]
                == 24 * 16 * N_PUNTOS_ESPERADO
            ),
            "caracter_trivial_w": bool(
                agg["errores_w_invar"] == 0
                and agg["comprobaciones_w_invar"]
                == 24 * 16 * N_PUNTOS_ESPERADO
            ),
            "tabla_traza_R5_por_perfil": bool(
                agg["errores_w_traza"] == 0
                and all(
                    agg["traza_R5_por_perfil"][prof]
                    == exp_traza_perfil[prof]
                    for prof in PROFILES
                )
            ),
            "multiplicidades_observadas": bool(
                agg["mult_triv_R5"]
                == Counter({1: N_PUNTOS_ESPERADO})
                and agg["mult_sign_R5"]
                == Counter({0: N_PUNTOS_ESPERADO})
                and agg["mult_triv_Q16"]
                == Counter({2: N_PUNTOS_ESPERADO})
                and agg["mult_sign_Q16"]
                == Counter({0: N_PUNTOS_ESPERADO})
            ),
        }
    )
    veredicto_h2 = (
        "H_CARACTER_W_33_VERIFICADA"
        if all(cond_h2.values())
        else "H_CARACTER_W_33_REFUTADA"
    )

    # H3: expectativas globales de representacion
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
    cond_h3 = dict(cond_muestra)
    cond_h3.update(
        {
            "hilbert_d0_d11": bool(
                agg["errores_ranks"] == 0
                and agg["puntos"] == N_PUNTOS_ESPERADO
                and all(
                    agg["ranks_por_grado"][d]
                    == Counter(
                        {RANGOS_ESPERADOS[d]: N_PUNTOS_ESPERADO}
                    )
                    for d in range(12)
                )
            ),
            "dimensiones_d0_d14": bool(
                all(
                    agg["dims_por_grado"][d]
                    == Counter(
                        {DIMS_I_ESPERADAS[d]: N_PUNTOS_ESPERADO}
                    )
                    for d in range(MAX_GRADO + 1)
                )
            ),
            "koszul_identidad_d8_d11": bool(
                agg["errores_koszul"] == 0
                and agg["checks_koszul"]
                == KOSZUL_CHECKS_POR_PUNTO * N_PUNTOS_ESPERADO
            ),
            "rangos_mapa_d8_d11": bool(
                agg["errores_mapa"] == 0
                and all(
                    agg["map_ranks"][d]
                    == Counter(
                        {RANKS_MAPA_ESPERADOS[d]: N_PUNTOS_ESPERADO}
                    )
                    for d in GRADOS_KOSZUL
                )
            ),
            "resolucion_minima_exacta": bool(
                agg["errores_koszul"] == 0
                and agg["errores_mapa"] == 0
                and agg["errores_ranks"] == 0
                and agg["checks_koszul"]
                == KOSZUL_CHECKS_POR_PUNTO * N_PUNTOS_ESPERADO
                and agg["puntos"] == N_PUNTOS_ESPERADO
            ),
            "representacion_Td_d6_d10": bool(
                agg["errores_rep_rho_R"] == 0
                and agg["errores_rep_det_R"] == 0
                and agg["errores_rep_rho_I"] == 0
                and all(
                    agg["traza_R_global"][d] == exp_R_global
                    and agg["det_R_global"][d] == exp_det_global
                    and agg["traza_I_global"][d]
                    == exp_I_global_total[d]
                    for d in GRADOS_REP
                )
            ),
        }
    )
    veredicto_h3 = (
        "H_UNIFORMIDAD_RANGO_MAYOR_33_VERIFICADA"
        if all(cond_h3.values())
        else "H_UNIFORMIDAD_RANGO_MAYOR_33_REFUTADA"
    )

    # H4
    cond_h4 = dict(cond_muestra)
    cond_h4.update(
        {
            "S33_cerrada_reciproca": bool(
                all(Q._reciproco(p, q) in S_set for p, q in S_set)
                and pairs == 130
                and fixed == 0
                and missing == 0
            ),
            "signaturas_reciprocas_iguales": bool(
                mismatches == 0 and len(signatures) == N_PUNTOS_ESPERADO
            ),
        }
    )
    veredicto_h4 = (
        "H_RECIPROCIDAD_33_VERIFICADA"
        if all(cond_h4.values())
        else "H_RECIPROCIDAD_33_REFUTADA"
    )

    # H5
    veredicto_h5 = (
        "H_LUGAR_EXCEPCIONAL_33_VERIFICADA"
        if all(cond_h5.values())
        else "H_LUGAR_EXCEPCIONAL_33_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    def _counter_json(c):
        return {
            str(int(k)): int(v) for k, v in sorted(c.items())
        }

    ranks_json = {
        str(d): _counter_json(agg["ranks_por_grado"][d])
        for d in range(MAX_GRADO + 1)
    }
    dims_json = {
        str(d): _counter_json(agg["dims_por_grado"][d])
        for d in range(MAX_GRADO + 1)
    }
    map_ranks_json = {
        str(d): _counter_json(agg["map_ranks"][d])
        for d in GRADOS_KOSZUL
    }
    traza_R5_json = {
        P32._perfil_str(prof): _counter_json(
            agg["traza_R5_por_perfil"][prof]
        )
        for prof in PROFILES
    }
    traza_R_obs = {
        str(d): _counter_json(agg["traza_R_global"][d])
        for d in GRADOS_REP
    }
    traza_I_obs = {
        str(d): _counter_json(agg["traza_I_global"][d])
        for d in GRADOS_REP
    }
    det_R_obs = {
        str(d): _counter_json(agg["det_R_global"][d])
        for d in GRADOS_REP
    }
    exp_R_json = _counter_json(exp_R_global)
    exp_det_json = _counter_json(exp_det_global)
    exp_I_json = {
        str(d): _counter_json(exp_I_global_total[d])
        for d in GRADOS_REP
    }
    rep_tabla_json = []
    for prof, e in sorted(
        REP_R_TABLA.items(), key=lambda kv: P32._perfil_str(kv[0])
    ):
        rep_tabla_json.append(
            {
                "perfil": P32._perfil_str(prof),
                "count": int(e["count"]),
                "traza_R": int(e["traza_R"]),
                "det_R": int(e["det_R"]),
                "traza_I": {
                    str(d): int(e["traza_I"][d]) for d in GRADOS_REP
                },
            }
        )

    salida = {
        "probe": "probe_conexiones33_z12",
        "motor": {
            "importado": "probe_conexiones32_z12.py",
            "hashes": {
                rel: {
                    "observado": hashes_obs[rel],
                    "esperado": esp,
                }
                for rel, esp in sorted(hashes)
            },
            "exploracion_previa_no_confirmatoria": {
                "script": "exploracion_caracter_w_32.py",
                "sha256": EXPLORACION_SHA_ESPERADO,
                "recibo": "resultados/exploracion_caracter_w_32.json",
                "sha256_recibo": EXPLORACION_RECIBO_SHA_ESPERADO,
            },
            "nota": (
                "P33 importa P32 (que importa P31, P30, P29, P28, P27 y "
                "P26, y este solo importa comun.py); no importa "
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
            "S_interseccion_previa_2854": int(len(S_set & prev2854)),
            "S_interseccion_previa_2594": int(len(S_set & prev2594)),
            "S_interseccion_S32": int(len(S_set & S32)),
            "S_interseccion_previa_2310": int(len(S_set & prev2310)),
            "S_interseccion_previa_2050": int(len(S_set & prev2050)),
            "S_interseccion_previa_1766": int(len(S_set & prev1766)),
            "S_interseccion_previa_962": int(len(S_set & prev962)),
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
                len(S_set & P32.EXPLORADOS_POST_31)
            ),
            "paridades": {
                k: int(v)
                for k, v in sorted(
                    Counter(
                        Q._paridad(p, q) for p, q in S_set
                    ).items()
                )
            },
            "signos": {
                k: int(v)
                for k, v in sorted(
                    Counter(
                        "+" if p > 0 else "-" for p, q in S_set
                    ).items()
                )
            },
            "denominadores_conjunto_count": int(len(dens)),
            "denominador_min": int(dens[0]),
            "denominador_max": int(dens[-1]),
            "numabs_conjunto_count": int(len(nums)),
            "numabs_min": int(nums[0]),
            "numabs_max": int(nums[-1]),
            "definicion_R": (
                "31<=q<=40, 264<=|p|<=274, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
            "explorados_31": [
                [int(p), int(q)] for p, q in sorted(P31.EXPLORADOS_31)
            ],
            "explorados_post_31": [
                [int(p), int(q)]
                for p, q in sorted(P32.EXPLORADOS_POST_31)
            ],
        },
        "definiciones": {
            "H_SATURACION_BEZOUT_33": (
                "Para todo a en S33: Q_x=(y^2-z^2)D_x, Q_y=(x^2-z^2)D_y, "
                "gcd(Q_x,Q_y)=1 certificado por rango 3, no proporcionalidad "
                "y no divisibilidad por las lineas; X tiene 16 puntos "
                "distintos (12+4); Q_x,Q_y se anulan en X; r_12=r_13=r_14="
                "16 y dim I_d=75,89,104 en d=12,13,14."
            ),
            "H_CARACTER_W_33": (
                "w no nulo, ortogonal a S_5 con r_5=15 (relacion unica); "
                "w_{u_j}=lambda_i w_{u_i} bajo Td; accion firmada de grado "
                "5 fija w (caracter trivial); traza R_5 por perfil "
                "(15,-1,3,-1,0); multiplicidades R_5 trivial 1/signo 0 y "
                "Q^16 trivial 2/signo 0."
            ),
            "H_UNIFORMIDAD_RANGO_MAYOR_33": (
                "Rangos d=0..11 =1,3,6,10,13,15,16,...; dim I_d d=0..14 "
                "=0,0,0,0,2,6,12,20,29,39,50,62,75,89,104; Koszul exacto "
                "d=8..11 con rangos de mapa 29,39,50,62 y resolucion minima "
                "0->S(-8)->S(-4)^2->S->R->0; representacion Td d=6..10 "
                "con las tablas de P32."
            ),
            "H_RECIPROCIDAD_33": (
                "S33 cerrada por a->1/a en 130 pares sin puntos fijos; "
                "signatura estructural identica en cada par."
            ),
            "H_LUGAR_EXCEPCIONAL_33": (
                "Identidades simbolicas de Q_x,Q_y; gcd(Q_x,Q_y)=1 en todo "
                "P^1; 16 puntos distintos si y solo si p q (p^2-q^2)!=0; "
                "frontera {0,1,-1,infinito} con cardinales de union "
                "10,4,4,7."
            ),
        },
        "h_saturacion_bezout_33": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_h1.items())
            },
            "veredicto": veredicto_h1,
            "agregado": {
                "puntos": int(agg["puntos"]),
                "errores_base": int(agg["errores_base"]),
                "errores_distintos": int(agg["errores_distintos"]),
                "errores_orbitas": int(agg["errores_orbitas"]),
                "errores_gcd_factorizacion": int(
                    agg["errores_gcd_factorizacion"]
                ),
                "errores_gcd_irreducibles": int(
                    agg["errores_gcd_irreducibles"]
                ),
                "errores_gcd_no_prop": int(
                    agg["errores_gcd_no_prop"]
                ),
                "errores_gcd_restr": int(agg["errores_gcd_restr"]),
                "errores_gcd_lineas": int(agg["errores_gcd_lineas"]),
                "errores_vanishing": int(agg["errores_vanishing"]),
                "errores_rank_d12_d14": int(
                    agg["errores_rank_d12_d14"]
                ),
                "ranks_d12_d14": {
                    str(d): _counter_json(agg["ranks_por_grado"][d])
                    for d in (12, 13, 14)
                },
                "dims_d12_d14": {
                    str(d): _counter_json(agg["dims_por_grado"][d])
                    for d in (12, 13, 14)
                },
                "dims_esperadas": {
                    str(d): int(DIMS_I_ESPERADAS[d])
                    for d in (12, 13, 14)
                },
                "primo_modular": int(PRIMO_MOD),
                "fallbacks_rank_total": int(agg["fallbacks_rank"]),
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_caracter_w_33": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_h2.items())
            },
            "veredicto": veredicto_h2,
            "agregado": {
                "puntos": int(agg["puntos"]),
                "errores_w_nulo": int(agg["errores_w_nulo"]),
                "errores_w_orth": int(agg["errores_w_orth"]),
                "errores_w_equiv": int(agg["errores_w_equiv"]),
                "comprobaciones_w_equiv": int(
                    agg["comprobaciones_w_equiv"]
                ),
                "errores_w_invar": int(agg["errores_w_invar"]),
                "comprobaciones_w_invar": int(
                    agg["comprobaciones_w_invar"]
                ),
                "errores_w_traza": int(agg["errores_w_traza"]),
                "tabla_traza_R5_esperada": {
                    P32._perfil_str(prof): int(TRAZA_R5_TABLA[prof])
                    for prof in PROFILES
                },
                "tabla_traza_Q16_esperada": {
                    P32._perfil_str(prof): int(TRAZA_Q16_TABLA[prof])
                    for prof in PROFILES
                },
                "traza_R5_observada_por_perfil": traza_R5_json,
                "multiplicidades_observadas": {
                    "R5_trivial": _counter_json(agg["mult_triv_R5"]),
                    "R5_signo": _counter_json(agg["mult_sign_R5"]),
                    "Q16_trivial": _counter_json(agg["mult_triv_Q16"]),
                    "Q16_signo": _counter_json(agg["mult_sign_Q16"]),
                },
            },
        },
        "h_uniformidad_rango_mayor_33": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_h3.items())
            },
            "veredicto": veredicto_h3,
            "agregado": {
                "puntos": int(agg["puntos"]),
                "errores_ranks": int(agg["errores_ranks"]),
                "errores_mapa": int(agg["errores_mapa"]),
                "errores_koszul": int(agg["errores_koszul"]),
                "checks_koszul": int(agg["checks_koszul"]),
                "fallbacks_rank_total": int(agg["fallbacks_rank"]),
                "ranks_por_grado": ranks_json,
                "dims_por_grado": dims_json,
                "ranks_esperados": {
                    str(d): int(RANGOS_ESPERADOS[d])
                    for d in range(MAX_GRADO + 1)
                },
                "dims_esperadas": {
                    str(d): int(DIMS_I_ESPERADAS[d])
                    for d in range(MAX_GRADO + 1)
                },
                "map_ranks_observados": map_ranks_json,
                "map_ranks_esperados": {
                    str(d): int(RANKS_MAPA_ESPERADOS[d])
                    for d in GRADOS_KOSZUL
                },
                "errores_rep_rho_R": int(agg["errores_rep_rho_R"]),
                "errores_rep_det_R": int(agg["errores_rep_det_R"]),
                "errores_rep_rho_I": int(agg["errores_rep_rho_I"]),
                "tabla_rep_por_punto": rep_tabla_json,
                "traza_R_global_observada": traza_R_obs,
                "traza_R_global_esperada": exp_R_json,
                "det_R_global_observado": det_R_obs,
                "det_R_global_esperado": exp_det_json,
                "traza_I_global_observada": traza_I_obs,
                "traza_I_global_esperada": exp_I_json,
                "betti_minima": [
                    {"grado": 0, "beta": 1},
                    {"grado": 4, "beta": 2},
                    {"grado": 8, "beta": 1},
                ],
                "serie_hilbert": (
                    "(1+2t+3t^2+4t^3+3t^4+2t^5+t^6)/(1-t)"
                ),
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_reciprocidad_33": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_h4.items())
            },
            "veredicto": veredicto_h4,
            "agregado": {
                "pares": int(pairs),
                "puntos_fijos": int(fixed),
                "reciprocos_ausentes": int(missing),
                "discrepancias_signatura": int(mismatches),
                "puntos_con_signatura": int(len(signatures)),
            },
        },
        "h_lugar_excepcional_33": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_h5.items())
            },
            "veredicto": veredicto_h5,
            "agregado": agg_h5,
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_SATURACION_BEZOUT_33: sobre S33, para todo a en D "
                    "se certifica gcd(Q_x,Q_y)=1, 16 puntos distintos de "
                    "X, anulacion de Q_x,Q_y en X y r_d=16 con dim I_d="
                    "75,89,104 para d=12,13,14."
                ),
                (
                    "H_CARACTER_W_33: sobre S33, w es la unica relacion "
                    "de grado 5 (r_5=15), es Td-equivariante e invariante "
                    "bajo la accion firmada (caracter trivial), con traza "
                    "R_5 por perfil (15,-1,3,-1,0) y multiplicidades "
                    "trivial 1/signo 0 en R_5 (2/0 en Q^16)."
                ),
                (
                    "H_UNIFORMIDAD_RANGO_MAYOR_33: sobre S33, con "
                    "denominadores >=31, se reproducen Hilbert, Koszul "
                    "exacto hasta grado 11, Betti minima (1,2,1) y las "
                    "tablas de representacion de Td en grados 6..10."
                ),
                (
                    "H_RECIPROCIDAD_33: S33 se cierra en 130 pares "
                    "reciprocos sin puntos fijos con signatura comun."
                ),
                (
                    "H_LUGAR_EXCEPCIONAL_33: simbolicamente gcd(Q_x,Q_y)="
                    "1 en todo P^1; la condicion de 16 puntos distintos "
                    "es exactamente p q (p^2-q^2)!=0, con frontera "
                    "{0,1,-1,infinito} y cardinales de union 10,4,4,7."
                ),
            ],
            "lectura": (
                "La extension simbolica cierra el enunciado universal: "
                "para todo a en D, Q_x y Q_y son dos cuartas sin factor "
                "comun que se cortan transversalmente en los 16 puntos de "
                "X, de modo que X es una interseccion completa saturada "
                "con resolucion minima 0->S(-8)->S(-4)^2->S->R->0 y "
                "funcion de Hilbert 1,3,6,10,13,15,16,16,...; el lugar "
                "excepcional de gcd es vacio, y el unico lugar excepcional "
                "de la descripcion por 16 puntos distintos es la frontera "
                "B={0,1,-1,infinito}, fuera de D. Sobre S33 fresca se "
                "confirman ademas el caracter trivial de w con "
                "multiplicidad 1 en R_5 y la uniformidad en denominadores "
                "mayores. No se afirma nada sobre multiplicidades de "
                "interseccion en B, ni se identifica X con otra geometria, "
                "ni se publica nada."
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
                "S33: R=130, R^R=130, S=260, disjunta de previa_2854 "
                "(previa_2594+S32), EXPLORADOS_31 y EXPLORADOS_POST_31; "
                "denominadores en [31,274], 21 valores; paridades "
                "92/92/76; signos +130/-130."
            ),
            "H_SATURACION_BEZOUT_33: " + veredicto_h1 + ".",
            "H_CARACTER_W_33: " + veredicto_h2 + ".",
            "H_UNIFORMIDAD_RANGO_MAYOR_33: " + veredicto_h3 + ".",
            "H_RECIPROCIDAD_33: " + veredicto_h4 + ".",
            "H_LUGAR_EXCEPCIONAL_33: " + veredicto_h5 + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones33_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_SATURACION_BEZOUT_33:", veredicto_h1)
    print("H_CARACTER_W_33:", veredicto_h2)
    print("H_UNIFORMIDAD_RANGO_MAYOR_33:", veredicto_h3)
    print("H_RECIPROCIDAD_33:", veredicto_h4)
    print("H_LUGAR_EXCEPCIONAL_33:", veredicto_h5)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
