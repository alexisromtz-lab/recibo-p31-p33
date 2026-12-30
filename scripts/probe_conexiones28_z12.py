#!/usr/bin/env python3
"""
probe_conexiones28_z12.py — vigesima octava ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones27_z12.py,
probe_conexiones26_z12.py ni sus recibos. Solo escribe
resultados/probe_conexiones28_z12.json.

Motor: se importa probe_conexiones27_z12 (SHA-256 documentado y verificado
contra el valor congelado), que a su vez importa probe_conexiones26_z12
(SHA-256 tambien verificado aqui) y este ultimo solo importa comun.py
(SHA-256 verificado). No se importan P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.
Esta ronda usa el motor ya validado para medir una configuracion proyectiva
nueva; no reproduce la replica de control 120/600 de probe 26.

PRE-REGISTRO (fijado antes de medir S28; tambien en el JSON):

  [Motivacion y estatus]
  Probe 27 verifico las leyes de contenido por orbita, normalizacion de
  obstrucciones y simetria D4 del borde. En la exploracion posterior sobre
  S27 (solo para formular hipotesis, no como confirmacion) se observo que
  V(a) = to4(z16_coords(p,q)) tiene 16 clases proyectivas que, leidas en
  el plano P^2 (tercera coordenada de Z[phi] nula y cuarta coordenada 0),
  forman una configuracion de incidencia con seis rectas ricas fijas,
  90 rectas distintas, 24 ternas colineales, una configuracion dual con
  tipos de incidencia estables, una razon cruzada anharmonica comun a las
  seis rectas ricas y una ley de particion por reduccion modulo cada primo
  de frontera. Ningunas mediciones de S27 se presentan como confirmacion:
  la confirmacion se hace exclusivamente sobre la muestra fresca S28 que
  no se mide antes de fijar este pre-registro.

  [Muestra fresca S28]
    R = { p/q : 1 <= q <= 10, 166 <= |p| <= 176, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p,q) -> (q,p) si p>0 y -> (-q,-p) si p<0. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 136, |R^R| = 136, R interseccion R^R = vacio, |S| = 272;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 94, denominador_par = 94,
               ambos_impares = 84;
    signos: S+ = 136, S- = 136.
  Prediccion de frescura: S28 es disjunta de la cadena cerrada previa
  (962 puntos de P1..P23), de S26 (256 puntos) y de S27 (276 puntos);
  union previa = 1494.

  [Definiciones proyectivas]
  Para a=p/q en S28, V(a)=to4(z16_coords(p,q)) tiene 16 clases en P^3
  con cuarta coordenada 0; se identifica con 16 puntos de P^2 tomando en
  cada clase el representante entero primitivo (x,y,z) (gcd=1, primer
  componente no nulo positivo). Sean
    o1 = Orbita_Td(p,q,q)          (12 clases),
    o2 = Orbita_Td(-2q,-2q,-2q)    (4 clases).
  Las seis rectas ricas son el conjunto fijo
    RICH = { x+y=0, x-y=0, x+z=0, x-z=0, y+z=0, y-z=0 }.
  La recta determinada por dos puntos u,v es su producto exterior
  w = u x v, normalizado primitivo con primer componente no nulo positivo.
  Un punto u incide en la recta w si u . w = 0.
  Para una recta rica w=(A,B,C) y un punto (x,y,z) de ella se define el
  parametro afín:
    A=0 (y +- z = 0): t = x/y;
    C=0 (x +- y = 0): t = z/x;
    B=0 (x +- z = 0): t = y/x.
  La razon cruzada de cuatro parametros ordenados t1<t2<t3<t4 es
    CR = ((t1-t3)(t2-t4)) / ((t1-t4)(t2-t3)).
  Para a en D sea lambda(a) = ((a-1)/(a+1))^2 y sea O(lambda) su orbita
  anharmonica de seis valores:
    { lambda, 1/lambda, 1-lambda, 1/(1-lambda),
      lambda/(lambda-1), (lambda-1)/lambda }.

  [H_INCIDENCIA_PROYECTIVA_28]
  Para todo a=p/q de S28:
    (P1) V(a) determina 16 clases proyectivas distintas: 12 en o1 y 4 en
         o2 (272 puntos, 4352 clases; totales o1=3264, o2=1088).
    (P2) Las seis rectas ricas son exactamente RICH; cada una contiene
         exactamente 4 puntos, de los cuales 2 son de o2 y 2 de o1.
         Cada punto de o2 incide en exactamente 3 rectas ricas y cada
         punto de o1 en exactamente 1; los 4 puntos de o2 no tienen
         ninguna terna colineal.
    (P3) Los 120 pares de puntos determinan 90 rectas distintas: 6 con
         peso de pares 6 (las ricas, con 4 puntos) y 84 con peso 1
         (simples, con 2 puntos). Cada recta rica tiene exactamente 4
         puntos y cada simple exactamente 2.
    (P4) Las ternas colineales son exactamente las 24 ternas contenidas
         en las seis rectas ricas (4 por recta); no hay otras.
    Recuentos globales pre-registrados sobre 272 puntos:
      puntos=272, clases=4352, o1=3264, o2=1088,
      rectas_ricas=1632, rectas_simples=22848, rectas_distintas=24480,
      pares=32640, incidencias en rectas ricas=6528, ternas=6528.

  [H_RAZON_CRUZADA_28]
  Para todo a=p/q de S28:
    (R1) En cada una de las seis rectas ricas, los cuatro parametros t
         son exactamente {1, -1, a, -a} (cuatro valores distintos);
         se realizan 272*6 = 1632 chequeos de parametros.
    (R2) Para los cuatro t ordenados t1<t2<t3<t4, la razon cruzada CR
         pertenece a O(lambda(a)); se realizan 1632 chequeos de CR.
    (R3) La orbita anharmonica tiene exactamente 6 elementos para cada
         a de S28 (272 chequeos).
    (R4) La clase anharmonica es invariante bajo a -> -a y a -> 1/a:
         O(lambda(-a)) = O(lambda(a)) = O(lambda(1/a));
         se realizan 544 chequeos de invarianza.

  [H_DUAL_INCIDENCIA_28]
  Para todo a=p/q de S28, considerando las 90 rectas distintas como 90
  puntos del plano dual:
    (D1) Los pesos de pares en el dual son 6 para las 6 rectas ricas y 1
         para las 84 simples (total 90 puntos duales).
    (D2) Cada punto de o2 incide en 9 rectas distintas (3 ricas + 6
         simples), de modo que su recta dual contiene 9 puntos duales;
         cada punto de o1 incide en 13 rectas (1 rica + 12 simples), de
         modo que su recta dual contiene 13 puntos duales.
    (D3) Clasificacion de los 90 puntos duales por los tipos de puntos
         originales que contienen:
           6 ricos de tipo (o1,o1,o2,o2) (las 6 rectas ricas);
           24 simples de tipo (o1,o2);
           60 simples de tipo (o1,o1).
    Recuentos globales pre-registrados sobre 272 puntos:
      dual_lineas_o2=1088, dual_lineas_o1=3264,
      dual_incidencias_o2=9792, dual_incidencias_o1=42432,
      dual_incidencias_total=52224,
      dual_ricos=1632, dual_simples_o1o2=6528, dual_simples_o1o1=16320.

  [H_SOMBRA_REDUCCION_28]
  Para todo a=p/q de S28 y todo primo ell de la frontera propia
  Q = |p q (p+q)(p-q)|, se reducen los 16 representantes primitivos modulo
  ell a puntos de P^2(F_ell) y se particiona el multiconjunto de 16 puntos
  por igualdad de su imagen proyectiva. La particion de multiplicidades
  (m:c = c puntos con multiplicidad m) debe ser exactamente:
    ell=2, p,q ambos impares:                  ((16,1),)
    ell=2, exactamente uno de p,q par:         ((4,4),)
    ell impar, ell | p:                        ((1,4),(2,6))
    ell impar, ell | q:                        ((1,4),(4,3))
    ell impar, ell | (p-q):                    ((4,4),)
    ell impar, ell | (p+q):                    ((4,4),)
  No hay imagenes proyectivas nulas y las multiplicidades suman 16 en
  todos los casos. No se fija de antemano el numero total de casos
  punto-primo (depende de la factorizacion de Q en S28); se reportaran
  los recuentos observados por categoria. La ley es universal por caso.

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_INCIDENCIA_PROYECTIVA_28_VERIFICADA / _REFUTADA
    H_RAZON_CRUZADA_28_VERIFICADA / _REFUTADA
    H_DUAL_INCIDENCIA_28_VERIFICADA / _REFUTADA
    H_SOMBRA_REDUCCION_28_VERIFICADA / _REFUTADA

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
from math import gcd

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones28_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones27_z12 as R
import probe_conexiones26_z12 as Q

P27_SHA_ESPERADO = (
    "5b090a8c3b305c1e2100c197ccf36e4483abede4eda975f31a333c636d8fd0a0"
)
P26_SHA_ESPERADO = (
    "957c922c04692f269ca1a1881344195c2637e9236f7b47865f79b586489964d7"
)
COMUN_SHA_ESPERADO = (
    "442d29c052dc975e4b8dacae88d94a8b2e18b7ae82177f552da4948192107bb6"
)

RICH = (
    (0, 1, 1),
    (0, 1, -1),
    (1, 0, 1),
    (1, 0, -1),
    (1, 1, 0),
    (1, -1, 0),
)
RICH_SET = set(RICH)

EXP_SOMBRA = {
    "2_ambos_impares": ((16, 1),),
    "2_exactamente_uno_par": ((4, 4),),
    "p": ((1, 4), (2, 6)),
    "q": ((1, 4), (4, 3)),
    "p_menos_q": ((4, 4),),
    "p_mas_q": ((4, 4),),
}

N_PUNTOS_ESPERADO = 272
CLASES_ESPERADAS = 4352
O1_ESPERADO = 3264
O2_ESPERADO = 1088
RICAS_ESPERADAS = 1632
SIMPLES_ESPERADAS = 22848
RECTAS_ESPERADAS = 24480
PARES_ESPERADOS = 32640
INC_RICAS_ESPERADAS = 6528
TERNAS_ESPERADAS = 6528
CHEQUEOS_CR_ESPERADOS = 1632
CHEQUEOS_ORBITA_ESPERADOS = 272
CHEQUEOS_INVARIANZA_ESPERADOS = 544
DUAL_LINEAS_O2_ESPERADAS = 1088
DUAL_LINEAS_O1_ESPERADAS = 3264
DUAL_INC_O2_ESPERADAS = 9792
DUAL_INC_O1_ESPERADAS = 42432
DUAL_INC_TOTAL_ESPERADAS = 52224
DUAL_RICOS_ESPERADOS = 1632
DUAL_O1O2_ESPERADOS = 6528
DUAL_O1O1_ESPERADOS = 16320

EXP_DUAL_TIPOS = Counter({
    ("o1", "o1", "o2", "o2"): 6,
    ("o1", "o2"): 24,
    ("o1", "o1"): 60,
})


# ---------------------------------------------------------------------------
# Utilidades de sellos, muestra y geometria entera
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


def _construir_muestra_28():
    R_set = set()
    for q in range(1, 11):
        for p in list(range(-176, -165)) + list(range(166, 177)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R28 fuera de D")
            R_set.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R_set)
    if R_set & R_recip:
        raise AssertionError("R28 y R28^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S28")
    for p, q in S_set:
        if Q._reciproco(p, q) not in S_set:
            raise AssertionError("S28 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S28 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S28 fuera de D")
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


def _construir_previa_1494():
    previa_962, _etapas = Q._construir_previa_962()
    _m26, _R26, _R26r, S26 = Q._construir_muestra_26()
    _m27, _R27, _R27r, S27 = R._construir_muestra_27()
    if len(previa_962) != 962 or len(S26) != 256 or len(S27) != 276:
        raise AssertionError("componentes de la cadena previa inesperados")
    if (previa_962 & S26) or (previa_962 & S27) or (S26 & S27):
        raise AssertionError("cadena previa no disjunta")
    union = previa_962 | S26 | S27
    if len(union) != 1494:
        raise AssertionError("union previa esperada 1494")
    return union, previa_962, S26, S27


def _primitivo3(t):
    g = 0
    for x in t:
        g = gcd(g, abs(int(x)))
    if g == 0:
        raise AssertionError("vector proyectivo nulo")
    t = tuple(int(x) // g for x in t)
    for x in t:
        if x != 0:
            if x < 0:
                t = tuple(-y for y in t)
            break
    return t


def _cruz(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _det3(u, v, w):
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def _orbita_anharmonica(a):
    lam = ((a - 1) / (a + 1)) ** 2
    orb = {
        lam,
        Fraction(1) / lam,
        Fraction(1) - lam,
        Fraction(1) / (Fraction(1) - lam),
        lam / (lam - 1),
        (lam - 1) / lam,
    }
    return lam, orb


def _reducir_proyectivo(u, ell):
    t = tuple(int(x) % ell for x in u)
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


def _categoria_sombra(p, q, ell):
    if ell == 2:
        if p % 2 == 1 and q % 2 == 1:
            return "2_ambos_impares"
        return "2_exactamente_uno_par"
    if p % ell == 0:
        return "p"
    if q % ell == 0:
        return "q"
    if (p - q) % ell == 0:
        return "p_menos_q"
    if (p + q) % ell == 0:
        return "p_mas_q"
    return "otro"


# ---------------------------------------------------------------------------
# Evaluacion conjunta de las cuatro hipotesis
# ---------------------------------------------------------------------------
def _evaluar_todo(muestra):
    agg = {
        "puntos": 0,
        "clases_totales": 0,
        "o1_total": 0,
        "o2_total": 0,
        "errores_clases": 0,
        "errores_rica_tam": 0,
        "errores_rica_composicion": 0,
        "errores_incidencia_ricas": 0,
        "incidencias_ricas_totales": 0,
        "errores_o2_colineales": 0,
        "errores_rectas_90": 0,
        "errores_hist_pesos": 0,
        "errores_ricas_conjunto": 0,
        "errores_tam_lineas": 0,
        "errores_peso_vs_puntos": 0,
        "errores_ternas": 0,
        "rectas_ricas_totales": 0,
        "rectas_simples_totales": 0,
        "rectas_distintas_totales": 0,
        "pares_totales": 0,
        "ternas_totales": 0,
        "chequeos_parametros": 0,
        "errores_parametros": 0,
        "chequeos_cr": 0,
        "errores_cr": 0,
        "chequeos_orbita": 0,
        "errores_orbita_tam": 0,
        "chequeos_invarianza": 0,
        "errores_invarianza": 0,
        "errores_dual_tam": 0,
        "errores_dual_tipo": 0,
        "errores_dual_recuento": 0,
        "errores_dual_incidencias": 0,
        "dual_lineas_o2_totales": 0,
        "dual_lineas_o1_totales": 0,
        "dual_incidencias_o2_totales": 0,
        "dual_incidencias_o1_totales": 0,
        "dual_incidencias_totales": 0,
        "dual_tipos": Counter(),
        "casos_sombra": 0,
        "errores_sombra": 0,
        "errores_sombra_cero": 0,
        "errores_categoria_sombra": 0,
        "sombra_casos_por_categoria": Counter(),
        "sombra_obs": {},
        "ejemplos_error": [],
    }

    def ejemplo(tag, p, q, *datos):
        if len(agg["ejemplos_error"]) < 12:
            agg["ejemplos_error"].append(
                [str(tag), int(p), int(q)] + [str(x) for x in datos]
            )

    for _nm, p, q, _origen, _signo, _paridad in muestra:
        agg["puntos"] += 1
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
            agg["errores_clases"] += 1
            ejemplo(
                "clases", p, q, len(V), len(claves),
                len(o1keys), len(o2keys),
            )
            continue

        reps = []
        for k in claves:
            r = MV[k]
            if r[3] != (0, 0) or any(r[i][1] != 0 for i in range(4)):
                agg["errores_clases"] += 1
                ejemplo("embebido", p, q)
            tup = (r[0][0], r[1][0], r[2][0])
            reps.append(_primitivo3(tup))
        if len(set(reps)) != 16:
            agg["errores_clases"] += 1
            ejemplo("reps_dup", p, q, len(set(reps)))
        orb2 = [k in o2keys for k in claves]
        agg["clases_totales"] += len(reps)
        agg["o1_total"] += sum(1 for b in orb2 if not b)
        agg["o2_total"] += sum(1 for b in orb2 if b)

        # (P2): seis rectas ricas fijas y su composicion.
        rich_idx = {}
        for w in RICH:
            idx = [i for i, u in enumerate(reps) if _dot(w, u) == 0]
            rich_idx[w] = idx
            agg["incidencias_ricas_totales"] += len(idx)
            if len(idx) != 4:
                agg["errores_rica_tam"] += 1
                ejemplo("ricatam", p, q, w, len(idx))
            n2 = sum(1 for i in idx if orb2[i])
            if len(idx) != 4 or n2 != 2:
                agg["errores_rica_composicion"] += 1
                ejemplo("ricacomp", p, q, w, n2, len(idx))
        for i in range(16):
            c = sum(1 for w in RICH if i in rich_idx[w])
            exp = 3 if orb2[i] else 1
            if c != exp:
                agg["errores_incidencia_ricas"] += 1
                ejemplo("incrica", p, q, i, c, exp)
        o2_idx = [i for i, b in enumerate(orb2) if b]
        if len(o2_idx) != 4:
            agg["errores_o2_colineales"] += 1
            ejemplo("o2num", p, q, len(o2_idx))
        else:
            for i, j, k in combinations(o2_idx, 3):
                if _det3(reps[i], reps[j], reps[k]) == 0:
                    agg["errores_o2_colineales"] += 1
                    ejemplo("o2col", p, q, i, j, k)

        # (P3): rectas determinadas por pares y sus pesos.
        pairw = Counter()
        for i, j in combinations(range(16), 2):
            w = _cruz(reps[i], reps[j])
            if w == (0, 0, 0):
                agg["errores_clases"] += 1
                ejemplo("cruz0", p, q, i, j)
                continue
            pairw[_primitivo3(w)] += 1
        agg["pares_totales"] += 120
        agg["rectas_distintas_totales"] += len(pairw)
        if len(pairw) != 90:
            agg["errores_rectas_90"] += 1
            ejemplo("rectas90", p, q, len(pairw))
        hist_w = Counter(pairw.values())
        if hist_w != Counter({6: 6, 1: 84}):
            agg["errores_hist_pesos"] += 1
            ejemplo("histpesos", p, q, sorted(hist_w.items()))
        rich_de_pares = {w for w, m in pairw.items() if m == 6}
        if rich_de_pares != RICH_SET:
            agg["errores_ricas_conjunto"] += 1
            ejemplo("ricasset", p, q, len(rich_de_pares))

        linepts = {}
        for w in pairw:
            pts = tuple(
                i for i, u in enumerate(reps) if _dot(w, u) == 0
            )
            linepts[w] = pts
            exp = 4 if w in RICH_SET else 2
            if len(pts) != exp:
                agg["errores_tam_lineas"] += 1
                ejemplo("tamlinea", p, q, w, len(pts), exp)
            if pairw[w] != len(pts) * (len(pts) - 1) // 2:
                agg["errores_peso_vs_puntos"] += 1
                ejemplo("pesovspts", p, q, w, pairw[w], len(pts))
        agg["rectas_ricas_totales"] += sum(
            1 for m in pairw.values() if m == 6
        )
        agg["rectas_simples_totales"] += sum(
            1 for m in pairw.values() if m == 1
        )

        # (P4): ternas colineales.
        expected_triples = set()
        for w in RICH:
            for tri in combinations(rich_idx[w], 3):
                expected_triples.add(tuple(sorted(tri)))
        observed_triples = set()
        for i, j, k in combinations(range(16), 3):
            if _det3(reps[i], reps[j], reps[k]) == 0:
                observed_triples.add((i, j, k))
        agg["ternas_totales"] += len(observed_triples)
        if observed_triples != expected_triples or len(observed_triples) != 24:
            agg["errores_ternas"] += 1
            ejemplo(
                "ternas", p, q,
                len(observed_triples), len(expected_triples),
            )

        # (R1)-(R4): parametros y razon cruzada.
        a = Fraction(p, q)
        _lam, O = _orbita_anharmonica(a)
        agg["chequeos_orbita"] += 1
        if len(O) != 6:
            agg["errores_orbita_tam"] += 1
            ejemplo("orbtam", p, q, len(O))
        objetivo_t = {Fraction(1), Fraction(-1), a, -a}
        for w in RICH:
            idx = rich_idx[w]
            A, B, C = w
            try:
                if A == 0:
                    ts = [
                        Fraction(reps[i][0], reps[i][1]) for i in idx
                    ]
                elif C == 0:
                    ts = [
                        Fraction(reps[i][2], reps[i][0]) for i in idx
                    ]
                else:
                    ts = [
                        Fraction(reps[i][1], reps[i][0]) for i in idx
                    ]
            except ZeroDivisionError:
                agg["chequeos_parametros"] += 1
                agg["errores_parametros"] += 1
                ejemplo("param_div0", p, q, w)
                continue
            agg["chequeos_parametros"] += 1
            if len(ts) != 4 or set(ts) != objetivo_t:
                agg["errores_parametros"] += 1
                ejemplo(
                    "param", p, q, w,
                    sorted(str(x) for x in set(ts)),
                    sorted(str(x) for x in objetivo_t),
                )
            agg["chequeos_cr"] += 1
            if len(ts) != 4 or len(set(ts)) != 4:
                agg["errores_cr"] += 1
                ejemplo("cr4", p, q, w, len(ts), len(set(ts)))
                continue
            t1, t2, t3, t4 = sorted(ts)
            cr = ((t1 - t3) * (t2 - t4)) / ((t1 - t4) * (t2 - t3))
            if cr not in O:
                agg["errores_cr"] += 1
                ejemplo("cr", p, q, w, cr)
        for b in (-a, Fraction(1) / a):
            _lamb, Ob = _orbita_anharmonica(b)
            agg["chequeos_invarianza"] += 1
            if Ob != O:
                agg["errores_invarianza"] += 1
                ejemplo("orbenv", p, q, b)

        # (D1)-(D3): configuracion dual.
        sizes_o2 = []
        sizes_o1 = []
        for i in range(16):
            s = sum(1 for w in pairw if i in linepts[w])
            if orb2[i]:
                sizes_o2.append(s)
                agg["dual_lineas_o2_totales"] += 1
                agg["dual_incidencias_o2_totales"] += s
                if s != 9:
                    agg["errores_dual_tam"] += 1
                    ejemplo("dualtam_o2", p, q, i, s)
            else:
                sizes_o1.append(s)
                agg["dual_lineas_o1_totales"] += 1
                agg["dual_incidencias_o1_totales"] += s
                if s != 13:
                    agg["errores_dual_tam"] += 1
                    ejemplo("dualtam_o1", p, q, i, s)
        if len(sizes_o2) != 4 or len(sizes_o1) != 12:
            agg["errores_dual_tam"] += 1
            ejemplo("dualtam_num", p, q, len(sizes_o2), len(sizes_o1))
        tipos_punto = Counter()
        for w in pairw:
            typ = tuple(
                sorted("o2" if orb2[i] else "o1" for i in linepts[w])
            )
            agg["dual_tipos"][typ] += 1
            tipos_punto[typ] += 1
            if w in RICH_SET:
                if typ != ("o1", "o1", "o2", "o2"):
                    agg["errores_dual_tipo"] += 1
                    ejemplo("dualtiporica", p, q, w, typ)
            else:
                if typ not in (("o1", "o2"), ("o1", "o1")):
                    agg["errores_dual_tipo"] += 1
                    ejemplo("dualtiposimple", p, q, w, typ)
        if tipos_punto != EXP_DUAL_TIPOS:
            agg["errores_dual_recuento"] += 1
            ejemplo(
                "dualrec", p, q,
                sorted(((" ".join(k)), v) for k, v in tipos_punto.items()),
            )
        inc_punto = sum(len(v) for v in linepts.values())
        agg["dual_incidencias_totales"] += inc_punto
        if inc_punto != 192:
            agg["errores_dual_incidencias"] += 1
            ejemplo("dualinc", p, q, inc_punto)

        # Sombra de reduccion modulo los primos de frontera.
        Qv = Q._Q(p, q)
        for ell in sorted(Q._factores_primos(Qv)):
            cat = _categoria_sombra(p, q, ell)
            agg["casos_sombra"] += 1
            if cat not in EXP_SOMBRA:
                agg["errores_categoria_sombra"] += 1
                agg["errores_sombra"] += 1
                ejemplo("sombracat", p, q, ell, cat)
                continue
            agg["sombra_casos_por_categoria"][cat] += 1
            imgs = Counter()
            nulos = 0
            for u in reps:
                red = _reducir_proyectivo(u, ell)
                if red is None:
                    nulos += 1
                else:
                    imgs[red] += 1
            if nulos:
                agg["errores_sombra_cero"] += nulos
            part = tuple(sorted(Counter(imgs.values()).items()))
            agg["sombra_obs"].setdefault(cat, Counter())[str(part)] += 1
            exp = EXP_SOMBRA[cat]
            if nulos or sum(imgs.values()) != 16 or part != exp:
                agg["errores_sombra"] += 1
                ejemplo(
                    "sombra", p, q, ell, cat, part, exp, nulos
                )

    agg["dual_tipos"] = {
        " ".join(k): int(v) for k, v in sorted(agg["dual_tipos"].items())
    }
    agg["sombra_casos_por_categoria"] = {
        k: int(v)
        for k, v in sorted(agg["sombra_casos_por_categoria"].items())
    }
    agg["sombra_obs"] = {
        cat: {pat: int(v) for pat, v in sorted(cnt.items())}
        for cat, cnt in sorted(agg["sombra_obs"].items())
    }
    return agg


# ---------------------------------------------------------------------------
# Autotest sintetico (no usa S28 salvo su composicion ya fijada)
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    muestra, R_set, R_recip, S_set = _construir_muestra_28()
    if (
        len(R_set) != 136
        or len(R_recip) != 136
        or len(S_set) != 272
        or len(muestra) != 272
        or (R_set & R_recip)
    ):
        raise AssertionError("autotest muestra 28")
    if Counter(Q._paridad(p, q) for p, q in S_set) != {
        "numerador_par": 94,
        "denominador_par": 94,
        "ambos_impares": 84,
    }:
        raise AssertionError("autotest paridades 28")
    if Counter("+" if p > 0 else "-" for p, q in S_set) != {
        "+": 136, "-": 136
    }:
        raise AssertionError("autotest signos 28")
    casos += 1

    if _primitivo3((0, -2, 4)) != (0, 1, -2):
        raise AssertionError("autotest primitivo3")
    if _cruz((1, 0, 0), (0, 1, 0)) != (0, 0, 1):
        raise AssertionError("autotest cruz")
    if _dot((1, 2, 3), (4, 5, 6)) != 32:
        raise AssertionError("autotest dot")
    if _reducir_proyectivo((2, 1, 0), 2) != (0, 1, 0):
        raise AssertionError("autotest reducir")
    casos += 1

    lam, orb = _orbita_anharmonica(Fraction(7, 3))
    if lam != Fraction(4, 25) or len(orb) != 6:
        raise AssertionError("autotest orbita anharmonica")
    casos += 1

    toy = [("7/3", 7, 3, "toy", "+", Q._paridad(7, 3))]
    a_toy = _evaluar_todo(toy)
    if a_toy["puntos"] != 1:
        raise AssertionError("autotest evaluar puntos")
    for k, v in a_toy.items():
        if k.startswith("errores_") and v != 0:
            raise AssertionError("autotest evaluar error %s=%r" % (k, v))
    if (
        a_toy["rectas_distintas_totales"] != 90
        or a_toy["ternas_totales"] != 24
        or a_toy["chequeos_cr"] != 6
        or a_toy["casos_sombra"] <= 0
    ):
        raise AssertionError("autotest evaluar recuentos")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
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

    muestra, R_set, R_recip, S_set = _construir_muestra_28()
    previa_1494, previa_962, S26, S27 = _construir_previa_1494()
    agg = _evaluar_todo(muestra)

    # Condiciones de H_INCIDENCIA_PROYECTIVA_28.
    cond_inc = {
        "composicion_S28_272": bool(
            len(R_set) == 136
            and len(R_recip) == 136
            and len(S_set) == 272
            and len(muestra) == 272
            and len(R_set & R_recip) == 0
            and Counter(Q._paridad(p, q) for p, q in S_set) == {
                "numerador_par": 94,
                "denominador_par": 94,
                "ambos_impares": 84,
            }
            and sum(1 for _n, _p, _q, _o, s, _pa in muestra if s == "+") == 136
            and all(
                ("+" if p > 0 else "-") == s
                for _n, p, _q, _o, s, _pa in muestra
            )
        ),
        "S28_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S28_disjunta_previa_1494": bool(
            len(previa_1494) == 1494
            and len(S_set & previa_1494) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
            and len(S_set & S27) == 0
        ),
        "clases_16_en_todos": bool(
            agg["errores_clases"] == 0
            and agg["puntos"] == N_PUNTOS_ESPERADO
            and agg["clases_totales"] == CLASES_ESPERADAS
            and agg["o1_total"] == O1_ESPERADO
            and agg["o2_total"] == O2_ESPERADO
        ),
        "ricas_fijas_tam_y_composicion": bool(
            agg["errores_rica_tam"] == 0
            and agg["errores_rica_composicion"] == 0
        ),
        "incidencia_puntos_ricas_3_y_1": bool(
            agg["errores_incidencia_ricas"] == 0
            and agg["incidencias_ricas_totales"] == INC_RICAS_ESPERADAS
        ),
        "o2_sin_tres_colineales": bool(
            agg["errores_o2_colineales"] == 0
        ),
        "rectas_90_y_hist_pesos": bool(
            agg["errores_rectas_90"] == 0
            and agg["errores_hist_pesos"] == 0
            and agg["errores_ricas_conjunto"] == 0
            and agg["rectas_distintas_totales"] == RECTAS_ESPERADAS
            and agg["rectas_simples_totales"] == SIMPLES_ESPERADAS
        ),
        "rectas_con_4_o_2_puntos": bool(
            agg["errores_tam_lineas"] == 0
            and agg["errores_peso_vs_puntos"] == 0
        ),
        "ternas_24_solo_ricas": bool(
            agg["errores_ternas"] == 0
            and agg["ternas_totales"] == TERNAS_ESPERADAS
        ),
        "recuentos_geometria": bool(
            agg["rectas_ricas_totales"] == RICAS_ESPERADAS
            and agg["pares_totales"] == PARES_ESPERADOS
        ),
    }
    veredicto_inc = (
        "H_INCIDENCIA_PROYECTIVA_28_VERIFICADA"
        if all(cond_inc.values())
        else "H_INCIDENCIA_PROYECTIVA_28_REFUTADA"
    )

    # Condiciones de H_RAZON_CRUZADA_28.
    cond_cr = {
        "parametros_pm1_pma": bool(
            agg["errores_parametros"] == 0
            and agg["chequeos_parametros"] == CHEQUEOS_CR_ESPERADOS
        ),
        "cr_en_orbita_anharmonica": bool(
            agg["errores_cr"] == 0
            and agg["chequeos_cr"] == CHEQUEOS_CR_ESPERADOS
        ),
        "orbita_tamano_6": bool(
            agg["errores_orbita_tam"] == 0
            and agg["chequeos_orbita"] == CHEQUEOS_ORBITA_ESPERADOS
        ),
        "invarianza_signo_reciproco": bool(
            agg["errores_invarianza"] == 0
            and agg["chequeos_invarianza"] == CHEQUEOS_INVARIANZA_ESPERADOS
        ),
    }
    veredicto_cr = (
        "H_RAZON_CRUZADA_28_VERIFICADA"
        if all(cond_cr.values())
        else "H_RAZON_CRUZADA_28_REFUTADA"
    )

    # Condiciones de H_DUAL_INCIDENCIA_28.
    cond_dual = {
        "dual_pesos_6_6_y_1_84": bool(
            agg["errores_rectas_90"] == 0
            and agg["errores_hist_pesos"] == 0
            and agg["errores_ricas_conjunto"] == 0
        ),
        "lineas_duales_tam_9_o2_y_13_o1": bool(
            agg["errores_dual_tam"] == 0
        ),
        "clasificacion_dual_6_24_60": bool(
            agg["errores_dual_tipo"] == 0
            and agg["errores_dual_recuento"] == 0
            and agg["dual_tipos"] == {
                "o1 o1 o2 o2": DUAL_RICOS_ESPERADOS,
                "o1 o2": DUAL_O1O2_ESPERADOS,
                "o1 o1": DUAL_O1O1_ESPERADOS,
            }
        ),
        "incidencias_dual_192": bool(
            agg["errores_dual_incidencias"] == 0
            and agg["dual_incidencias_totales"] == DUAL_INC_TOTAL_ESPERADAS
        ),
        "recuentos_dual": bool(
            agg["dual_lineas_o2_totales"] == DUAL_LINEAS_O2_ESPERADAS
            and agg["dual_lineas_o1_totales"] == DUAL_LINEAS_O1_ESPERADAS
            and agg["dual_incidencias_o2_totales"] == DUAL_INC_O2_ESPERADAS
            and agg["dual_incidencias_o1_totales"] == DUAL_INC_O1_ESPERADAS
        ),
    }
    veredicto_dual = (
        "H_DUAL_INCIDENCIA_28_VERIFICADA"
        if all(cond_dual.values())
        else "H_DUAL_INCIDENCIA_28_REFUTADA"
    )

    # Condiciones de H_SOMBRA_REDUCCION_28.
    cond_sombra = {
        "sin_imagenes_nulas": bool(agg["errores_sombra_cero"] == 0),
        "categorias_en_tabla": bool(
            agg["errores_categoria_sombra"] == 0
        ),
        "particiones_por_categoria_0_errores": bool(
            agg["errores_sombra"] == 0 and agg["casos_sombra"] > 0
        ),
    }
    veredicto_sombra = (
        "H_SOMBRA_REDUCCION_28_VERIFICADA"
        if all(cond_sombra.values())
        else "H_SOMBRA_REDUCCION_28_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    salida = {
        "probe": "probe_conexiones28_z12",
        "motor": {
            "importado": "probe_conexiones27_z12.py",
            "sha256_p27": p27_sha,
            "sha256_p27_esperado": P27_SHA_ESPERADO,
            "sha256_p26": p26_sha,
            "sha256_p26_esperado": P26_SHA_ESPERADO,
            "sha256_comun": comun_sha,
            "sha256_comun_esperado": COMUN_SHA_ESPERADO,
            "nota": (
                "P28 importa P27 (que importa P26 y este solo importa "
                "comun.py); no importa P6/P7/P14/P17/P19/P20/P21/P22/P23/"
                "P25."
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
            "S_interseccion_previa_1494": int(len(S_set & previa_1494)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
            "S_interseccion_S27": int(len(S_set & S27)),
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
                "1<=q<=10, 166<=|p|<=176, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
        },
        "definiciones": {
            "H_INCIDENCIA_PROYECTIVA_28": (
                "V(a) da 16 puntos en P^2: o1=12, o2=4; seis rectas ricas "
                "fijas RICH con 2 o2 y 2 o1 cada una; cada o2 en 3 ricas y "
                "cada o1 en 1; 90 rectas (6 ricas de 4 puntos con peso 6 y "
                "84 simples de 2 puntos con peso 1); 24 ternas colineales "
                "solo en las ricas; recuentos globales pre-registrados."
            ),
            "H_RAZON_CRUZADA_28": (
                "Parametro t en cada recta rica (x/y, z/x o y/x segun la "
                "recta); los cuatro valores son {1,-1,a,-a}; la razon "
                "cruzada ordenada pertenece a la orbita anharmonica O(lambda) "
                "de lambda=((a-1)/(a+1))^2, de tamano 6, invariante bajo "
                "a->-a y a->1/a."
            ),
            "H_DUAL_INCIDENCIA_28": (
                "Las 90 rectas como 90 puntos duales: pesos de pares 6 para "
                "las 6 ricas y 1 para las 84 simples; rectas duales de o2 "
                "con 9 puntos y de o1 con 13; tipos duales 6 ricos "
                "(o1,o1,o2,o2), 24 simples (o1,o2), 60 simples (o1,o1); "
                "recuentos globales pre-registrados."
            ),
            "H_SOMBRA_REDUCCION_28": (
                "Reduccion de los 16 representantes primitivos modulo cada "
                "primo de frontera ell y particion por imagen proyectiva en "
                "P^2(F_ell): tabla exacta de multiplicidades segun ell=2 y "
                "paridad, o ell impar dividiendo p, q, p-q o p+q."
            ),
        },
        "h_incidencia_proyectiva_28": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_inc.items())
            },
            "veredicto": veredicto_inc,
            "agregado": {
                "puntos": agg["puntos"],
                "clases_totales": agg["clases_totales"],
                "o1_total": agg["o1_total"],
                "o2_total": agg["o2_total"],
                "rectas_ricas_totales": agg["rectas_ricas_totales"],
                "rectas_simples_totales": agg["rectas_simples_totales"],
                "rectas_distintas_totales": agg["rectas_distintas_totales"],
                "pares_totales": agg["pares_totales"],
                "incidencias_ricas_totales": agg["incidencias_ricas_totales"],
                "ternas_totales": agg["ternas_totales"],
                "errores_clases": agg["errores_clases"],
                "errores_rica_tam": agg["errores_rica_tam"],
                "errores_rica_composicion": agg["errores_rica_composicion"],
                "errores_incidencia_ricas": agg["errores_incidencia_ricas"],
                "errores_o2_colineales": agg["errores_o2_colineales"],
                "errores_rectas_90": agg["errores_rectas_90"],
                "errores_hist_pesos": agg["errores_hist_pesos"],
                "errores_ricas_conjunto": agg["errores_ricas_conjunto"],
                "errores_tam_lineas": agg["errores_tam_lineas"],
                "errores_peso_vs_puntos": agg["errores_peso_vs_puntos"],
                "errores_ternas": agg["errores_ternas"],
                "recuentos_esperados": {
                    "puntos": N_PUNTOS_ESPERADO,
                    "clases": CLASES_ESPERADAS,
                    "o1": O1_ESPERADO,
                    "o2": O2_ESPERADO,
                    "rectas_ricas": RICAS_ESPERADAS,
                    "rectas_simples": SIMPLES_ESPERADAS,
                    "rectas_distintas": RECTAS_ESPERADAS,
                    "pares": PARES_ESPERADOS,
                    "incidencias_ricas": INC_RICAS_ESPERADAS,
                    "ternas": TERNAS_ESPERADAS,
                },
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_razon_cruzada_28": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_cr.items())
            },
            "veredicto": veredicto_cr,
            "agregado": {
                "chequeos_parametros": agg["chequeos_parametros"],
                "errores_parametros": agg["errores_parametros"],
                "chequeos_cr": agg["chequeos_cr"],
                "errores_cr": agg["errores_cr"],
                "chequeos_orbita": agg["chequeos_orbita"],
                "errores_orbita_tam": agg["errores_orbita_tam"],
                "chequeos_invarianza": agg["chequeos_invarianza"],
                "errores_invarianza": agg["errores_invarianza"],
                "recuentos_esperados": {
                    "chequeos_parametros": CHEQUEOS_CR_ESPERADOS,
                    "chequeos_cr": CHEQUEOS_CR_ESPERADOS,
                    "chequeos_orbita": CHEQUEOS_ORBITA_ESPERADOS,
                    "chequeos_invarianza": CHEQUEOS_INVARIANZA_ESPERADOS,
                },
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_dual_incidencia_28": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_dual.items())
            },
            "veredicto": veredicto_dual,
            "agregado": {
                "dual_tipos": agg["dual_tipos"],
                "dual_lineas_o2_totales": agg["dual_lineas_o2_totales"],
                "dual_lineas_o1_totales": agg["dual_lineas_o1_totales"],
                "dual_incidencias_o2_totales": agg["dual_incidencias_o2_totales"],
                "dual_incidencias_o1_totales": agg["dual_incidencias_o1_totales"],
                "dual_incidencias_totales": agg["dual_incidencias_totales"],
                "errores_dual_tam": agg["errores_dual_tam"],
                "errores_dual_tipo": agg["errores_dual_tipo"],
                "errores_dual_recuento": agg["errores_dual_recuento"],
                "errores_dual_incidencias": agg["errores_dual_incidencias"],
                "recuentos_esperados": {
                    "dual_lineas_o2": DUAL_LINEAS_O2_ESPERADAS,
                    "dual_lineas_o1": DUAL_LINEAS_O1_ESPERADAS,
                    "dual_incidencias_o2": DUAL_INC_O2_ESPERADAS,
                    "dual_incidencias_o1": DUAL_INC_O1_ESPERADAS,
                    "dual_incidencias_total": DUAL_INC_TOTAL_ESPERADAS,
                    "dual_ricos": DUAL_RICOS_ESPERADOS,
                    "dual_simples_o1o2": DUAL_O1O2_ESPERADOS,
                    "dual_simples_o1o1": DUAL_O1O1_ESPERADOS,
                },
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_sombra_reduccion_28": {
            "condiciones": {
                k: bool(v) for k, v in sorted(cond_sombra.items())
            },
            "veredicto": veredicto_sombra,
            "tabla_esperada": {
                k: [list(x) for x in v] for k, v in sorted(EXP_SOMBRA.items())
            },
            "agregado": {
                "casos_sombra": agg["casos_sombra"],
                "casos_por_categoria": agg["sombra_casos_por_categoria"],
                "patrones_observados": agg["sombra_obs"],
                "errores_sombra": agg["errores_sombra"],
                "errores_sombra_cero": agg["errores_sombra_cero"],
                "errores_categoria_sombra": agg["errores_categoria_sombra"],
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_INCIDENCIA_PROYECTIVA_28: V(a) se lee como una "
                    "configuracion de 16 puntos en P^2 con seis rectas ricas "
                    "fijas (2 o2 + 2 o1 cada una), 90 rectas distintas y 24 "
                    "ternas colineales, todas en las ricas."
                ),
                (
                    "H_RAZON_CRUZADA_28: en cada recta rica los parametros "
                    "son {1,-1,a,-a}; la razon cruzada ordenada cae en la "
                    "orbita anharmonica de lambda=((a-1)/(a+1))^2, de "
                    "tamano 6, invariante bajo -a y 1/a."
                ),
                (
                    "H_DUAL_INCIDENCIA_28: la configuracion dual de 90 "
                    "puntos tiene pesos 6/1, lineas duales de 9 puntos para "
                    "o2 y 13 para o1, y tipos 6 ricos, 24 simples o1-o2 y "
                    "60 simples o1-o1."
                ),
                (
                    "H_SOMBRA_REDUCCION_28: la reduccion modulo cada primo "
                    "de frontera produce particiones proyectivas exactas "
                    "dependientes solo de si ell=2 (paridad) o ell impar "
                    "divide p, q, p-q o p+q."
                ),
            ],
            "lectura": (
                "La lectura abre una dimension proyectiva nueva: la "
                "incidencia en P^2, su dual, la razon cruzada anharmonica "
                "en P^1 y las sombras proyectivas modulo primos de frontera. "
                "Las leyes se confirman o refutan exclusivamente sobre S28; "
                "no se afirma equivalencia con otras geometrias ni se "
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
                "S28: R=136, R^R=136, S=272, disjunta de 962 previos, "
                "S26 (256) y S27 (276); union previa 1494."
            ),
            "H_INCIDENCIA_PROYECTIVA_28: " + veredicto_inc + ".",
            "H_RAZON_CRUZADA_28: " + veredicto_cr + ".",
            "H_DUAL_INCIDENCIA_28: " + veredicto_dual + ".",
            "H_SOMBRA_REDUCCION_28: " + veredicto_sombra + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones28_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_INCIDENCIA_PROYECTIVA_28:", veredicto_inc)
    print("H_RAZON_CRUZADA_28:", veredicto_cr)
    print("H_DUAL_INCIDENCIA_28:", veredicto_dual)
    print("H_SOMBRA_REDUCCION_28:", veredicto_sombra)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
