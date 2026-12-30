#!/usr/bin/env python3
"""
probe_conexiones27_z12.py — vigesima septima ronda de tests de Pestana 3 (Z12).

EXPLORACION NUEVA CON PRE-REGISTRO; NO ES REPLICA DE CONTROL.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. No modifica probe_conexiones26_z12.py ni su recibo.
Solo escribe resultados/probe_conexiones27_z12.json.

Motor: se importa probe_conexiones26_z12 (SHA-256 documentado y verificado
contra el valor congelado), que a su vez reimplementa localmente geometria,
aritmetica Z[phi], valoraciones, etiquetas, ideales y formulas, y solo
importa comun.py. No se importan P6/P7/P14/P17/P19/P20/P21/P22/P23/P25.
Esta ronda usa el motor ya validado para medir leyes nuevas; no reproduce
la replica de control 120/600 de probe 26.

PRE-REGISTRO (fijado antes de medir S27; tambien en el JSON):

  [Motivacion y estatus]
  Probe 26 dejo abierta la estructura de contenidos locales de los
  representantes crudos: los 4 representantes de la orbita
  o2 = Orbita_Td(-2q,-2q,-2q) tienen contenido local positivo en los
  primos que dividen 2q, mientras que los 12 de
  o1 = Orbita_Td(p,q,q) tienen contenido 0. Esa observacion se uso solo
  como fuente exploratoria para formular las leyes nuevas de este probe.
  Ningunas mediciones de P26 se presentan como confirmacion: la
  confirmacion se hace exclusivamente sobre una muestra fresca S27 que no
  se mide antes de fijar este pre-registro.

  [Muestra fresca S27]
    R = { p/q : 1 <= q <= 10, 155 <= |p| <= 165, gcd(|p|,q)=1,
              a = p/q en D }
  con ambos signos en p; R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p,q) -> (q,p) si p>0 y -> (-q,-p) si p<0. S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 138, |R^R| = 138, R interseccion R^R = vacio, |S| = 276;
    S cerrada por reciprocidad y por signo;
    paridades: numerador_par = 92, denominador_par = 92,
               ambos_impares = 92;
    signos: S+ = 138, S- = 138.
  Prediccion de frescura: S27 es disjunta de la cadena cerrada previa
  (962 puntos de P1..P23) y de S26 (256 puntos), union 1218.

  [Grupo de frontera D4]
  Sea B = {0, 1, -1, infinito} = P^1(Q) \\ D. Sea G el grupo de
  transformaciones de Mobius con matriz entera primitiva que fijan B
  como conjunto; |G| = 8. Se genera con
    C = [[1,-1],[1,1]]  y  N = [[-1,0],[0,1]]
  y contiene las ocho matrices (normalizadas salvo signo global):
    (1,0,0,1), (1,0,0,-1), (0,1,1,0), (0,1,-1,0),
    (1,-1,1,1), (1,-1,-1,-1), (1,1,-1,1), (1,1,1,-1).
  Para g = [[a,b],[c,d]] y a = p/q en D, g(a) =
  (a p + b q)/(c p + d q), reducido a enteros coprimos con denominador
  positivo; todas las imagenes de S27 deben caer en D.

  [H_CONTENIDO_ORBITA_27]
  Para cada a=p/q de S27, V(a) = to4(z16_coords(p,q)) tiene 16 clases
  proyectivas que se parten en o1 (12 clases, Orbita_Td(p,q,q)) y o2
  (4 clases, Orbita_Td(-2q,-2q,-2q)). Para cada primo de frontera ell
  de Q = |p q (p+q)(p-q)| y cada rama rho | ell (una si ell es inerte o
  ramificado; dos si ell es partido), sea c_rho(u) el contenido local
  (_contenido_gen) del representante canonico de la clase u.
  Predicciones:
    (C1) Las 12 clases de o1 tienen c_rho = 0 en todas las ramas.
    (C2) Las 4 clases de o2 tienen el mismo contenido c_rho; c_rho = 0
         si ell no divide 2q; si ell | 2q, entonces
           c_rho = v_ell(2q)       si ell != 5,
           c_rho = 2 * v_5(2q)     si ell = 5 (ramificado).
    (C3) Histograma global de clases con contenido >0 por (tipo, valor):
           inerte:1 = 1408, inerte:2 = 232, inerte:3 = 112,
           inerte:4 = 72,   inerte:6 = 32,
           partido:1 = 368, ramificado:2 = 232;
           total clases con contenido >0 = 2456.

  [H_NORMALIZACION_OBSTRUCCION_27]
  Para cada punto a, cada primo de frontera ell y cada rama rho:
  sea c_i = c_rho(u_i) para las 16 clases; normalicese cada representante
  dividiendo por el uniformizador local elevado a c_i (division entera
  por ell^c_i en ramas inerte/partido; c_i veces por pi=phi-1 en la rama
  ramificada). Sean l_i^(k) las etiquetas proyectivas normalizadas en
  nivel k, y para cada par i<j sea
    d_rho(i,j) = min_{m_ij != 0} v_rho(m_ij)
  sobre los menores 2x2 no nulos de los representantes originales, y
    d*_rho(i,j) = d_rho(i,j) - c_i - c_j.
  Predicciones:
    (N1) d*_rho(i,j) >= 0 para todo par y toda rama.
    (N2) Las etiquetas normalizadas k=1 son no nulas y, para todo par,
         l_i^(1) = l_j^(1)  <=>  d*_rho(i,j) >= 1 (0 discrepancias).
    (N3) Entre los pares con ambas clases en o2, el unico caso con
         d*_rho > 0 es la rama inerte ell=2, y alli d*_rho = 1 para los
         6 pares de las 4 clases; en toda otra rama/primo, d*_rho = 0
         para los 6 pares o2-o2. Recuentos globales: 1656 pares o2-o2
         con d* > 0 (todos en ell=2, todos d*=1) y 9912 pares o2-o2
         con d*=0 en el resto de las ramas.
    (N4) En ell=2, para cada punto las 4 clases o2 normalizadas tienen
         la misma etiqueta k=1 y 4 etiquetas distintas en k=2.
    Se predice ademas que el numero total de chequeos par-rama (120
    pares por rama) es 231360 y el total de chequeos o2-o2 por rama es
    11568.

  [H_SIMETRIA_D4_27]
  Para todo a=p/q de S27 y toda g en G:
    (S1) Frontera propia invariante: el conjunto de primos de Q(g(a))
         coincide con el de Q(a).
    (S2) Para todo primo impar ell de la frontera,
         k_ell(g(a)) = k_ell(a).
    (S3) Escala de Q:
           |det g| = 1  => Q(g(a)) = Q(a);
           |det g| = 2  => Q(g(a)) = 4 Q(a) si p,q no son ambos
                          impares, y Q(a)/4 si p,q son ambos impares.
    (S4) Desplazamiento de k_2: con p,q coprimos,
           g en {(1,0,0,1),(1,0,0,-1)}: Delta k2 = 0;
           g en {(0,1,1,0),(0,1,-1,0)}:
             Delta k2 = +1 si p par, -1 si q par, 0 si ambos impares;
           g en {(1,-1,1,1),(1,-1,-1,-1)}:
             Delta k2 = +1 si ambos impares y p*q = 3 mod 4,
                       -1 si q par, 0 si p par o ambos impares con
                       p*q = 1 mod 4;
           g en {(1,1,-1,1),(1,1,1,-1)}:
             Delta k2 = +1 si ambos impares y p*q = 1 mod 4,
                       -1 si q par, 0 si p par o ambos impares con
                       p*q = 3 mod 4.
         (No se afirma invariancia de L_propia bajo D4.)

  [Criterio de veredicto]
  Cada hipotesis es VERIFICADA solo si todas sus condiciones se cumplen
  con 0 errores y los recuentos exactos coinciden; en otro caso es
  REFUTADA y se informan las condiciones falsas sin alterar este
  pre-registro.

Veredictos:
    H_CONTENIDO_ORBITA_27_VERIFICADA / _REFUTADA
    H_NORMALIZACION_OBSTRUCCION_27_VERIFICADA / _REFUTADA
    H_SIMETRIA_D4_27_VERIFICADA / _REFUTADA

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
from math import gcd

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "probe_conexiones27_z12.json")
sys.path.insert(0, ROOT)

import probe_conexiones26_z12 as Q

P26_SHA_ESPERADO = (
    "957c922c04692f269ca1a1881344195c2637e9236f7b47865f79b586489964d7"
)
COMUN_SHA_ESPERADO = (
    "442d29c052dc975e4b8dacae88d94a8b2e18b7ae82177f552da4948192107bb6"
)

CONTENIDO_HIST_ESPERADO = {
    "inerte:1": 1408,
    "inerte:2": 232,
    "inerte:3": 112,
    "inerte:4": 72,
    "inerte:6": 32,
    "partido:1": 368,
    "ramificado:2": 232,
}

TOTAL_PAR_RAMA_ESPERADO = 231360
TOTAL_O2O2_RAMA_ESPERADO = 11568
O2O2_POS_ESPERADO = 1656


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


def _construir_muestra_27():
    R = set()
    for q in range(1, 11):
        for p in list(range(-165, -154)) + list(range(155, 166)):
            if gcd(abs(p), q) != 1:
                continue
            if not Q._en_dominio(p, q):
                raise AssertionError("punto de R27 fuera de D")
            R.add((int(p), int(q)))
    R_recip = set(Q._reciproco(p, q) for p, q in R)
    if R & R_recip:
        raise AssertionError("R27 y R27^R no disjuntos")
    S = R | R_recip
    if len(S) != len(R) + len(R_recip):
        raise AssertionError("tamano inesperado de S27")
    for p, q in S:
        if Q._reciproco(p, q) not in S:
            raise AssertionError("S27 no cerrada por reciprocidad")
        if (-p, q) not in S:
            raise AssertionError("S27 no cerrada por signo")
        if not Q._en_dominio(p, q):
            raise AssertionError("S27 fuera de D")
    muestra = []
    for p, q in sorted(S):
        origen = "R" if (p, q) in R else "R_reciproco"
        signo = "+" if p > 0 else "-"
        muestra.append(
            (Q._nombre_racional(p, q), int(p), int(q), origen, signo,
             Q._paridad(p, q))
        )
    return muestra, R, R_recip, S


def _construir_previa_1218():
    previa_962, etapas = Q._construir_previa_962()
    _m26, _R26, _R26r, S26 = Q._construir_muestra_26()
    if len(previa_962) != 962:
        raise AssertionError("previa_962 inesperada")
    if len(S26) != 256:
        raise AssertionError("S26 inesperada")
    if previa_962 & S26:
        raise AssertionError("previa_962 y S26 no disjuntas")
    return previa_962 | S26, previa_962, S26, etapas


# ---------------------------------------------------------------------------
# Grupo D4 de la frontera B y transformaciones
# ---------------------------------------------------------------------------
def _matmul(m1, m2):
    a, b, c, d = m1
    e, f, g, h = m2
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def _norm_matriz(m):
    g = 0
    for x in m:
        g = gcd(g, abs(x))
    if g > 1:
        m = tuple(x // g for x in m)
    for x in m:
        if x != 0:
            if x < 0:
                m = tuple(-y for y in m)
            break
    return m


def _evaluar_mobius_en_B(m, x):
    a, b, c, d = m
    if x is None:
        if c == 0:
            return None
        return Fraction(a, c)
    den = c * x + d
    if den == 0:
        return None
    return Fraction(a * x + b, den)


def _grupo_d4():
    C = (1, -1, 1, 1)
    N = (-1, 0, 0, 1)
    ident = (1, 0, 0, 1)
    grupo = {ident}
    cola = [ident]
    while cola:
        m = cola.pop()
        for gen in (C, N):
            n = _norm_matriz(_matmul(gen, m))
            if n not in grupo:
                grupo.add(n)
                cola.append(n)
    B = [Fraction(0), Fraction(1), Fraction(-1), None]
    preserva = True
    for m in grupo:
        imagenes = set(_evaluar_mobius_en_B(m, x) for x in B)
        if imagenes != set(B):
            preserva = False
    return sorted(grupo), bool(preserva)


def _aplicar_mobius(m, p, q):
    a, b, c, d = m
    num = a * p + b * q
    den = c * p + d * q
    if den == 0:
        return None
    if den < 0:
        num = -num
        den = -den
    g = gcd(abs(num), abs(den))
    num //= g
    den //= g
    return (int(num), int(den))


def _delta_k2_esperado(m, p, q):
    if m in ((1, 0, 0, 1), (1, 0, 0, -1)):
        return 0
    if m in ((0, 1, 1, 0), (0, 1, -1, 0)):
        if p % 2 == 0:
            return 1
        if q % 2 == 0:
            return -1
        return 0
    if m in ((1, -1, 1, 1), (1, -1, -1, -1)):
        if p % 2 == 0:
            return 0
        if q % 2 == 0:
            return -1
        return 1 if (p * q) % 4 == 3 else 0
    if m in ((1, 1, -1, 1), (1, 1, 1, -1)):
        if p % 2 == 0:
            return 0
        if q % 2 == 0:
            return -1
        return 1 if (p * q) % 4 == 1 else 0
    raise AssertionError("matriz fuera de D4: %s" % (m,))


def _dividir_contenido(u, ell, r0, c):
    c = int(c)
    if c == 0:
        return u
    if c < 0:
        raise AssertionError("contenido negativo")
    if Q._tipo_primo(ell) == "ramificado":
        out = u
        for _ in range(c):
            out = tuple(
                Q._div_pi_z(x) if x != (0, 0) else (0, 0) for x in out
            )
        return out
    den = ell ** c
    out = []
    for a, b in u:
        if a % den != 0 or b % den != 0:
            raise AssertionError("division entera fallida por contenido")
        out.append((a // den, b // den))
    return tuple(out)


# ---------------------------------------------------------------------------
# Evaluacion de contenido y normalizacion
# ---------------------------------------------------------------------------
def _evaluar_contenido_normalizacion(muestra):
    agg = {
        "puntos": 0,
        "clases_totales": 0,
        "o1_total": 0,
        "o2_total": 0,
        "errores_orbita": 0,
        "errores_o1_cero": 0,
        "errores_o2_constante": 0,
        "errores_formula_contenido": 0,
        "contenido_hist": Counter(),
        "contenido_no_cero": 0,
        "ramas_totales": 0,
        "pares_rama": 0,
        "o2o2_rama": 0,
        "errores_dn_negativo": 0,
        "errores_etiqueta_norm_vs_dn": 0,
        "errores_etiqueta_norm_cero": 0,
        "pares_etiqueta_igual": 0,
        "pares_dn_positivo": 0,
        "dn_hist": Counter(),
        "errores_o2o2_2_dp1": 0,
        "errores_o2o2_otro_dp0": 0,
        "o2o2_dn_positivo": 0,
        "o2o2_dn_hist": Counter(),
        "o2o2_pos_fuera_de_2": 0,
        "puntos_con_2": 0,
        "errores_o2_2_k1_no_igual": 0,
        "errores_o2_2_k2_no_4": 0,
        "ejemplos_error": [],
    }

    def ejemplo(tag, *datos):
        if len(agg["ejemplos_error"]) < 8:
            agg["ejemplos_error"].append([tag] + [int(x) if isinstance(x, int) else str(x) for x in datos])

    for nm, p, q, _origen, _signo, _paridad in muestra:
        agg["puntos"] += 1
        V = Q._to4(Q._z16_coords(p, q))
        MV = Q._reps_por_clave(V)
        claves = sorted(MV)
        reps = [MV[k] for k in claves]
        if len(reps) != 16:
            agg["errores_orbita"] += 1
            ejemplo("clases", p, q, len(reps))
            continue
        o1pts = Q._orbita_td((p, q, q))
        o2pts = Q._orbita_td((-2 * q, -2 * q, -2 * q))
        o1keys = set(Q._proj_qphi(x) for x in Q._to4(o1pts))
        o2keys = set(Q._proj_qphi(x) for x in Q._to4(o2pts))
        ckeys = set(claves)
        if (
            len(o1keys) != 12
            or len(o2keys) != 4
            or o1keys & o2keys
            or (o1keys | o2keys) != ckeys
        ):
            agg["errores_orbita"] += 1
            ejemplo("orbita", p, q, len(o1keys), len(o2keys))
        orb = ["o2" if k in o2keys else "o1" for k in claves]
        idx_o2 = [i for i, x in enumerate(orb) if x == "o2"]
        agg["clases_totales"] += len(reps)
        agg["o1_total"] += orb.count("o1")
        agg["o2_total"] += orb.count("o2")

        # Menores 2x2 no nulos por par (se reutilizan en todas las ramas).
        pares_nz = []
        for i in range(16):
            for j in range(i + 1, 16):
                nz = [
                    m for m in Q._menores_2x2(reps[i], reps[j])
                    if m != (0, 0)
                ]
                if not nz:
                    raise AssertionError("par proporcional en S27")
                pares_nz.append((i, j, nz))

        Qv = Q._Q(p, q)
        frontera = Q._factores_primos(Qv)
        for ell in frontera:
            tipo, _fg, ramas = Q._ramas_de_primo(ell)
            for cl, r0, _fr in ramas:
                agg["ramas_totales"] += 1
                conts = [int(Q._contenido_gen(u, ell, r0)) for u in reps]
                # C1: o1 con contenido 0.
                for i in range(16):
                    if orb[i] == "o1" and conts[i] != 0:
                        agg["errores_o1_cero"] += 1
                        ejemplo("o1cero", p, q, ell, cl, i, conts[i])
                # C2: o2 constante y formula.
                o2conts = [conts[i] for i in idx_o2]
                if len(set(o2conts)) != 1:
                    agg["errores_o2_constante"] += 1
                    ejemplo("o2const", p, q, ell, cl, str(sorted(set(o2conts))))
                if (2 * q) % ell == 0:
                    if ell == 5:
                        cexp = 2 * Q._v_ell(2 * q, 5)
                    else:
                        cexp = Q._v_ell(2 * q, ell)
                else:
                    cexp = 0
                for i in idx_o2:
                    if conts[i] != cexp:
                        agg["errores_formula_contenido"] += 1
                        ejemplo("cf", p, q, ell, cl, i, conts[i], cexp)
                for c in conts:
                    if c > 0:
                        agg["contenido_hist"]["%s:%d" % (tipo, c)] += 1
                        agg["contenido_no_cero"] += 1

                nreps = [
                    _dividir_contenido(reps[i], ell, r0, conts[i])
                    for i in range(16)
                ]
                lf1 = Q._funcion_etiqueta(ell, r0, 1)
                labs1 = [lf1(u) for u in nreps]
                for i in range(16):
                    if labs1[i] == ("0",):
                        agg["errores_etiqueta_norm_cero"] += 1
                        ejemplo("labcero", p, q, ell, cl, i)

                if ell == 2 and len(ramas) == 1:
                    agg["puntos_con_2"] += 1
                    o2labs1 = [labs1[i] for i in idx_o2]
                    if len(set(o2labs1)) != 1:
                        agg["errores_o2_2_k1_no_igual"] += 1
                        ejemplo("o2k1", p, q, ell)
                    lf2 = Q._funcion_etiqueta(ell, r0, 2)
                    o2labs2 = [lf2(nreps[i]) for i in idx_o2]
                    if len(set(o2labs2)) != 4:
                        agg["errores_o2_2_k2_no_4"] += 1
                        ejemplo("o2k2", p, q, ell, len(set(o2labs2)))

                for i, j, nz in pares_nz:
                    agg["pares_rama"] += 1
                    d = int(Q._val_min_menores(nz, ell, r0))
                    dp = d - conts[i] - conts[j]
                    agg["dn_hist"][dp] += 1
                    if dp < 0:
                        agg["errores_dn_negativo"] += 1
                        ejemplo("dnneg", p, q, ell, cl, i, j, dp)
                    eq = bool(labs1[i] == labs1[j])
                    if eq:
                        agg["pares_etiqueta_igual"] += 1
                    if dp > 0:
                        agg["pares_dn_positivo"] += 1
                    if eq != (dp > 0):
                        agg["errores_etiqueta_norm_vs_dn"] += 1
                        ejemplo("eqdn", p, q, ell, cl, i, j, eq, dp)
                    if orb[i] == "o2" and orb[j] == "o2":
                        agg["o2o2_rama"] += 1
                        agg["o2o2_dn_hist"][dp] += 1
                        if dp > 0:
                            agg["o2o2_dn_positivo"] += 1
                            if ell != 2:
                                agg["o2o2_pos_fuera_de_2"] += 1
                        if ell == 2:
                            if dp != 1:
                                agg["errores_o2o2_2_dp1"] += 1
                                ejemplo("o2dp2", p, q, ell, cl, i, j, dp)
                        else:
                            if dp != 0:
                                agg["errores_o2o2_otro_dp0"] += 1
                                ejemplo("o2dpotro", p, q, ell, cl, i, j, dp)

    agg["contenido_hist"] = dict(
        (k, int(v)) for k, v in sorted(agg["contenido_hist"].items())
    )
    agg["dn_hist"] = {
        str(int(k)): int(v) for k, v in sorted(agg["dn_hist"].items())
    }
    agg["o2o2_dn_hist"] = {
        str(int(k)): int(v) for k, v in sorted(agg["o2o2_dn_hist"].items())
    }
    return agg


# ---------------------------------------------------------------------------
# Evaluacion de simetria D4
# ---------------------------------------------------------------------------
def _evaluar_simetria(muestra, grupo):
    por_matriz = {}
    total = {
        "aplicaciones": 0,
        "errores_imagen_fuera_D": 0,
        "errores_frontera": 0,
        "chequeos_k_impar": 0,
        "errores_k_impar": 0,
        "errores_Q": 0,
        "errores_k2": 0,
        "ejemplos_error": [],
    }
    for m in grupo:
        por_matriz[str(m)] = {
            "aplicaciones": 0,
            "errores_imagen_fuera_D": 0,
            "errores_frontera": 0,
            "chequeos_k_impar": 0,
            "errores_k_impar": 0,
            "errores_Q": 0,
            "errores_k2": 0,
            "delta_k2_hist": Counter(),
        }

    def ejemplo(tag, m, p, q, *datos):
        if len(total["ejemplos_error"]) < 8:
            total["ejemplos_error"].append(
                [tag, str(m), int(p), int(q)] + [str(x) for x in datos]
            )

    for _nm, p, q, _origen, _signo, _paridad in muestra:
        Q1 = Q._Q(p, q)
        F1 = set(Q._factores_primos(Q1))
        k2a = Q._k_unificado(p, q, 2)
        both_odd = (p % 2 == 1 and q % 2 == 1)
        for m in grupo:
            st = por_matriz[str(m)]
            st["aplicaciones"] += 1
            total["aplicaciones"] += 1
            img = _aplicar_mobius(m, p, q)
            if img is None or not Q._en_dominio(img[0], img[1]):
                st["errores_imagen_fuera_D"] += 1
                total["errores_imagen_fuera_D"] += 1
                ejemplo("fueraD", m, p, q, str(img))
                continue
            p2, q2 = img
            Q2 = Q._Q(p2, q2)
            F2 = set(Q._factores_primos(Q2))
            if F2 != F1:
                st["errores_frontera"] += 1
                total["errores_frontera"] += 1
                ejemplo("front", m, p, q, str(sorted(F1)), str(sorted(F2)))
            for ell in sorted(F1):
                if ell == 2:
                    continue
                st["chequeos_k_impar"] += 1
                total["chequeos_k_impar"] += 1
                if Q._k_unificado(p2, q2, ell) != Q._k_unificado(p, q, ell):
                    st["errores_k_impar"] += 1
                    total["errores_k_impar"] += 1
                    ejemplo("kodd", m, p, q, ell)
            det = abs(m[0] * m[3] - m[1] * m[2])
            if det == 1:
                Qexp = Q1
            elif det == 2:
                if both_odd:
                    if Q1 % 4 != 0:
                        raise AssertionError("Q no divisible por 4")
                    Qexp = Q1 // 4
                else:
                    Qexp = Q1 * 4
            else:
                raise AssertionError("determinante inesperado")
            if Q2 != Qexp:
                st["errores_Q"] += 1
                total["errores_Q"] += 1
                ejemplo("Q", m, p, q, Q1, Q2, Qexp)
            d2 = Q._k_unificado(p2, q2, 2) - k2a
            st["delta_k2_hist"][str(d2)] += 1
            if d2 != _delta_k2_esperado(m, p, q):
                st["errores_k2"] += 1
                total["errores_k2"] += 1
                ejemplo("k2", m, p, q, d2, _delta_k2_esperado(m, p, q))

    for k in por_matriz:
        por_matriz[k]["delta_k2_hist"] = {
            str(x): int(v)
            for x, v in sorted(
                ((int(kk), vv) for kk, vv in por_matriz[k]["delta_k2_hist"].items()),
                key=lambda t: t[0],
            )
        }
    return total, por_matriz


# ---------------------------------------------------------------------------
# Autotest sintetico
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    # 1. Muestra 27 y composicion fijada.
    muestra, R, Rr, S = _construir_muestra_27()
    if len(R) != 138 or len(Rr) != 138 or len(S) != 276 or len(muestra) != 276:
        raise AssertionError("autotest muestra 27")
    if len(R & Rr) != 0:
        raise AssertionError("autotest R27 interseccion")
    if Counter(Q._paridad(p, q) for p, q in S) != {
        "numerador_par": 92, "denominador_par": 92, "ambos_impares": 92
    }:
        raise AssertionError("autotest paridades 27")
    casos += 1

    # 2. Grupo D4 y accion.
    grupo, preserva = _grupo_d4()
    if len(grupo) != 8 or not preserva:
        raise AssertionError("autotest D4")
    if set(grupo) != {
        (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
        (1, -1, 1, 1), (1, -1, -1, -1), (1, 1, -1, 1), (1, 1, 1, -1),
    }:
        raise AssertionError("autotest D4 matrices")
    if _aplicar_mobius((1, -1, 1, 1), 7, 1) != (3, 4):
        raise AssertionError("autotest Mobius 7/1")
    if _aplicar_mobius((0, 1, 1, 0), -7, 1) != (-1, 7):
        raise AssertionError("autotest Mobius reciproco")
    if _delta_k2_esperado((1, -1, 1, 1), 7, 1) != 1:
        raise AssertionError("autotest delta k2 C")
    if _delta_k2_esperado((0, 1, 1, 0), 7, 1) != 0:
        raise AssertionError("autotest delta k2 recip")
    if _delta_k2_esperado((0, 1, 1, 0), 7, 2) != -1:
        raise AssertionError("autotest delta k2 recip q par")
    casos += 1

    # 3. Division por contenido en ramas inerte/partido y ramificada.
    u = ((9, 0), (0, 0), (0, 0), (0, 0))
    if Q._contenido_gen(u, 3, None) != 2:
        raise AssertionError("autotest contenido 3")
    v = _dividir_contenido(u, 3, None, 2)
    if v != ((1, 0), (0, 0), (0, 0), (0, 0)):
        raise AssertionError("autotest division 3")
    w = ((5, 0), (0, 0), (0, 0), (0, 0))
    if Q._contenido_gen(w, 5, None) != 2:
        raise AssertionError("autotest contenido 5")
    z = _dividir_contenido(w, 5, None, 2)
    if Q._contenido_gen(z, 5, None) != 0:
        raise AssertionError("autotest division pi^2")
    casos += 1

    # 4. Menores y formula local k.
    nz = [
        m for m in Q._menores_2x2(
            ((1, 0), (0, 0), (0, 0), (0, 0)),
            ((1, 0), (3, 0), (0, 0), (0, 0)),
        ) if m != (0, 0)
    ]
    if Q._val_min_menores(nz, 3, None) != 1:
        raise AssertionError("autotest menores 3")
    if Q._k_unificado(7, 1, 2) != 4 or Q._k_unificado(7, 1, 3) != 2:
        raise AssertionError("autotest k local")
    casos += 1

    # 5. Histograma de contenido pre-registrado suma 2456.
    if sum(CONTENIDO_HIST_ESPERADO.values()) != 2456:
        raise AssertionError("autotest hist contenido")
    if TOTAL_PAR_RAMA_ESPERADO - TOTAL_O2O2_RAMA_ESPERADO + 0 < 0:
        raise AssertionError("autotest recuentos")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    p26_sha = _sha256_archivo(os.path.join(ROOT, "probe_conexiones26_z12.py"))
    if p26_sha != P26_SHA_ESPERADO:
        raise SystemExit("SHA de probe 26 inesperado: %s" % p26_sha)
    comun_sha = _sha256_archivo(os.path.join(ROOT, "comun.py"))
    if comun_sha != COMUN_SHA_ESPERADO:
        raise SystemExit("SHA de comun.py inesperado: %s" % comun_sha)

    sellos_antes = Q._verificar_sellos()
    auto = _autotest()

    muestra, R_set, R_recip, S_set = _construir_muestra_27()
    previa_1218, previa_962, S26, _etapas = _construir_previa_1218()

    agg = _evaluar_contenido_normalizacion(muestra)
    grupo, preserva_B = _grupo_d4()
    sym_total, sym_por_matriz = _evaluar_simetria(muestra, grupo)

    # Condiciones de H_CONTENIDO_ORBITA_27.
    cond_contenido = {
        "composicion_S27_276": bool(
            len(R_set) == 138 and len(R_recip) == 138
            and len(S_set) == 276 and len(R_set & R_recip) == 0
            and len(muestra) == 276
            and Counter(Q._paridad(p, q) for p, q in S_set) == {
                "numerador_par": 92,
                "denominador_par": 92,
                "ambos_impares": 92,
            }
            and all(("+" if p > 0 else "-") == s for _n, p, _q, _o, s, _pa in muestra)
            and sum(1 for _n, p, _q, _o, s, _pa in muestra if s == "+") == 138
        ),
        "S27_cerrada_reciproco_signo": bool(
            all(Q._reciproco(p, q) in S_set for p, q in S_set)
            and all((-p, q) in S_set for p, q in S_set)
        ),
        "S27_disjunta_previa_1218": bool(
            len(previa_1218) == 1218
            and len(S_set & previa_1218) == 0
            and len(S_set & previa_962) == 0
            and len(S_set & S26) == 0
        ),
        "orbita_12_mas_4_en_todos": bool(
            agg["errores_orbita"] == 0
            and agg["puntos"] == 276
            and agg["clases_totales"] == 276 * 16
            and agg["o1_total"] == 276 * 12
            and agg["o2_total"] == 276 * 4
        ),
        "contenido_o1_cero": bool(agg["errores_o1_cero"] == 0),
        "contenido_o2_constante": bool(agg["errores_o2_constante"] == 0),
        "contenido_formula": bool(agg["errores_formula_contenido"] == 0),
        "hist_contenido_esperado": bool(
            agg["contenido_hist"] == CONTENIDO_HIST_ESPERADO
            and agg["contenido_no_cero"] == 2456
        ),
    }
    veredicto_contenido = (
        "H_CONTENIDO_ORBITA_27_VERIFICADA"
        if all(cond_contenido.values())
        else "H_CONTENIDO_ORBITA_27_REFUTADA"
    )

    # Condiciones de H_NORMALIZACION_OBSTRUCCION_27.
    cond_norm = {
        "dn_no_negativo": bool(agg["errores_dn_negativo"] == 0),
        "etiqueta_norm_no_cero": bool(
            agg["errores_etiqueta_norm_cero"] == 0
        ),
        "etiqueta_k1_igual_ssi_dn_positivo": bool(
            agg["errores_etiqueta_norm_vs_dn"] == 0
            and agg["pares_etiqueta_igual"] == agg["pares_dn_positivo"]
        ),
        "o2o2_positivo_solo_en_2_y_dn_1": bool(
            agg["errores_o2o2_2_dp1"] == 0
            and agg["errores_o2o2_otro_dp0"] == 0
            and agg["o2o2_pos_fuera_de_2"] == 0
            and agg["o2o2_dn_positivo"] == O2O2_POS_ESPERADO
        ),
        "o2_en_2_k1_igual_y_k2_cuatro": bool(
            agg["errores_o2_2_k1_no_igual"] == 0
            and agg["errores_o2_2_k2_no_4"] == 0
            and agg["puntos_con_2"] == 276
        ),
        "recuentos_par_rama": bool(
            agg["pares_rama"] == TOTAL_PAR_RAMA_ESPERADO
            and agg["o2o2_rama"] == TOTAL_O2O2_RAMA_ESPERADO
        ),
    }
    veredicto_norm = (
        "H_NORMALIZACION_OBSTRUCCION_27_VERIFICADA"
        if all(cond_norm.values())
        else "H_NORMALIZACION_OBSTRUCCION_27_REFUTADA"
    )

    # Condiciones de H_SIMETRIA_D4_27.
    cond_sym = {
        "grupo_D4_orden_8_preserva_B": bool(
            len(grupo) == 8 and preserva_B
        ),
        "todas_imagenes_en_D": bool(
            sym_total["errores_imagen_fuera_D"] == 0
            and sym_total["aplicaciones"] == 276 * 8
        ),
        "frontera_invariante": bool(
            sym_total["errores_frontera"] == 0
        ),
        "k_primos_impares_invariante": bool(
            sym_total["errores_k_impar"] == 0
            and sym_total["chequeos_k_impar"] > 0
        ),
        "escala_Q_formula": bool(sym_total["errores_Q"] == 0),
        "desplazamiento_k2_formula": bool(sym_total["errores_k2"] == 0),
    }
    veredicto_sym = (
        "H_SIMETRIA_D4_27_VERIFICADA"
        if all(cond_sym.values())
        else "H_SIMETRIA_D4_27_REFUTADA"
    )

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")

    # Limpiar histogramas internos ya serializados.
    agg_json = dict(agg)
    # Counter/dict ya convertidos por la funcion; ejemplos_error es lista.

    salida = {
        "probe": "probe_conexiones27_z12",
        "motor": {
            "importado": "probe_conexiones26_z12.py",
            "sha256_p26": p26_sha,
            "sha256_p26_esperado": P26_SHA_ESPERADO,
            "sha256_comun": comun_sha,
            "sha256_comun_esperado": COMUN_SHA_ESPERADO,
            "nota": (
                "P26 reimplementa localmente el motor y solo importa comun.py; "
                "esta ronda importa P26 y no importa P6/P7/P14/P17/P19/P20/"
                "P21/P22/P23/P25."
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
            "S_interseccion_previa_1218": int(len(S_set & previa_1218)),
            "S_interseccion_previa_962": int(len(S_set & previa_962)),
            "S_interseccion_S26": int(len(S_set & S26)),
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
                "1<=q<=10, 155<=|p|<=165, gcd(|p|,q)=1, p/q en D."
            ),
            "definicion_S": "R union R^R, reciproco normalizado con q'>0.",
        },
        "definiciones": {
            "H_CONTENIDO_ORBITA_27": (
                "o1=Orbita_Td(p,q,q) (12 clases), o2=Orbita_Td(-2q,-2q,-2q) "
                "(4 clases); contenido local por rama; C1 o1=0; C2 o2 "
                "constante y formula v_ell(2q) / 2v_5(2q) si ell|2q; C3 "
                "histograma global pre-registrado."
            ),
            "H_NORMALIZACION_OBSTRUCCION_27": (
                "c_i=contenido local de la clase i; dividir representante "
                "por uniformizador^c_i; d* = min v_rho(menores) - c_i - c_j; "
                "N1 d*>=0; N2 etiqueta normalizada k=1 igual <=> d*>=1; "
                "N3 solo o2-o2 en ell=2 tiene d*=1 (1656 pares), resto 9912 "
                "pares o2-o2 con d*=0; N4 en ell=2 las 4 o2 normalizadas "
                "comparten k=1 y se separan en k=2."
            ),
            "H_SIMETRIA_D4_27": (
                "G = Mobius enteras primitivas que fijan B={0,1,-1,inf}; "
                "|G|=8 generado por C=[1,-1;1,1] y N=[-1,0;0,1]; S1 "
                "frontera invariante; S2 k_ell invariante para ell impar; "
                "S3 Q(g(a))=Q(a) si |det|=1, y 4Q o Q/4 segun paridad si "
                "|det|=2; S4 tabla pre-registrada de Delta k2."
            ),
        },
        "h_contenido_orbita_27": {
            "condiciones": {k: bool(v) for k, v in sorted(cond_contenido.items())},
            "veredicto": veredicto_contenido,
            "agregado": {
                "puntos": agg["puntos"],
                "clases_totales": agg["clases_totales"],
                "o1_total": agg["o1_total"],
                "o2_total": agg["o2_total"],
                "ramas_totales": agg["ramas_totales"],
                "contenido_no_cero": agg["contenido_no_cero"],
                "contenido_hist": agg["contenido_hist"],
                "contenido_hist_esperado": CONTENIDO_HIST_ESPERADO,
                "errores_orbita": agg["errores_orbita"],
                "errores_o1_cero": agg["errores_o1_cero"],
                "errores_o2_constante": agg["errores_o2_constante"],
                "errores_formula_contenido": agg["errores_formula_contenido"],
                "ejemplos_error": agg["ejemplos_error"],
            },
        },
        "h_normalizacion_obstruccion_27": {
            "condiciones": {k: bool(v) for k, v in sorted(cond_norm.items())},
            "veredicto": veredicto_norm,
            "agregado": {
                "pares_rama": agg["pares_rama"],
                "o2o2_rama": agg["o2o2_rama"],
                "pares_etiqueta_igual": agg["pares_etiqueta_igual"],
                "pares_dn_positivo": agg["pares_dn_positivo"],
                "dn_hist": agg["dn_hist"],
                "o2o2_dn_positivo": agg["o2o2_dn_positivo"],
                "o2o2_dn_hist": agg["o2o2_dn_hist"],
                "o2o2_pos_fuera_de_2": agg["o2o2_pos_fuera_de_2"],
                "errores_dn_negativo": agg["errores_dn_negativo"],
                "errores_etiqueta_norm_vs_dn": agg["errores_etiqueta_norm_vs_dn"],
                "errores_etiqueta_norm_cero": agg["errores_etiqueta_norm_cero"],
                "errores_o2o2_2_dp1": agg["errores_o2o2_2_dp1"],
                "errores_o2o2_otro_dp0": agg["errores_o2o2_otro_dp0"],
                "errores_o2_2_k1_no_igual": agg["errores_o2_2_k1_no_igual"],
                "errores_o2_2_k2_no_4": agg["errores_o2_2_k2_no_4"],
                "puntos_con_2": agg["puntos_con_2"],
                "recuentos_esperados": {
                    "pares_rama": TOTAL_PAR_RAMA_ESPERADO,
                    "o2o2_rama": TOTAL_O2O2_RAMA_ESPERADO,
                    "o2o2_positivo": O2O2_POS_ESPERADO,
                },
            },
        },
        "h_simetria_d4_27": {
            "condiciones": {k: bool(v) for k, v in sorted(cond_sym.items())},
            "veredicto": veredicto_sym,
            "grupo": [list(m) for m in grupo],
            "agregado": sym_total,
            "por_matriz": sym_por_matriz,
        },
        "proposicion": {
            "tipo": "probe_exploratorio_con_pre_registro",
            "tesis": [
                (
                    "H_CONTENIDO_ORBITA_27: el contenido local de los "
                    "representantes canonicos de V(a) es un invariante de "
                    "orbita Td: nulo en o1 (12 clases) y soportado solo en "
                    "o2 (4 clases) en primos ell|2q, con valor v_ell(2q) "
                    "(o 2v_5(2q) en la rama ramificada)."
                ),
                (
                    "H_NORMALIZACION_OBSTRUCCION_27: normalizar por el "
                    "contenido local restaura la equivalencia etiqueta k=1 "
                    "<=> obstruccion residual d*>=1; el unico residuo "
                    "o2-o2 positivo es el colapso de las 4 clases en "
                    "ell=2 con d*=1, que se separan en k=2."
                ),
                (
                    "H_SIMETRIA_D4_27: el grupo de 8 transformaciones de "
                    "Mobius que fija la frontera B={0,1,-1,inf} preserva "
                    "la frontera de primos y los k_ell impares, y actua "
                    "con las leyes de escala pre-registradas sobre Q y k_2."
                ),
            ],
            "lectura": (
                "Las tres leyes son nuevas respecto de probe 26 y se "
                "confirman o refutan exclusivamente sobre S27. La lectura "
                "es estructural: contenido como invariante de orbita, "
                "obstruccion normalizada por contenido y familia D4 de "
                "simetrias de la frontera. No se afirma que L_propia sea "
                "D4-invariante ni se publica nada."
            ),
            "alcance_editorial": (
                "No se modifica NOTA_2ADICO.md, SHA256SUMS.txt, "
                "custodia-toolkit ni recibos antiguos; no se anaden "
                "probes/recibos al manifiesto; no se integra 2.10/2.11; "
                "no se publica Faro/Cuerpo; no se cierra Pestana 3."
            ),
        },
        "conclusiones": [
            "S27: R=138, R^R=138, S=276, disjunta de 962 previos y de S26 (union 1218).",
            "H_CONTENIDO_ORBITA_27: " + veredicto_contenido + ".",
            "H_NORMALIZACION_OBSTRUCCION_27: " + veredicto_norm + ".",
            "H_SIMETRIA_D4_27: " + veredicto_sym + ".",
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir el resultado")

    print("=== probe_conexiones27_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_CONTENIDO_ORBITA_27:", veredicto_contenido)
    print("H_NORMALIZACION_OBSTRUCCION_27:", veredicto_norm)
    print("H_SIMETRIA_D4_27:", veredicto_sym)
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
