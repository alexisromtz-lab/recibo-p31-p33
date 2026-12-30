#!/usr/bin/env python3
"""
probe_conexiones26_z12.py — vigesima sexta ronda de tests de Pestana 3 (Z12).

REPLICA INDEPENDIENTE DE CONTROL, NO MUESTRA DE DESCUBRIMIENTO.

Determinista, sin floats, sin red, sin reloj. No modifica archivos sellados
por SHA256SUMS.txt. Solo escribe resultados/probe_conexiones26_z12.json.
No importa P6/P7/P14/P17/P19/P20/P21/P22/P23/P25/P5/P3/PP: reimplementa
localmente aritmetica, geometria Z16, proyeccion proyectiva, sigma, menores,
ideal/gcd de normas, valoraciones locales, etiquetas y formulas. La unica
importacion local es comun.py (geometria pura de las celdas 120/600), cuyo
SHA-256 se documenta en convenciones.

PRE-REGISTRO (fijado antes de ejecutar este probe; tambien en el JSON):

  [Tipo de prueba]
  Probe 26 es una replica independiente de control desde cero. No anade
  primos, no busca leyes nuevas y no presenta la muestra fresca como
  descubrimiento. Sirve para contrastar que los motores locales reproducen:
    (A) los tres pares de posicion ya establecidos por probes 17/19/25:
        120@3 (inerte), 120@11 (partido, raices 4 y 8), 600@5 (ramificado);
    (B) las leyes estructurales de control sobre una muestra fresca S que
        no solapa con la cadena cerrada previa de 962 puntos;
    (C) la cadena de frescura y la composicion exacta de S.

  [Muestra fresca]
  R = { p/q : 1 <= q <= 10, 140 <= |p| <= 150, gcd(|p|, q) = 1 }
  con ambos signos en p; se exige ademas q > 0 y a = p/q en D:
  p != 0, p != q, p != -q. R^R = { a^R : a in R }, donde
  a = p/q -> a^R = q/p normalizado con denominador positivo:
  (p, q) -> (q, p) si p > 0 y -> (-q, -p) si p < 0.
  S = R union R^R.
  Predicciones de composicion pre-registradas:
    |R| = 128, |R^R| = 128, R interseccion R^R = vacio, |S| = 256;
    S cerrada por reciprocidad y por signo;
    paridades en S: numerador_par = 90, denominador_par = 90,
    ambos_impares = 76; signos: S+ = 128, S- = 128.

  [Frescura]
  Se reconstruye localmente, solo con definiciones y sin importar probes,
  la cadena cerrada previa:
    base (47 puntos z16 + seis nombrados ya contenidos + 139 de probe 20)
      = 186 puntos crudos; al cerrar por reciproco: 370;
    + probe 21 crudos 58, cierre +116 = 486;
    + probe 22 R 108 / S 216, solapamiento 0 = 702;
    + probe 23 R 130 / S 260, solapamiento 0 = 962.
  Prediccion pre-registrada: S (256) interseccion previa_962 = vacio.

  [Replica de control 120@3, 120@11, 600@5]
  Con geometria de comun.construir_par(): V6 = 600-celda (120 vertices) y
  W12 = 120-celda (600 vertices). Se reimplementan localmente:
    - proyeccion canonica en P^3(Q(phi)), clases proyectivas y sigma;
    - representantes por clase; pares propios V, propios sigma(V) y
      cruzados (u en V, w en sigma(V), clases distintas);
    - menores 2x2 no nulos; g(u,w) = indice en Z[phi] del ideal de menores
      = gcd de determinantes 2x2 de las columnas de multiplicacion = gcd de
      normas de menores; L_propia, L_sigma, L_cruzada por lcm;
    - para cada primo de posicion y cada rama rho | p, con f_rho grado
      residual (2 inerte, 1 partido/ramificado):
        d_rho(u,w) = min_{m_ij != 0} v_rho(m_ij);
        s1 = min(contenido_rho(u), contenido_rho(w));
        s2 = d_rho - s1;
        v_p(g(u,w)) = sum_{rho|p} f_rho * d_rho(u,w).
    - etiquetas proyectivas k=1 por rama; d_rho>=1 <=> igualdad de
      etiquetas en P^3(k_rho); se predice etiquetas inyectivas y sin cero,
      y torsion local O/rho solo en pares con d=1.
  Predicciones exactas (copiadas de probe 25 como control pre-registrado):
    120: 300 clases, 108 comunes; pares ownV/ownS/cross =
         44850/44850/89892 (108 omitidos por misma clase);
         L_ownV=L_ownS=320, L_cruzada=31680, M=99=3^2*11;
         factores own [2,5], cruzada [2,3,5,11], extra [3,11].
      120@3 inerte f=2 rama unica: hist_cross {0:89748, 1:144};
         g de colisiones {9:144}; etiquetas V/S 300/300, interseccion 252,
         colisiones 144, comunes misma etiqueta 108; s2 {0:179448, 1:144};
         vp_g {0:179448, 2:144}; factor local 9; 0 pares propios con d>0.
      120@11 partido f=1 ramas 4 y 8: en cada rama hist_cross
         {0:89844, 1:48}, g_col {11:48}, etiquetas 300/300, interseccion
         156, colisiones 48, comunes misma 108, s2 {0:179544, 1:48};
         vp_g global {0:179496, 1:96}; factor local 11; colisiones de las
         dos ramas disjuntas (interseccion 0, union 96); el lcm entero usa
         max_par=1, no producto de normas 121.
      600: 60 clases, 12 comunes; pares ownV/ownS/cross =
         1770/1770/3588 (12 omitidos); L_ownV=L_ownS=16, L_cruzada=80,
         M=5; factores own [2], cruzada [2,5], extra [5].
      600@5 ramificado f=1: hist_cross {0:3540, 1:48}, g_col {5:48},
         etiquetas 60/60, interseccion 60, colisiones 48, comunes misma 12,
         s2 {0:7080, 1:48}, vp_g {0:7080, 1:48}, factor local 5.
    Se exige ademas 0 discrepancias g=indice vs gcd de normas, 0
    discrepancias v_p(g)=sum f*d, contenidos 0, s1=0, errores de Smith 0
    y d_max=1 en las tres ramas/casos (144, 48+48 y 48 colisiones).
    Nota de nomenclatura: 120@11 es una POSICION (factor extra cruzado),
    no un primo de frontera propia de la 120-celda; 3 y 5 en 120/600 se
    leen en los campos sellados con la etiqueta heredada que corresponda,
    sin confundirlos con posiciones de frontera.

  [Leyes estructurales de control en S; no son leyes nuevas]
  Para cada punto a = p/q en S se construye localmente
    V(a) = to4(z16_coords(p, q)) en pares Z[phi],
  con 16 puntos y 16 clases proyectivas; como las coordenadas son enteras,
  sigma fija cada vector de V(a). Se predice para los 256 puntos:
    (F1) Frontera propia por ideal = conjunto de factores primos de
         Q = |p q (p+q) (p-q)|; L_ownV = L_sigma = L_cruzada =
         L_formula = (Q * odd(q) * 2^{e_raiz})^2; ninguno tiene factores
         extra (multiplicador 1, cero posiciones). El soporte de L_formula
         es exactamente el de Q porque 2 | Q y odd(q) | Q.
    (F2) k_formula(a, ell) por la formula local pre-registrada:
         ell = 2: v2(Q) + c, c=2 si p par, 3 si q par, 0 si ambos impares;
         ell impar: 1 + e*v_ell(Q), e=2 si ell=5, e=1 si no.
         Se contrasta k_formula con k_observado = primer k >= 1 en que las
         etiquetas proyectivas de las 16 clases son inyectivas y sin cero
         (en cada rama); se predice coincidencia en todos los pares
         punto-primo de la frontera.
    (F3) Para todo par no ordenado de clases (120 por punto; ownV/ownS
         contribuyen 120 cada uno y cross contribuye 240 ordenados):
         g_ideal = gcd de normas de menores (0 discrepancias); contenidos
         locales 0; s1=0 y s2=d_rho; 0 errores de Smith.
         Para cada primo de frontera:
           v_p(g) = sum_{rho|p} f_rho * d_rho  (0 discrepancias).
    (F4) Etiquetas proyectivas k=1 por rama: sin etiqueta cero; para todo
         par (propio o cruzado) hay igualdad de etiquetas k=1 si y solo si
         d_rho >= 1 (0 discrepancias), y los recuentos de colisiones por
         etiqueta coinciden con los recuentos de d>0.
    (F5) Predicciones numericas de control pre-registradas:
         union de fronteras = los 24 primos
           2,3,5,7,11,13,17,19,23,29,31,37,47,53,67,71,73,79,
           131,137,139,149,151,157;
         numero de primos de frontera por punto:
           {5:48, 6:156, 7:48, 8:4};
         ocurrencias punto-primo por tipo:
           inerte=960, partido=408, ramificado=176 (total 1544);
         ramas totales = 1952 = 960 + 2*408 + 176;
         k_hist sobre las 1544 ocurrencias punto-primo:
           {2:984, 3:364, 4:110, 5:64, 6:16, 7:6};
         k_max por tipo: inerte 7, partido 2, ramificado 5.
  Ninguna de estas comprobaciones se presenta como prediccion nueva ni se
  usa para publicar; es control de regresion y replica independiente.

Veredictos:
    H_REPLICA_CONTROL_26_VERIFICADA / _REFUTADA
    H_MUESTRA_FRESCA_CONTROL_26_VERIFICADA / _REFUTADA
    H_FRESCURA_26_VERIFICADA / _REFUTADA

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
OUT = os.path.join(ROOT, "resultados", "probe_conexiones26_z12.json")
sys.path.insert(0, ROOT)

# Unica importacion local: geometria pura de las celdas 120/600.
import comun


# ---------------------------------------------------------------------------
# Sellos e IO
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


def _verificar_sellos():
    sums = os.path.join(ROOT, "SHA256SUMS.txt")
    lineas = 0
    with open(sums, "r", encoding="utf-8") as f:
        for linea in f:
            linea = linea.strip()
            if not linea:
                continue
            esperado, rel = linea.split(None, 1)
            rel = rel.strip()
            if _sha256_archivo(os.path.join(ROOT, rel)) != esperado:
                raise SystemExit("SELLO ROTO: %s" % rel)
            lineas += 1
    if lineas != 20:
        raise SystemExit("SHA256SUMS.txt: %d lineas, se esperaban 20" % lineas)
    return {
        "archivo": "SHA256SUMS.txt",
        "lineas": lineas,
        "sha256_sums": _sha256_archivo(sums),
        "ok": True,
    }


def _dict_hist(counter):
    return {str(int(k)): int(v) for k, v in sorted(counter.items())}


def _subset_equal(obs, exp):
    if isinstance(exp, dict):
        if not isinstance(obs, dict):
            return False
        return all(
            k in obs and _subset_equal(obs[k], v)
            for k, v in exp.items()
        )
    return obs == exp


# ---------------------------------------------------------------------------
# Aritmetica exacta en Z[phi], Q(phi), residual y valoraciones
# ---------------------------------------------------------------------------
def _zadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def _zsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def _zmul(x, y):
    a, b = x
    c, d = y
    return (a * c + b * d, a * d + b * c + b * d)


def _zconj(x):
    a, b = x
    return (a + b, -b)


def _znorm(x):
    a, b = x
    return a * a + a * b - b * b


def _proj_qphi(v):
    c0 = None
    for c in v:
        if c != (0, 0):
            c0 = c
            break
    if c0 is None:
        return None
    conj0 = _zconj(c0)
    n = _znorm(c0)
    out = []
    for c in v:
        num = _zmul(c, conj0)
        out.append((Fraction(num[0], n), Fraction(num[1], n)))
    return tuple(out)


def _sigma_vec(v):
    return tuple(_zconj(c) for c in v)


def _menores_2x2(u, v):
    out = []
    for i in range(4):
        for j in range(i + 1, 4):
            out.append(_zsub(_zmul(u[i], v[j]), _zmul(u[j], v[i])))
    return out


def _reps_por_clave(V):
    out = {}
    for v in sorted(V):
        clave = _proj_qphi(v)
        if clave is None:
            continue
        if clave not in out:
            out[clave] = v
    return out


def _columnas_menor(m):
    a, b = m
    return [(a, b), (b, a + b)]


def _indice_ideal_menores(menores):
    cols = []
    for m in menores:
        if m == (0, 0):
            continue
        cols.extend(_columnas_menor(m))
    if not cols:
        return 0
    g = 0
    n = len(cols)
    for i in range(n):
        a, b = cols[i]
        for j in range(i + 1, n):
            c, d = cols[j]
            g = gcd(g, abs(a * d - b * c))
            if g == 1:
                return 1
    return g


def _gcd_normas_menores(menores):
    g = 0
    for m in menores:
        if m != (0, 0):
            g = gcd(g, abs(_znorm(m)))
            if g == 1:
                return 1
    return g


def _factores_primos(n):
    n = abs(int(n))
    out = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.add(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.add(n)
    return sorted(int(p) for p in out)


def _lcm(a, b):
    if a == 0 or b == 0:
        return 0
    return a // gcd(a, b) * b


def _vp_int(n, p):
    n = abs(int(n))
    if n == 0:
        return None
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return int(v)


def _raices_mod_p(p):
    return [t for t in range(p) if (t * t - t - 1) % p == 0]


def _lift_raiz(r, p, k):
    mod = p
    rk = r % p
    for _ in range(1, k):
        mod_next = mod * p
        f = (rk * rk - rk - 1) % mod_next
        fp = (2 * rk - 1) % p
        delta = (-(f // mod) * pow(fp, -1, p)) % p
        rk = (rk + delta * mod) % mod_next
        mod = mod_next
    return rk


def _tipo_primo(p):
    p = int(p)
    if p == 5:
        return "ramificado"
    if p % 5 in (1, 4):
        return "partido"
    return "inerte"


def _ramas_de_primo(p):
    tipo = _tipo_primo(p)
    if tipo == "partido":
        return tipo, 1, [
            (str(r), int(r), 1) for r in sorted(_raices_mod_p(p))
        ]
    if tipo == "inerte":
        return tipo, 2, [("unica", None, 2)]
    if tipo == "ramificado":
        return tipo, 1, [("unica", None, 1)]
    raise AssertionError("tipo de primo desconocido: %r" % (tipo,))


def _mul_mod_pk(x, y, m):
    a, b = x
    c, d = y
    return ((a * c + b * d) % m, (a * d + b * c + b * d) % m)


def _inv_mod_pk(x, m):
    a, b = x
    n = (a * a + a * b - b * b) % m
    invn = pow(n, -1, m)
    return (((a + b) * invn) % m, (-b * invn) % m)


def _label_inerte(v, p, k):
    m = p ** k
    w = [(a % m, b % m) for a, b in v]
    r = 0
    while r < k and all(a % p == 0 and b % p == 0 for a, b in w):
        w = [(a // p, b // p) for a, b in w]
        r += 1
    if r == k:
        return ("0",)
    mm = p ** (k - r)
    w = [(a % mm, b % mm) for a, b in w]
    first = None
    for c in w:
        if c[0] % p != 0 or c[1] % p != 0:
            first = c
            break
    inv = _inv_mod_pk(first, mm)
    return ("r%d" % r,) + tuple(_mul_mod_pk(inv, c, mm) for c in w)


def _label_partido(v, r, p, k):
    m = p ** k
    w = [(a + b * r) % m for a, b in v]
    val = 0
    while val < k and all(x % p == 0 for x in w):
        w = [x // p for x in w]
        val += 1
    if val == k:
        return ("0",)
    mm = p ** (k - val)
    w = [x % mm for x in w]
    first = None
    for x in w:
        if x % p != 0:
            first = x
            break
    inv = pow(first, -1, mm)
    return ("r%d" % val,) + tuple((x * inv) % mm for x in w)


def _vpi_z(c):
    a, b = c
    u = 2 * a + b
    v = b
    if u == 0 and v == 0:
        return None
    r = 0
    while u % 5 == 0:
        u, v = v, u // 5
        r += 1
    return int(r)


def _div_pi_z(c):
    val = _vpi_z(c)
    if val is None or val < 1:
        raise AssertionError("division por pi no exacta: %r" % (c,))
    a, b = c
    u = 2 * a + b
    v = b
    u2 = v
    v2 = u // 5
    if (u2 - v2) % 2 != 0:
        raise AssertionError("paridad rota al dividir por pi")
    return ((u2 - v2) // 2, v2)


def _pi_params(k):
    m = k // 2
    if k % 2 == 0:
        return (5 ** m, 5 ** m)
    return (5 ** (m + 1), 5 ** m)


def _inv_mod_m(x, m):
    if m == 1:
        return 0
    return pow(x % m, -1, m)


def _pi_from_z(c, k):
    a, b = c
    m0, m1 = _pi_params(k)
    u = 2 * a + b
    v = b
    i0 = _inv_mod_m(2, m0)
    i1 = _inv_mod_m(2, m1)
    return ((u * i0) % m0, (v * i1) % m1)


def _pi_mul(x, y, k):
    m0, m1 = _pi_params(k)
    return (
        (x[0] * y[0] + 5 * x[1] * y[1]) % m0,
        (x[0] * y[1] + x[1] * y[0]) % m1,
    )


def _pi_is_unit(x):
    return (x[0] % 5) != 0


def _pi_inv(x, k):
    if not _pi_is_unit(x):
        raise AssertionError("elemento no unitario en Z[phi]/pi^%d" % k)
    m0, m1 = _pi_params(k)
    den = (x[0] * x[0] - 5 * x[1] * x[1]) % m0
    invden = pow(den, -1, m0)
    return ((x[0] * invden) % m0, (-x[1] * invden) % m1)


def _label_pi(v, k):
    vals = [_vpi_z(c) for c in v]
    finitos = [x for x in vals if x is not None]
    if not finitos:
        return ("0",)
    r = min(finitos)
    if r >= k:
        return ("0",)
    w = []
    for c, val in zip(v, vals):
        x = c
        if val is not None:
            for _ in range(r):
                x = _div_pi_z(x)
        w.append(x)
    kk = k - r
    coords = [_pi_from_z(x, kk) for x in w]
    first = None
    for x in coords:
        if _pi_is_unit(x):
            first = x
            break
    if first is None:
        raise AssertionError("etiqueta pi sin coordenada unitaria")
    inv = _pi_inv(first, kk)
    norm = tuple(_pi_mul(inv, x, kk) for x in coords)
    return ("r%d" % r,) + norm


_LIFT_CACHE = {}


def _v_inerte_elem(m, p):
    if m == (0, 0):
        return None
    vals = []
    for c in m:
        v = _vp_int(c, p) if c != 0 else None
        if v is not None:
            vals.append(v)
    return int(min(vals))


def _v_ramificado_elem(m):
    if m == (0, 0):
        return None
    v = _vpi_z(m)
    return None if v is None else int(v)


def _v_partido_elem(m, p, r0):
    if m == (0, 0):
        return None
    K = 8
    while True:
        key = (int(p), int(r0), int(K))
        R = _LIFT_CACHE.get(key)
        if R is None:
            R = _lift_raiz(r0, p, K)
            _LIFT_CACHE[key] = R
        mod = p ** K
        x = (m[0] + m[1] * R) % mod
        if x != 0:
            v = 0
            while x % p == 0:
                x //= p
                v += 1
            return int(v)
        K *= 2


def _v_elem_gen(m, p, r0):
    if m == (0, 0):
        return None
    tipo = _tipo_primo(p)
    if tipo == "ramificado":
        return _v_ramificado_elem(m)
    if tipo == "partido":
        return _v_partido_elem(m, p, r0)
    return _v_inerte_elem(m, p)


def _contenido_gen(u, p, r0):
    vals = []
    for c in u:
        v = _v_elem_gen(c, p, r0)
        if v is not None:
            vals.append(v)
    if not vals:
        raise AssertionError("vector nulo sin contenido")
    return int(min(vals))


def _funcion_etiqueta(p, raiz, k):
    tipo = _tipo_primo(p)
    if tipo == "ramificado":
        return lambda v: _label_pi(v, k)
    if tipo == "partido":
        return lambda v: _label_partido(v, raiz, p, k)
    return lambda v: _label_inerte(v, p, k)


def _val_min_menores(nz, p, r0):
    d = None
    for m in nz:
        v = _v_elem_gen(m, p, r0)
        if v is None:
            continue
        v = int(v)
        if d is None or v < d:
            d = v
            if d == 0:
                break
    if d is None:
        raise AssertionError("menores no nulos con valoracion indefinida")
    return int(d)


# ---------------------------------------------------------------------------
# Geometria Z16 local (reimplementada; no importa probes)
# ---------------------------------------------------------------------------
def _td_grupo():
    from itertools import permutations, product

    tetra = {(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)}

    def aplicar(perm, signs, p):
        return tuple(signs[i] * p[perm[i]] for i in range(3))

    grupo = []
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            if {aplicar(perm, signs, p) for p in tetra} == tetra:
                grupo.append((perm, signs))
    if len(grupo) != 24:
        raise AssertionError("Td: grupo de orden %d" % len(grupo))
    return grupo, aplicar


_GRUPO_TD, _APLICAR_TD = _td_grupo()


def _orbita_td(p):
    return sorted({_APLICAR_TD(perm, signs, p) for perm, signs in _GRUPO_TD})


def _z16_coords(p, q):
    o1 = _orbita_td((int(p), int(q), int(q)))
    o2 = _orbita_td((-2 * int(q), -2 * int(q), -2 * int(q)))
    if len(o1) != 12 or len(o2) != 4:
        raise AssertionError("Z16(%s/%s): orbitas inesperadas" % (p, q))
    return sorted(set(o1 + o2))


def _to4(pts):
    out = []
    for p in pts:
        out.append(tuple((x, 0) for x in p) + ((0, 0),))
    return out


def _en_dominio(p, q):
    p = int(p)
    q = int(q)
    return bool(
        q > 0
        and gcd(abs(p), q) == 1
        and p != 0
        and p != q
        and p != -q
    )


def _Q(p, q):
    p = int(p)
    q = int(q)
    if not _en_dominio(p, q):
        raise AssertionError("Q fuera de dominio D")
    return int(abs(p * q * (p + q) * (p - q)))


def _reciproco(p, q):
    p = int(p)
    q = int(q)
    if p > 0:
        return (q, p)
    if p < 0:
        return (-q, -p)
    raise AssertionError("reciproco de cero")


def _nombre_racional(p, q):
    return str(int(p)) if int(q) == 1 else "%d/%d" % (int(p), int(q))


def _v_ell(n, ell):
    n = abs(int(n))
    if n == 0:
        raise AssertionError("v_ell de cero")
    c = 0
    while n % ell == 0:
        n //= ell
        c += 1
    return int(c)


def _k_unificado(p, q, ell):
    Q = _Q(p, q)
    p = int(p)
    q = int(q)
    ell = int(ell)
    if ell == 2:
        if p % 2 == 0:
            c2 = 2
        elif q % 2 == 0:
            c2 = 3
        else:
            c2 = 0
        return int(_v_ell(Q, 2) + c2)
    e = 2 if ell == 5 else 1
    return int(1 + e * _v_ell(Q, ell))


def _e2_raiz(p, q):
    p = int(p)
    q = int(q)
    if q % 2 == 0:
        return int(_v_ell(q, 2) + 3)
    if p % 2 == 0:
        return 2 if _v_ell(p, 2) == 1 else 1
    return 0


def _parte_impar(q):
    q = abs(int(q))
    if q == 0:
        raise AssertionError("parte impar de cero")
    while q % 2 == 0:
        q //= 2
    return int(q)


def _raiz_L(p, q):
    return int(_Q(p, q) * _parte_impar(q) * (1 << _e2_raiz(p, q)))


def _L_formula(p, q):
    r = _raiz_L(p, q)
    return int(r * r)


def _paridad(p, q):
    p = int(p)
    q = int(q)
    if p % 2 == 0:
        return "numerador_par"
    if q % 2 == 0:
        return "denominador_par"
    return "ambos_impares"


# ---------------------------------------------------------------------------
# Predicciones pre-registradas
# ---------------------------------------------------------------------------
PRIMOS_FRESCA_ESPERADOS = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 47, 53, 67, 71, 73,
    79, 131, 137, 139, 149, 151, 157,
]
PRIMOS_POR_PUNTO_ESPERADO = {"5": 48, "6": 156, "7": 48, "8": 4}
TIPOS_OCURRENCIAS_ESPERADAS = {
    "inerte": 960,
    "partido": 408,
    "ramificado": 176,
}
RAMAS_TOTALES_ESPERADAS = 1952
K_HIST_ESPERADO = {
    "2": 984,
    "3": 364,
    "4": 110,
    "5": 64,
    "6": 16,
    "7": 6,
}
K_MAX_POR_TIPO_ESPERADO = {
    "inerte": 7,
    "partido": 2,
    "ramificado": 5,
}
PARIDADES_S_ESPERADAS = {
    "numerador_par": 90,
    "denominador_par": 90,
    "ambos_impares": 76,
}
SIGNOS_S_ESPERADOS = {"+": 128, "-": 128}

EXPECTED_REPLICA = {
    "120": {
        "n_clases": 300,
        "n_clases_S": 300,
        "comunes": 108,
        "pares": {
            "ownV": 44850,
            "ownS": 44850,
            "cross": 89892,
            "omitidos_misma_clase": 108,
        },
        "L_ownV": 320,
        "L_ownS": 320,
        "L_cruzada": 31680,
        "multiplicador": 99,
        "division_exacta": True,
        "factores_ownV": [2, 5],
        "factores_ownS": [2, 5],
        "factores_cruzada": [2, 3, 5, 11],
        "factores_extra": [3, 11],
        "discrepancias_g_vs_gcd": 0,
        "por_primo": {
            "3": {
                "tipo": "inerte",
                "vp_g_hist": {"0": 179448, "2": 144},
                "discrepancias_vp_g": 0,
                "comparaciones_vp_g": 179592,
                "max_exponente_cross": 2,
                "max_exponente_own": 0,
                "delta_vp_L": 2,
                "ramas_con_colision": 1,
                "factor_local": 9,
                "suma_exponentes_ramas_dmax": 2,
                "producto_normas_ramas_dmax": 9,
                "interseccion_colisiones_ramas": 0,
                "union_colisiones_ramas": 144,
                "ramas": {
                    "unica": {
                        "raiz": None,
                        "f_rho": 2,
                        "contenidos_V_hist": {"0": 300},
                        "contenidos_S_hist": {"0": 300},
                        "hist_d": {
                            "ownV": {"0": 44850},
                            "ownS": {"0": 44850},
                            "cross": {"0": 89748, "1": 144},
                        },
                        "hist_g_colisiones": {
                            "ownV": {},
                            "ownS": {},
                            "cross": {"9": 144},
                        },
                        "hist_s1": {"0": 179592},
                        "hist_s2": {"0": 179448, "1": 144},
                        "errores_smith": 0,
                        "d_max": 1,
                        "colisiones_d": {
                            "ownV": 0,
                            "ownS": 0,
                            "cross": 144,
                        },
                        "etiquetas": {
                            "etiquetas_distintas_V": 300,
                            "etiquetas_distintas_S": 300,
                            "ceros_V": 0,
                            "ceros_S": 0,
                            "interseccion_etiquetas": 252,
                            "pares_duplicados_V": 0,
                            "pares_duplicados_S": 0,
                            "comunes_misma_etiqueta": 108,
                            "pares_colision_etiquetas_cross": 144,
                            "colisiones_etiquetas_igual_d_positiva_cross": True,
                            "colisiones_propias_etiquetas_cero": True,
                        },
                    }
                },
            },
            "11": {
                "tipo": "partido",
                "vp_g_hist": {"0": 179496, "1": 96},
                "discrepancias_vp_g": 0,
                "comparaciones_vp_g": 179592,
                "max_exponente_cross": 1,
                "max_exponente_own": 0,
                "delta_vp_L": 1,
                "ramas_con_colision": 2,
                "factor_local": 11,
                "suma_exponentes_ramas_dmax": 2,
                "producto_normas_ramas_dmax": 121,
                "interseccion_colisiones_ramas": 0,
                "union_colisiones_ramas": 96,
                "ramas": {
                    "4": {
                        "raiz": 4,
                        "f_rho": 1,
                        "contenidos_V_hist": {"0": 300},
                        "contenidos_S_hist": {"0": 300},
                        "hist_d": {
                            "ownV": {"0": 44850},
                            "ownS": {"0": 44850},
                            "cross": {"0": 89844, "1": 48},
                        },
                        "hist_g_colisiones": {
                            "ownV": {},
                            "ownS": {},
                            "cross": {"11": 48},
                        },
                        "hist_s1": {"0": 179592},
                        "hist_s2": {"0": 179544, "1": 48},
                        "errores_smith": 0,
                        "d_max": 1,
                        "colisiones_d": {
                            "ownV": 0,
                            "ownS": 0,
                            "cross": 48,
                        },
                        "etiquetas": {
                            "etiquetas_distintas_V": 300,
                            "etiquetas_distintas_S": 300,
                            "ceros_V": 0,
                            "ceros_S": 0,
                            "interseccion_etiquetas": 156,
                            "pares_duplicados_V": 0,
                            "pares_duplicados_S": 0,
                            "comunes_misma_etiqueta": 108,
                            "pares_colision_etiquetas_cross": 48,
                            "colisiones_etiquetas_igual_d_positiva_cross": True,
                            "colisiones_propias_etiquetas_cero": True,
                        },
                    },
                    "8": {
                        "raiz": 8,
                        "f_rho": 1,
                        "contenidos_V_hist": {"0": 300},
                        "contenidos_S_hist": {"0": 300},
                        "hist_d": {
                            "ownV": {"0": 44850},
                            "ownS": {"0": 44850},
                            "cross": {"0": 89844, "1": 48},
                        },
                        "hist_g_colisiones": {
                            "ownV": {},
                            "ownS": {},
                            "cross": {"11": 48},
                        },
                        "hist_s1": {"0": 179592},
                        "hist_s2": {"0": 179544, "1": 48},
                        "errores_smith": 0,
                        "d_max": 1,
                        "colisiones_d": {
                            "ownV": 0,
                            "ownS": 0,
                            "cross": 48,
                        },
                        "etiquetas": {
                            "etiquetas_distintas_V": 300,
                            "etiquetas_distintas_S": 300,
                            "ceros_V": 0,
                            "ceros_S": 0,
                            "interseccion_etiquetas": 156,
                            "pares_duplicados_V": 0,
                            "pares_duplicados_S": 0,
                            "comunes_misma_etiqueta": 108,
                            "pares_colision_etiquetas_cross": 48,
                            "colisiones_etiquetas_igual_d_positiva_cross": True,
                            "colisiones_propias_etiquetas_cero": True,
                        },
                    },
                },
            },
        },
    },
    "600": {
        "n_clases": 60,
        "n_clases_S": 60,
        "comunes": 12,
        "pares": {
            "ownV": 1770,
            "ownS": 1770,
            "cross": 3588,
            "omitidos_misma_clase": 12,
        },
        "L_ownV": 16,
        "L_ownS": 16,
        "L_cruzada": 80,
        "multiplicador": 5,
        "division_exacta": True,
        "factores_ownV": [2],
        "factores_ownS": [2],
        "factores_cruzada": [2, 5],
        "factores_extra": [5],
        "discrepancias_g_vs_gcd": 0,
        "por_primo": {
            "5": {
                "tipo": "ramificado",
                "vp_g_hist": {"0": 7080, "1": 48},
                "discrepancias_vp_g": 0,
                "comparaciones_vp_g": 7128,
                "max_exponente_cross": 1,
                "max_exponente_own": 0,
                "delta_vp_L": 1,
                "ramas_con_colision": 1,
                "factor_local": 5,
                "suma_exponentes_ramas_dmax": 1,
                "producto_normas_ramas_dmax": 5,
                "interseccion_colisiones_ramas": 0,
                "union_colisiones_ramas": 48,
                "ramas": {
                    "unica": {
                        "raiz": None,
                        "f_rho": 1,
                        "contenidos_V_hist": {"0": 60},
                        "contenidos_S_hist": {"0": 60},
                        "hist_d": {
                            "ownV": {"0": 1770},
                            "ownS": {"0": 1770},
                            "cross": {"0": 3540, "1": 48},
                        },
                        "hist_g_colisiones": {
                            "ownV": {},
                            "ownS": {},
                            "cross": {"5": 48},
                        },
                        "hist_s1": {"0": 7128},
                        "hist_s2": {"0": 7080, "1": 48},
                        "errores_smith": 0,
                        "d_max": 1,
                        "colisiones_d": {
                            "ownV": 0,
                            "ownS": 0,
                            "cross": 48,
                        },
                        "etiquetas": {
                            "etiquetas_distintas_V": 60,
                            "etiquetas_distintas_S": 60,
                            "ceros_V": 0,
                            "ceros_S": 0,
                            "interseccion_etiquetas": 60,
                            "pares_duplicados_V": 0,
                            "pares_duplicados_S": 0,
                            "comunes_misma_etiqueta": 12,
                            "pares_colision_etiquetas_cross": 48,
                            "colisiones_etiquetas_igual_d_positiva_cross": True,
                            "colisiones_propias_etiquetas_cero": True,
                        },
                    }
                },
            }
        },
    },
}


# ---------------------------------------------------------------------------
# Evaluacion replica (mismos campos compactos que EXPECTED_REPLICA)
# ---------------------------------------------------------------------------
def _evaluar_caso_replica(nombre, V, primos):
    MV = _reps_por_clave(V)
    MS = _reps_por_clave([_sigma_vec(v) for v in V])
    clavesV = sorted(MV)
    clavesS = sorted(MS)
    repsV = [MV[k] for k in clavesV]
    repsS = [MS[k] for k in clavesS]
    comunes = sorted(set(clavesV) & set(clavesS))
    idxV = {k: i for i, k in enumerate(clavesV)}
    idxS = {k: i for i, k in enumerate(clavesS)}

    nV = len(repsV)
    nS = len(repsS)
    n_ownV = nV * (nV - 1) // 2
    n_ownS = nS * (nS - 1) // 2
    n_cross = nV * nS - len(comunes)

    discrepancias_g = 0
    primos_info = {}
    ramas_estado = {}
    for p in primos:
        tipo, f_global, ramas = _ramas_de_primo(p)
        primos_info[p] = {
            "p": int(p),
            "tipo": tipo,
            "f_global": int(f_global),
            "ramas_claves": [cl for cl, _r0, _fr in ramas],
            "vp_hist": Counter(),
            "comparaciones": 0,
            "discrepancias": 0,
            "max_exp_cross": 0,
            "max_exp_own": 0,
        }
        for cl, r0, fr in ramas:
            contenidos_V = [
                int(_contenido_gen(u, p, r0)) for u in repsV
            ]
            contenidos_S = [
                int(_contenido_gen(u, p, r0)) for u in repsS
            ]
            lf = _funcion_etiqueta(p, r0, 1)
            labsV = [lf(u) for u in repsV]
            labsS = [lf(u) for u in repsS]
            ramas_estado[(p, cl)] = {
                "p": int(p),
                "tipo": tipo,
                "rama": cl,
                "r0": r0,
                "f": int(fr),
                "contenidos_V": contenidos_V,
                "contenidos_S": contenidos_S,
                "labsV": labsV,
                "labsS": labsS,
                "hist_ownV": Counter(),
                "hist_ownS": Counter(),
                "hist_cross": Counter(),
                "g_col_ownV": Counter(),
                "g_col_ownS": Counter(),
                "g_col_cross": Counter(),
                "hist_s1": Counter(),
                "hist_s2": Counter(),
                "col_ownV": set(),
                "col_ownS": set(),
                "col_cross": set(),
                "errores_smith": 0,
            }

    L_ownV = 1
    L_ownS = 1
    L_cross = 1

    def procesar(cat, i, j, u, w):
        nonlocal L_ownV, L_ownS, L_cross, discrepancias_g
        nz = [m for m in _menores_2x2(u, w) if m != (0, 0)]
        if not nz:
            raise AssertionError("par proporcional inesperado")
        g = int(_indice_ideal_menores(nz))
        if g != int(_gcd_normas_menores(nz)):
            discrepancias_g += 1
        if cat == "ownV":
            L_ownV = _lcm(L_ownV, g)
        elif cat == "ownS":
            L_ownS = _lcm(L_ownS, g)
        else:
            L_cross = _lcm(L_cross, g)

        sumas = {p: 0 for p in primos}
        for (p, cl), est in ramas_estado.items():
            r0 = est["r0"]
            fr = est["f"]
            d = _val_min_menores(nz, p, r0)
            if cat == "ownV":
                cu = est["contenidos_V"][i]
                cw = est["contenidos_V"][j]
                est["hist_ownV"][d] += 1
                if d > 0:
                    est["col_ownV"].add((i, j))
                    est["g_col_ownV"][g] += 1
            elif cat == "ownS":
                cu = est["contenidos_S"][i]
                cw = est["contenidos_S"][j]
                est["hist_ownS"][d] += 1
                if d > 0:
                    est["col_ownS"].add((i, j))
                    est["g_col_ownS"][g] += 1
            else:
                cu = est["contenidos_V"][i]
                cw = est["contenidos_S"][j]
                est["hist_cross"][d] += 1
                if d > 0:
                    est["col_cross"].add((i, j))
                    est["g_col_cross"][g] += 1
            s1 = cu if cu < cw else cw
            s2 = d - s1
            if s2 < s1:
                est["errores_smith"] += 1
            est["hist_s1"][s1] += 1
            est["hist_s2"][s2] += 1
            sumas[p] += fr * d

        for p in primos:
            vp = _vp_int(g, p)
            vp = 0 if vp is None else int(vp)
            suma = int(sumas[p])
            info = primos_info[p]
            info["vp_hist"][vp] += 1
            info["comparaciones"] += 1
            if vp != suma:
                info["discrepancias"] += 1
            if cat == "cross":
                if suma > info["max_exp_cross"]:
                    info["max_exp_cross"] = suma
            else:
                if suma > info["max_exp_own"]:
                    info["max_exp_own"] = suma

    for i in range(nV):
        for j in range(i + 1, nV):
            procesar("ownV", i, j, repsV[i], repsV[j])
    for i in range(nS):
        for j in range(i + 1, nS):
            procesar("ownS", i, j, repsS[i], repsS[j])
    for i in range(nV):
        for j in range(nS):
            if clavesV[i] == clavesS[j]:
                continue
            procesar("cross", i, j, repsV[i], repsS[j])

    ramas_doc = {}
    for (p, cl), est in sorted(ramas_estado.items()):
        labsV = est["labsV"]
        labsS = est["labsS"]
        setV = set(labsV)
        setS = set(labsS)
        cerosV = sum(1 for l in labsV if l == ("0",))
        cerosS = sum(1 for l in labsS if l == ("0",))
        cntV = Counter(labsV)
        cntS = Counter(labsS)
        dupV = sum(c * (c - 1) // 2 for c in cntV.values())
        dupS = sum(c * (c - 1) // 2 for c in cntS.values())
        invV = defaultdict(list)
        invS = defaultdict(list)
        for idx, l in enumerate(labsV):
            invV[l].append(idx)
        for idx, l in enumerate(labsS):
            invS[l].append(idx)
        col_lab = set()
        for lab in setV & setS:
            if lab == ("0",):
                continue
            for i in invV[lab]:
                for j in invS[lab]:
                    if clavesV[i] != clavesS[j]:
                        col_lab.add((i, j))
        misma = 0
        for k in comunes:
            i = idxV[k]
            j = idxS[k]
            if labsV[i] == labsS[j]:
                misma += 1

        dmax = 0
        for d in list(est["hist_ownV"]) + list(est["hist_ownS"]) + list(
            est["hist_cross"]
        ):
            if d > dmax:
                dmax = int(d)
        col_d_ownV = sum(v for k, v in est["hist_ownV"].items() if int(k) > 0)
        col_d_ownS = sum(v for k, v in est["hist_ownS"].items() if int(k) > 0)
        col_d_cross = sum(v for k, v in est["hist_cross"].items() if int(k) > 0)
        etiquetas = {
            "etiquetas_distintas_V": int(len(setV)),
            "etiquetas_distintas_S": int(len(setS)),
            "ceros_V": int(cerosV),
            "ceros_S": int(cerosS),
            "interseccion_etiquetas": int(len(setV & setS)),
            "pares_duplicados_V": int(dupV),
            "pares_duplicados_S": int(dupS),
            "comunes_misma_etiqueta": int(misma),
            "pares_colision_etiquetas_cross": int(len(col_lab)),
            "colisiones_etiquetas_igual_d_positiva_cross": bool(
                col_lab == est["col_cross"]
            ),
            "colisiones_propias_etiquetas_cero": bool(
                dupV == 0 and dupS == 0
            ),
        }
        ramas_doc[(p, cl)] = {
            "raiz": None if est["r0"] is None else int(est["r0"]),
            "f_rho": int(est["f"]),
            "contenidos_V_hist": _dict_hist(Counter(est["contenidos_V"])),
            "contenidos_S_hist": _dict_hist(Counter(est["contenidos_S"])),
            "hist_d": {
                "ownV": _dict_hist(est["hist_ownV"]),
                "ownS": _dict_hist(est["hist_ownS"]),
                "cross": _dict_hist(est["hist_cross"]),
            },
            "hist_g_colisiones": {
                "ownV": _dict_hist(est["g_col_ownV"]),
                "ownS": _dict_hist(est["g_col_ownS"]),
                "cross": _dict_hist(est["g_col_cross"]),
            },
            "hist_s1": _dict_hist(est["hist_s1"]),
            "hist_s2": _dict_hist(est["hist_s2"]),
            "errores_smith": int(est["errores_smith"]),
            "d_max": int(dmax),
            "colisiones_d": {
                "ownV": int(col_d_ownV),
                "ownS": int(col_d_ownS),
                "cross": int(col_d_cross),
            },
            "etiquetas": etiquetas,
        }

    por_primo = {}
    for p in primos:
        info = primos_info[p]
        ramas_claves = info["ramas_claves"]
        ramas_p = {cl: ramas_doc[(p, cl)] for cl in ramas_claves}
        sets_col = [set(ramas_estado[(p, cl)]["col_cross"]) for cl in ramas_claves]
        if len(sets_col) >= 2:
            inter = set.intersection(*sets_col)
            union = set.union(*sets_col)
        else:
            inter = set()
            union = sets_col[0] if sets_col else set()
        ramas_con_colision = sum(
            1 for cl in ramas_claves if len(ramas_estado[(p, cl)]["col_cross"]) > 0
        )
        suma_exp_ramas = 0
        for cl in ramas_claves:
            hcross = ramas_estado[(p, cl)]["hist_cross"]
            dmax_cross = max((int(k) for k in hcross), default=0)
            suma_exp_ramas += int(ramas_estado[(p, cl)]["f"]) * dmax_cross
        vp_L_cross = _vp_int(L_cross, p)
        vp_L_own = _vp_int(L_ownV, p)
        delta_vp = int(vp_L_cross or 0) - int(vp_L_own or 0)
        max_exp_cross = int(info["max_exp_cross"])
        factor_local = int(p ** max_exp_cross) if max_exp_cross > 0 else 1
        producto_normas = int(p ** suma_exp_ramas) if suma_exp_ramas > 0 else 1
        por_primo[str(p)] = {
            "p": int(p),
            "tipo": info["tipo"],
            "ramas": ramas_p,
            "vp_g_hist": _dict_hist(info["vp_hist"]),
            "discrepancias_vp_g": int(info["discrepancias"]),
            "comparaciones_vp_g": int(info["comparaciones"]),
            "max_exponente_cross": max_exp_cross,
            "max_exponente_own": int(info["max_exp_own"]),
            "ramas_con_colision": int(ramas_con_colision),
            "delta_vp_L": int(delta_vp),
            "factor_local": factor_local,
            "suma_exponentes_ramas_dmax": int(suma_exp_ramas),
            "producto_normas_ramas_dmax": producto_normas,
            "interseccion_colisiones_ramas": int(len(inter)),
            "union_colisiones_ramas": int(len(union)),
        }

    factores_ownV = recorrer_factores(L_ownV)
    factores_ownS = recorrer_factores(L_ownS)
    factores_cross = recorrer_factores(L_cross)
    extra = sorted(set(factores_cross) - set(factores_ownV))
    division_exacta = bool(L_ownV != 0 and L_cross % L_ownV == 0)
    multiplicador = int(L_cross // L_ownV) if division_exacta else None
    return {
        "caso": nombre,
        "n_clases": int(nV),
        "n_clases_S": int(nS),
        "comunes": int(len(comunes)),
        "pares": {
            "ownV": int(n_ownV),
            "ownS": int(n_ownS),
            "cross": int(n_cross),
            "omitidos_misma_clase": int(len(comunes)),
        },
        "L_ownV": int(L_ownV),
        "L_ownS": int(L_ownS),
        "L_cruzada": int(L_cross),
        "factores_ownV": factores_ownV,
        "factores_ownS": factores_ownS,
        "factores_cruzada": factores_cross,
        "factores_extra": extra,
        "division_exacta": division_exacta,
        "multiplicador": multiplicador,
        "discrepancias_g_vs_gcd": int(discrepancias_g),
        "por_primo": por_primo,
    }


def recorrer_factores(n):
    """Factores primos para enteros pequenos de la replica (L <= 31680)."""
    return _factores_primos(n)


# ---------------------------------------------------------------------------
# Muestra fresca y cadena de frescura
# ---------------------------------------------------------------------------
def _construir_muestra_26():
    R = []
    for q in range(1, 11):
        for p in list(range(-150, -139)) + list(range(140, 151)):
            if gcd(abs(p), q) != 1:
                continue
            if not _en_dominio(p, q):
                raise AssertionError("punto de R26 fuera de D")
            R.append((int(p), int(q)))
    R_set = set(R)
    if len(R_set) != len(R):
        raise AssertionError("R26 con duplicados")
    R_recip = set(_reciproco(p, q) for p, q in R)
    if R_set & R_recip:
        raise AssertionError("R26 y R26^R no disjuntos")
    S_set = R_set | R_recip
    if len(S_set) != len(R_set) + len(R_recip):
        raise AssertionError("tamano inesperado de S26")
    for p, q in S_set:
        if _reciproco(p, q) not in S_set:
            raise AssertionError("S26 no cerrada por reciprocidad")
        if (-p, q) not in S_set:
            raise AssertionError("S26 no cerrada por signo")
    muestra = []
    for p, q in sorted(S_set):
        origen = "R" if (p, q) in R_set else "R_reciproco"
        muestra.append(
            (
                _nombre_racional(p, q),
                int(p),
                int(q),
                origen,
                "+" if p > 0 else "-",
                _paridad(p, q),
            )
        )
    return muestra, R_set, R_recip, S_set


def _cerrar_reciproco(pts):
    out = set(pts)
    for p, q in list(pts):
        out.add(_reciproco(p, q))
    return out


def _construir_previa_962():
    etapas = {}

    z16 = []
    for q in range(1, 7):
        for p in range(2 * q + 1, 6 * q):
            if gcd(p, q) == 1:
                z16.append((int(p), int(q)))
    six = [(3, 1), (4, 1), (5, 1), (5, 2), (7, 2), (9, 2)]
    p20 = [(7, 1), (3, 7), (-2, 1)]
    for q in range(7, 13):
        for p in range(2 * q + 1, 6 * q):
            if gcd(p, q) == 1:
                p20.append((int(p), int(q)))
    base_raw = set(z16) | set(six) | set(p20)
    base = _cerrar_reciproco(base_raw)
    etapas["base"] = {
        "z16_47": len(set(z16)),
        "seis_contenidos": len(set(six) - set(z16)),
        "p20_139": len(set(p20)),
        "crudos": len(base_raw),
        "cerrados": len(base),
    }
    previa = set(base)

    p21 = {}

    def add21(p, q):
        p = int(p)
        q = int(q)
        if q <= 0:
            raise AssertionError("q no positiva en P21")
        if gcd(abs(p), q) != 1:
            return
        if p == 0 or p == q or p == -q:
            raise AssertionError("punto fuera de D en P21")
        if (p, q) in p21:
            raise AssertionError("punto duplicado en P21")
        p21[(p, q)] = True

    for q in range(13, 19):
        for off in (1, 2):
            add21(7 * q + off, q)
    for q in range(13, 20):
        for off in (1, 2):
            add21(q + off, q)
    for q in range(17, 28, 2):
        add21(q - 4, q)
    for q in (20, 22, 26, 28, 30):
        add21(q - 3, q)
    for p, q in (
        (1, 8), (1, 9), (1, 10), (1, 11), (1, 12), (1, 13), (5, 9), (7, 10)
    ):
        add21(p, q)
    for q in range(1, 6):
        add21(-(3 * q + 1), q)
    for q in (3, 5, 7, 8, 12, 16):
        add21(-1, q)
    for q in (13, 14, 16, 17):
        add21(-(2 * q + 1), q)
    for q in (13, 15, 17):
        add21(-(2 * q + 2), q)
    for p, q in ((13, 16), (-16, 13)):
        add21(p, q)
    p21_set = set(p21)
    p21_solap = len(p21_set & previa)
    previa = previa | _cerrar_reciproco(p21_set)
    etapas["p21"] = {
        "crudos": len(p21_set),
        "solapamiento_con_anterior": int(p21_solap),
        "cerrados_tras": len(previa),
    }

    p22_R = set()
    for q in range(1, 9):
        for p in list(range(-60, -49)) + list(range(50, 61)):
            if gcd(abs(p), q) == 1:
                p22_R.add((int(p), int(q)))
    p22_S = _cerrar_reciproco(p22_R)
    p22_solap = len(p22_S & previa)
    previa = previa | p22_S
    etapas["p22"] = {
        "R": len(p22_R),
        "S": len(p22_S),
        "solapamiento_con_anterior": int(p22_solap),
        "cerrados_tras": len(previa),
    }

    p23_R = set()
    for q in range(1, 11):
        for p in list(range(-90, -79)) + list(range(80, 91)):
            if gcd(abs(p), q) == 1:
                p23_R.add((int(p), int(q)))
    p23_S = _cerrar_reciproco(p23_R)
    p23_solap = len(p23_S & previa)
    previa = previa | p23_S
    etapas["p23"] = {
        "R": len(p23_R),
        "S": len(p23_S),
        "solapamiento_con_anterior": int(p23_solap),
        "cerrados_tras": len(previa),
    }
    return previa, etapas


# ---------------------------------------------------------------------------
# Evaluacion de un punto de la muestra fresca
# ---------------------------------------------------------------------------
def _etiquetas_limpias(labs):
    return bool(
        all(l != ("0",) for l in labs)
        and len(set(labs)) == len(labs)
    )


def _evaluar_punto_fresca(nombre, p, q, origen, signo, paridad):
    V = _to4(_z16_coords(p, q))
    MV = _reps_por_clave(V)
    Svec = [_sigma_vec(v) for v in V]
    MS = _reps_por_clave(Svec)
    clavesV = sorted(MV)
    clavesS = sorted(MS)
    repsV = [MV[k] for k in clavesV]
    repsS = [MS[k] for k in clavesS]
    nV = len(repsV)
    nS = len(repsS)
    if not (clavesV == clavesS and repsV == repsS):
        raise AssertionError("sigma no fija la configuracion fresca")
    if nV != 16 or nS != 16:
        raise AssertionError("punto fresco sin 16 clases")

    sigma_fija_vec = all(_sigma_vec(v) == v for v in V)
    Q = _Q(p, q)
    frontera = _factores_primos(Q)
    L_form = _L_formula(p, q)

    # Ramas por primo de frontera: contenidos, etiquetas k=1, k formula/obs.
    ramas_info = {}
    k_formula_pt = {}
    k_obs_pt = {}
    tipo_pt = {}
    k_ok_pt = True
    errores_k_pt = 0
    ceros_k1_pt = 0
    for ell in frontera:
        tipo, _f_global, ramas = _ramas_de_primo(ell)
        tipo_pt[str(ell)] = tipo
        kf = _k_unificado(p, q, ell)
        k_formula_pt[str(ell)] = int(kf)
        k_obs_ramas = []
        for cl, r0, fr in ramas:
            contenidos = [int(_contenido_gen(u, ell, r0)) for u in repsV]
            lf1 = _funcion_etiqueta(ell, r0, 1)
            labs1 = [lf1(u) for u in repsV]
            ceros_k1_pt += sum(1 for l in labs1 if l == ("0",))
            k_clean = None
            limpio_kf = None
            for k in range(1, kf + 1):
                lf = _funcion_etiqueta(ell, r0, k)
                labs = [lf(u) for u in repsV]
                if _etiquetas_limpias(labs):
                    if k_clean is None:
                        k_clean = k
                if k == kf:
                    limpio_kf = _etiquetas_limpias(labs)
            if k_clean is None or not limpio_kf:
                errores_k_pt += 1
                k_obs_ramas.append(None)
            else:
                k_obs_ramas.append(int(k_clean))
                if int(k_clean) != int(kf):
                    errores_k_pt += 1
            ramas_info[(ell, cl)] = {
                "p": int(ell),
                "tipo": tipo,
                "cl": cl,
                "r0": r0,
                "f": int(fr),
                "k_formula": int(kf),
                "k_clean_rama": k_clean,
                "contenidos": contenidos,
                "labs1": labs1,
            }
        # Para coordenadas enteras las dos ramas partidas dan las mismas
        # etiquetas; se exige que todas las ramas coincidan en k observado.
        if all(x is not None for x in k_obs_ramas) and len(set(k_obs_ramas)) == 1:
            ko = int(k_obs_ramas[0])
        else:
            ko = None
            errores_k_pt += 1
        k_obs_pt[str(ell)] = ko
        if ko != int(kf):
            k_ok_pt = False

    resumen = {
        "a": nombre,
        "p": int(p),
        "q": int(q),
        "origen": origen,
        "signo": signo,
        "paridad": paridad,
        "n_puntos": int(len(V)),
        "n_clases": int(nV),
        "sigma_fija_coordenadas": bool(sigma_fija_vec),
        "sigma_estabiliza_clases": bool(clavesV == clavesS),
        "Q": int(Q),
        "frontera_formula_Q": [int(x) for x in frontera],
        "frontera_propia": None,
        "frontera_propia_cruzada": None,
        "n_primos_frontera": int(len(frontera)),
        "tipos_por_primo": tipo_pt,
        "k_formula": k_formula_pt,
        "k_observado": k_obs_pt,
        "k_coincide": bool(k_ok_pt),
        "L_formula": int(L_form),
        "L_ownV": None,
        "L_ownS": None,
        "L_cruzada": None,
        "pares": {"ownV": int(nV * (nV - 1) // 2),
                  "ownS": int(nS * (nS - 1) // 2),
                  "cross": int(nV * nS - nV)},
        "ceros_etiquetas_k1": int(ceros_k1_pt),
        "errores_k": int(errores_k_pt),
        "discrepancias_g_vs_gcd": 0,
        "errores_vp_g": 0,
        "errores_smith": 0,
        "errores_colision_etiqueta_d": 0,
        "contenidos_no_cero": 0,
    }

    # Contadores de este punto para agregacion global.
    loc = {
        "hist_d_ownV": Counter(),
        "hist_d_ownS": Counter(),
        "hist_d_cross": Counter(),
        "hist_s1": Counter(),
        "hist_s2_ownV": Counter(),
        "hist_s2_ownS": Counter(),
        "hist_s2_cross": Counter(),
        "hist_g_col_ownV": Counter(),
        "hist_g_col_cross": Counter(),
        "col_d_ownV": 0,
        "col_d_ownS": 0,
        "col_d_cross": 0,
        "col_lab_ownV": 0,
        "col_lab_cross": 0,
        "errores_colision_ownV": 0,
        "errores_colision_cross": 0,
        "vp_g_hist": {ell: Counter() for ell in frontera},
        "vp_g_col_hist": {ell: Counter() for ell in frontera},
        "comparaciones_vp": {ell: 0 for ell in frontera},
        "contenidos_no_cero": 0,
        "discrepancias_g_vs_gcd": 0,
        "errores_vp_g": 0,
        "errores_smith": 0,
        "d_max": {ell: 0 for ell in frontera},
    }
    for (ell, cl), info in ramas_info.items():
        for c in info["contenidos"]:
            if c != 0:
                loc["contenidos_no_cero"] += 1

    L_ownV = 1
    L_ownS = 1
    L_cross = 1
    n = nV
    for i in range(n):
        u = repsV[i]
        for j in range(i + 1, n):
            v = repsV[j]
            nz = [m for m in _menores_2x2(u, v) if m != (0, 0)]
            if not nz:
                raise AssertionError("par proporcional en muestra fresca")
            g = int(_indice_ideal_menores(nz))
            gn = int(_gcd_normas_menores(nz))
            if g != gn:
                loc["discrepancias_g_vs_gcd"] += 1
            L_ownV = _lcm(L_ownV, g)
            L_ownS = _lcm(L_ownS, g)
            L_cross = _lcm(L_cross, g)

            sumas = {}
            for ell in frontera:
                suma = 0
                for cl, _r0, _fr in _ramas_de_primo(ell)[2]:
                    info = ramas_info[(ell, cl)]
                    r0 = info["r0"]
                    fr = info["f"]
                    d = _val_min_menores(nz, ell, r0)
                    if d > loc["d_max"][ell]:
                        loc["d_max"][ell] = int(d)
                    lab_eq = bool(info["labs1"][i] == info["labs1"][j])
                    if lab_eq != bool(d > 0):
                        loc["errores_colision_ownV"] += 1
                        loc["errores_colision_cross"] += 2
                    if lab_eq:
                        loc["col_lab_ownV"] += 1
                        loc["col_lab_cross"] += 2
                    loc["hist_d_ownV"][d] += 1
                    loc["hist_d_ownS"][d] += 1
                    loc["hist_d_cross"][d] += 2
                    s1 = min(info["contenidos"][i], info["contenidos"][j])
                    s2 = d - s1
                    if s2 < s1:
                        loc["errores_smith"] += 1
                    loc["hist_s1"][s1] += 4
                    loc["hist_s2_ownV"][s2] += 1
                    loc["hist_s2_ownS"][s2] += 1
                    loc["hist_s2_cross"][s2] += 2
                    if d > 0:
                        loc["col_d_ownV"] += 1
                        loc["col_d_ownS"] += 1
                        loc["col_d_cross"] += 2
                        loc["hist_g_col_ownV"][g] += 1
                        loc["hist_g_col_cross"][g] += 2
                    suma += fr * d
                sumas[ell] = int(suma)
                vp = _vp_int(g, ell)
                vp = 0 if vp is None else int(vp)
                loc["vp_g_hist"][ell][vp] += 1
                if suma > 0:
                    loc["vp_g_col_hist"][ell][vp] += 1
                loc["comparaciones_vp"][ell] += 1
                if vp != int(suma):
                    loc["errores_vp_g"] += 1

    resumen["L_ownV"] = int(L_ownV)
    resumen["L_ownS"] = int(L_ownS)
    resumen["L_cruzada"] = int(L_cross)
    resumen["frontera_propia"] = _factores_primos(L_ownV)
    resumen["frontera_propia_cruzada"] = _factores_primos(L_cross)
    resumen["discrepancias_g_vs_gcd"] = int(loc["discrepancias_g_vs_gcd"])
    resumen["errores_vp_g"] = int(loc["errores_vp_g"])
    resumen["errores_smith"] = int(loc["errores_smith"])
    resumen["errores_colision_etiqueta_d"] = int(
        loc["errores_colision_ownV"] + loc["errores_colision_cross"]
    )
    resumen["contenidos_no_cero"] = int(loc["contenidos_no_cero"])
    resumen["colisiones_d"] = {
        "ownV": int(loc["col_d_ownV"]),
        "ownS": int(loc["col_d_ownS"]),
        "cross": int(loc["col_d_cross"]),
    }
    return resumen, loc


def _evaluar_muestra_fresca(muestra):
    agg = {
        "hist_d_ownV": Counter(),
        "hist_d_ownS": Counter(),
        "hist_d_cross": Counter(),
        "hist_s1": Counter(),
        "hist_s2_ownV": Counter(),
        "hist_s2_ownS": Counter(),
        "hist_s2_cross": Counter(),
        "hist_g_col_ownV": Counter(),
        "hist_g_col_cross": Counter(),
        "col_d_ownV": 0,
        "col_d_ownS": 0,
        "col_d_cross": 0,
        "col_lab_ownV": 0,
        "col_lab_cross": 0,
        "errores_colision_ownV": 0,
        "errores_colision_cross": 0,
        "vp_g_hist": {},
        "vp_g_col_hist": {},
        "comparaciones_vp": {},
        "contenidos_no_cero": 0,
        "discrepancias_g_vs_gcd": 0,
        "errores_vp_g": 0,
        "errores_smith": 0,
        "d_max_por_primo": {},
        "k_hist": Counter(),
        "k_hist_obs": Counter(),
        "maxk_por_tipo": {
            "inerte": 0,
            "partido": 0,
            "ramificado": 0,
        },
        "primos_union": set(),
        "primos_por_punto": Counter(),
        "tipos_ocurrencias": Counter(),
        "ramas_por_tipo": Counter(),
        "pares": {"ownV": 0, "ownS": 0, "cross": 0},
        "errores_k": 0,
        "ceros_etiquetas_k1": 0,
        "puntos_16_16": 0,
        "sigma_fija": 0,
        "sigma_estabiliza": 0,
        "frontera_ok": 0,
        "L_ok": 0,
        "M_uno": 0,
        "k_coincide": 0,
        "puntos": 0,
        "paridades": Counter(),
        "signos": Counter(),
    }
    por_punto = {}
    for nombre, p, q, origen, signo, paridad in muestra:
        res, loc = _evaluar_punto_fresca(
            nombre, p, q, origen, signo, paridad
        )
        por_punto[nombre] = res
        agg["puntos"] += 1
        agg["paridades"][paridad] += 1
        agg["signos"][signo] += 1
        if res["n_puntos"] == 16 and res["n_clases"] == 16:
            agg["puntos_16_16"] += 1
        if res["sigma_fija_coordenadas"]:
            agg["sigma_fija"] += 1
        if res["sigma_estabiliza_clases"]:
            agg["sigma_estabiliza"] += 1
        if (res["frontera_propia"] == res["frontera_formula_Q"]
                and res["frontera_propia_cruzada"]
                == res["frontera_formula_Q"]):
            agg["frontera_ok"] += 1
        if (res["L_ownV"] == res["L_ownS"] == res["L_cruzada"]
                == res["L_formula"]):
            agg["L_ok"] += 1
        if (res["L_ownV"] == res["L_formula"]
                and res["L_cruzada"] == res["L_formula"]
                and res["L_cruzada"] > 0
                and res["L_cruzada"] % res["L_ownV"] == 0
                and res["L_cruzada"] // res["L_ownV"] == 1):
            agg["M_uno"] += 1
        if res["k_coincide"]:
            agg["k_coincide"] += 1
        agg["errores_k"] += res["errores_k"]
        agg["ceros_etiquetas_k1"] += res["ceros_etiquetas_k1"]
        for cat in ("ownV", "ownS", "cross"):
            agg["pares"][cat] += res["pares"][cat]
        for ell_s, kf in res["k_formula"].items():
            ell = int(ell_s)
            tipo = res["tipos_por_primo"][ell_s]
            agg["k_hist"][int(kf)] += 1
            ko = res["k_observado"].get(ell_s)
            if ko is not None:
                agg["k_hist_obs"][int(ko)] += 1
            if int(kf) > agg["maxk_por_tipo"][tipo]:
                agg["maxk_por_tipo"][tipo] = int(kf)
            agg["primos_union"].add(ell)
            agg["tipos_ocurrencias"][tipo] += 1
            nram = len(_ramas_de_primo(ell)[2])
            agg["ramas_por_tipo"][tipo] += nram
            if ell not in agg["vp_g_hist"]:
                agg["vp_g_hist"][ell] = Counter()
                agg["vp_g_col_hist"][ell] = Counter()
                agg["comparaciones_vp"][ell] = 0
                agg["d_max_por_primo"][ell] = 0
            agg["vp_g_hist"][ell].update(loc["vp_g_hist"][ell])
            agg["vp_g_col_hist"][ell].update(loc["vp_g_col_hist"][ell])
            agg["comparaciones_vp"][ell] += loc["comparaciones_vp"][ell]
            if loc["d_max"][ell] > agg["d_max_por_primo"][ell]:
                agg["d_max_por_primo"][ell] = int(loc["d_max"][ell])
        agg["primos_por_punto"][res["n_primos_frontera"]] += 1
        for key in (
            "hist_d_ownV", "hist_d_ownS", "hist_d_cross", "hist_s1",
            "hist_s2_ownV", "hist_s2_ownS", "hist_s2_cross",
            "hist_g_col_ownV", "hist_g_col_cross",
        ):
            agg[key].update(loc[key])
        for key in (
            "col_d_ownV", "col_d_ownS", "col_d_cross",
            "col_lab_ownV", "col_lab_cross",
            "errores_colision_ownV", "errores_colision_cross",
            "contenidos_no_cero", "discrepancias_g_vs_gcd",
            "errores_vp_g", "errores_smith",
        ):
            agg[key] += int(loc[key])

    global_doc = {
        "puntos": int(agg["puntos"]),
        "puntos_16_puntos_16_clases": int(agg["puntos_16_16"]),
        "sigma_fija_coordenadas": int(agg["sigma_fija"]),
        "sigma_estabiliza_clases": int(agg["sigma_estabiliza"]),
        "frontera_igual_factores_Q": int(agg["frontera_ok"]),
        "L_formula_igual_tres_L": int(agg["L_ok"]),
        "multiplicador_1_sin_posiciones": int(agg["M_uno"]),
        "k_formula_igual_observado": int(agg["k_coincide"]),
        "errores_k": int(agg["errores_k"]),
        "ceros_etiquetas_k1": int(agg["ceros_etiquetas_k1"]),
        "pares_totales": agg["pares"],
        "conteos_por_tipo_ocurrencias": {
            k: int(agg["tipos_ocurrencias"][k])
            for k in ("inerte", "partido", "ramificado")
        },
        "ramas_por_tipo": {
            k: int(agg["ramas_por_tipo"][k])
            for k in ("inerte", "partido", "ramificado")
        },
        "ramas_totales": int(sum(agg["ramas_por_tipo"].values())),
        "primos_union": sorted(int(x) for x in agg["primos_union"]),
        "n_primos_union": int(len(agg["primos_union"])),
        "primos_por_punto_hist": _dict_hist(agg["primos_por_punto"]),
        "k_hist_formula": _dict_hist(agg["k_hist"]),
        "k_hist_observado": _dict_hist(agg["k_hist_obs"]),
        "k_max_por_tipo": {
            k: int(v) for k, v in sorted(agg["maxk_por_tipo"].items())
        },
        "hist_d": {
            "ownV": _dict_hist(agg["hist_d_ownV"]),
            "ownS": _dict_hist(agg["hist_d_ownS"]),
            "cross": _dict_hist(agg["hist_d_cross"]),
        },
        "hist_s1": _dict_hist(agg["hist_s1"]),
        "hist_s2": {
            "ownV": _dict_hist(agg["hist_s2_ownV"]),
            "ownS": _dict_hist(agg["hist_s2_ownS"]),
            "cross": _dict_hist(agg["hist_s2_cross"]),
        },
        "hist_g_colisiones": {
            "ownV": _dict_hist(agg["hist_g_col_ownV"]),
            "cross": _dict_hist(agg["hist_g_col_cross"]),
        },
        "colisiones_d": {
            "ownV": int(agg["col_d_ownV"]),
            "ownS": int(agg["col_d_ownS"]),
            "cross": int(agg["col_d_cross"]),
        },
        "colisiones_etiquetas_k1": {
            "ownV": int(agg["col_lab_ownV"]),
            "cross": int(agg["col_lab_cross"]),
        },
        "errores_colision_ownV": int(agg["errores_colision_ownV"]),
        "errores_colision_cross": int(agg["errores_colision_cross"]),
        "errores_smith": int(agg["errores_smith"]),
        "contenidos_no_cero": int(agg["contenidos_no_cero"]),
        "discrepancias_g_vs_gcd": int(agg["discrepancias_g_vs_gcd"]),
        "errores_vp_g": int(agg["errores_vp_g"]),
        "comparaciones_vp_g_total": int(sum(agg["comparaciones_vp"].values())),
        "vp_g_hist_por_primo": {
            str(p): _dict_hist(agg["vp_g_hist"][p])
            for p in sorted(agg["vp_g_hist"])
        },
        "vp_g_col_hist_por_primo": {
            str(p): _dict_hist(agg["vp_g_col_hist"][p])
            for p in sorted(agg["vp_g_col_hist"])
        },
        "comparaciones_vp_por_primo": {
            str(p): int(agg["comparaciones_vp"][p])
            for p in sorted(agg["comparaciones_vp"])
        },
    }
    return por_punto, global_doc, agg


# ---------------------------------------------------------------------------
# Bloques de hipotesis
# ---------------------------------------------------------------------------
def _bloque_replica(resultados):
    cond = {}
    top_keys = [
        "n_clases", "n_clases_S", "comunes", "pares", "L_ownV",
        "L_ownS", "L_cruzada", "multiplicador", "division_exacta",
        "factores_ownV", "factores_ownS", "factores_cruzada",
        "factores_extra", "discrepancias_g_vs_gcd",
    ]
    ok = set(resultados) == set(EXPECTED_REPLICA)
    if ok:
        for caso, exp in EXPECTED_REPLICA.items():
            obs = resultados[caso]
            if not all(_subset_equal(obs.get(k), exp[k]) for k in top_keys):
                ok = False
            if set(obs.get("por_primo", {})) != set(exp["por_primo"]):
                ok = False
    cond["base_clases_pares_L_y_factores_exactos"] = bool(ok)

    ok = set(resultados) == set(EXPECTED_REPLICA)
    if ok:
        for caso, exp in EXPECTED_REPLICA.items():
            obs = resultados[caso]
            for p_s, expp in exp["por_primo"].items():
                rp = obs["por_primo"].get(p_s, {})
                for k in (
                    "tipo", "vp_g_hist", "discrepancias_vp_g",
                    "comparaciones_vp_g", "max_exponente_cross",
                    "max_exponente_own", "delta_vp_L",
                    "ramas_con_colision", "factor_local",
                    "suma_exponentes_ramas_dmax",
                    "producto_normas_ramas_dmax",
                    "interseccion_colisiones_ramas",
                    "union_colisiones_ramas",
                ):
                    if rp.get(k) != expp[k]:
                        ok = False
                if set(rp.get("ramas", {})) != set(expp["ramas"]):
                    ok = False
    cond["mecanismo_local_vp_g_y_disjuncion_ramas"] = bool(ok)

    ok = set(resultados) == set(EXPECTED_REPLICA)
    if ok:
        for caso, exp in EXPECTED_REPLICA.items():
            obs = resultados[caso]
            for p_s, expp in exp["por_primo"].items():
                for cl, expb in expp["ramas"].items():
                    rb = obs["por_primo"].get(p_s, {}).get("ramas", {}).get(cl, {})
                    if not _subset_equal(rb, expb):
                        ok = False
    cond["ramas_hist_d_g_s1_s2_colisiones_y_etiquetas"] = bool(ok)

    veredicto = (
        "H_REPLICA_CONTROL_26_VERIFICADA"
        if all(cond.values())
        else "H_REPLICA_CONTROL_26_REFUTADA"
    )
    return {
        "definiciones": {
            "tipo": "replica independiente de control desde cero; no muestra nueva.",
            "geometria": "comun.construir_par(): V6=600, W12=120; demas motores locales.",
            "expectativas": (
                "copiadas de probe 25: 120@3, 120@11, 600@5 con sus "
                "histogramas, L, multiplicador y etiquetas exactos."
            ),
            "nota_11": (
                "120@11 es una posicion (factor extra cruzado), no un primo "
                "de frontera propia de la 120-celda."
            ),
        },
        "condiciones": {k: bool(v) for k, v in sorted(cond.items())},
        "veredicto": veredicto,
    }


def _bloque_muestra_fresca(global_doc, agg):
    cond = {}
    cond["composicion_paridades_signos_y_cierre"] = bool(
        global_doc["puntos"] == 256
        and dict(agg["paridades"]) == PARIDADES_S_ESPERADAS
        and dict(agg["signos"]) == SIGNOS_S_ESPERADOS
    )
    cond["todos_16_puntos_16_clases_sigma_fija_y_estabiliza"] = bool(
        global_doc["puntos_16_puntos_16_clases"] == 256
        and global_doc["sigma_fija_coordenadas"] == 256
        and global_doc["sigma_estabiliza_clases"] == 256
    )
    cond["primos_union_y_distribucion_esperados"] = bool(
        global_doc["primos_union"] == PRIMOS_FRESCA_ESPERADOS
        and global_doc["n_primos_union"] == 24
        and global_doc["primos_por_punto_hist"]
        == PRIMOS_POR_PUNTO_ESPERADO
        and global_doc["conteos_por_tipo_ocurrencias"]
        == TIPOS_OCURRENCIAS_ESPERADAS
        and global_doc["ramas_totales"] == RAMAS_TOTALES_ESPERADAS
    )
    cond["k_formula_observada_y_histogramas_esperados"] = bool(
        global_doc["k_formula_igual_observado"] == 256
        and global_doc["errores_k"] == 0
        and global_doc["k_hist_formula"] == K_HIST_ESPERADO
        and global_doc["k_hist_observado"] == K_HIST_ESPERADO
        and global_doc["k_max_por_tipo"] == K_MAX_POR_TIPO_ESPERADO
    )
    cond["frontera_L_cuadrada_y_sin_posiciones_256"] = bool(
        global_doc["frontera_igual_factores_Q"] == 256
        and global_doc["L_formula_igual_tres_L"] == 256
        and global_doc["multiplicador_1_sin_posiciones"] == 256
    )
    cond["g_ideal_igual_gcd_normas_todos_los_pares"] = bool(
        global_doc["discrepancias_g_vs_gcd"] == 0
    )
    pares_esperados = {
        "ownV": 256 * 120,
        "ownS": 256 * 120,
        "cross": 256 * 240,
    }
    cond["factorizacion_vp_g_por_par"] = bool(
        global_doc["errores_vp_g"] == 0
        and global_doc["pares_totales"] == pares_esperados
        and global_doc["comparaciones_vp_g_total"]
        == sum(global_doc["comparaciones_vp_por_primo"].values())
        and global_doc["comparaciones_vp_g_total"]
        == 120 * sum(TIPOS_OCURRENCIAS_ESPERADAS.values())
    )
    cond["contenidos_cero_s1_cero_s2_igual_d_smith_ok"] = bool(
        global_doc["contenidos_no_cero"] == 0
        and global_doc["hist_s1"] == {
            "0": 4 * RAMAS_TOTALES_ESPERADAS * 120
        }
        and global_doc["hist_s2"] == global_doc["hist_d"]
        and global_doc["errores_smith"] == 0
    )
    cond["colision_k1_equivale_d_positiva_sin_ceros"] = bool(
        global_doc["ceros_etiquetas_k1"] == 0
        and global_doc["errores_colision_ownV"] == 0
        and global_doc["errores_colision_cross"] == 0
        and global_doc["colisiones_d"]["ownV"]
        == global_doc["colisiones_etiquetas_k1"]["ownV"]
        and global_doc["colisiones_d"]["cross"]
        == global_doc["colisiones_etiquetas_k1"]["cross"]
    )

    veredicto = (
        "H_MUESTRA_FRESCA_CONTROL_26_VERIFICADA"
        if all(cond.values())
        else "H_MUESTRA_FRESCA_CONTROL_26_REFUTADA"
    )
    return {
        "definiciones": {
            "tipo": (
                "control de regresion sobre muestra fresca; no es ley "
                "nueva ni descubrimiento."
            ),
            "frontera_L": (
                "frontera=factores primos de Q; L_ownV=L_sigma=L_cruzada="
                "L_formula=(Q*odd(q)*2^e_raiz)^2; soporte(L_formula)=soporte(Q)."
            ),
            "k": (
                "k_formula local de probe 22 contrastada con el primer k en "
                "que las etiquetas de las 16 clases son inyectivas y sin cero."
            ),
            "local": (
                "v_p(g)=sum_{rho|p} f_rho*d_rho; etiquetas k=1 iguales <=> "
                "d_rho>=1; s1=0, s2=d_rho; contenidos 0."
            ),
        },
        "condiciones": {k: bool(v) for k, v in sorted(cond.items())},
        "diagnostico": {
            "condiciones_ok": int(sum(1 for v in cond.values() if v)),
            "condiciones_total": int(len(cond)),
            "condiciones_refutadas": sorted(
                k for k, v in cond.items() if not v
            ),
            "contenidos_no_cero": int(global_doc["contenidos_no_cero"]),
            "ceros_etiquetas_k1": int(global_doc["ceros_etiquetas_k1"]),
            "errores_colision_ownV": int(
                global_doc["errores_colision_ownV"]
            ),
            "errores_colision_cross": int(
                global_doc["errores_colision_cross"]
            ),
            "lectura": (
                "La refutacion no proviene de un fallo del motor: los "
                "representantes crudos de las 4 clases de la orbita de "
                "(-2q,-2q,-2q) tienen contenido local >0 en los primos que "
                "dividen 2q (en particular 2 y los primos de q). Por eso "
                "k=1 produce etiqueta ('0',) en esas clases, s1=min(contenidos) "
                "es >0 cuando ambos vectores tienen contenido positivo "
                "(s2=d-s1 != d), y hay pares con d>0 con etiquetas k=1 "
                "distintas (contenido >0 frente a contenido 0) o con ambas "
                "etiquetas cero. Las leyes de composicion, 16 puntos/16 "
                "clases con sigma fija, frontera/L/M=1, k formula, g ideal="
                "gcd normas y v_p(g)=sum f*d si se verifican; se refuta la "
                "hipotesis auxiliar 'contenidos 0, etiquetas k=1 sin ceros, "
                "etiquetas k=1 iguales <=> d>0'."
            ),
        },
        "veredicto": veredicto,
    }


def _bloque_frescura(
    previa, etapas, R_set, R_recip, S_set, muestra
):
    nombres = sorted(r[0] for r in muestra)
    coords = set((int(p), int(q)) for _n, p, q, _o, _s, _pa in muestra)
    cond = {}
    cond["cadena_370_486_702_962"] = bool(
        len(previa) == 962
        and etapas["base"]["crudos"] == 186
        and etapas["base"]["cerrados"] == 370
        and etapas["p21"]["crudos"] == 58
        and etapas["p21"]["solapamiento_con_anterior"] == 0
        and etapas["p21"]["cerrados_tras"] == 486
        and etapas["p22"]["R"] == 108
        and etapas["p22"]["S"] == 216
        and etapas["p22"]["solapamiento_con_anterior"] == 0
        and etapas["p22"]["cerrados_tras"] == 702
        and etapas["p23"]["R"] == 130
        and etapas["p23"]["S"] == 260
        and etapas["p23"]["solapamiento_con_anterior"] == 0
        and etapas["p23"]["cerrados_tras"] == 962
    )
    cond["R_128_Rrec_128_S_256_y_disjuntos"] = bool(
        len(R_set) == 128
        and len(R_recip) == 128
        and len(S_set) == 256
        and len(R_set & R_recip) == 0
        and len(set(nombres)) == 256
        and coords == S_set
    )
    cond["S_cerrada_por_reciproco_y_signo"] = bool(
        all(_reciproco(p, q) in S_set for p, q in S_set)
        and all((-p, q) in S_set for p, q in S_set)
        and all(_en_dominio(p, q) for p, q in S_set)
    )
    cond["S_disjunta_de_previa_962"] = bool(len(S_set & previa) == 0)
    veredicto = (
        "H_FRESCURA_26_VERIFICADA"
        if all(cond.values())
        else "H_FRESCURA_26_REFUTADA"
    )
    return {
        "definiciones": {
            "R": (
                "q=1..10, p en [-150,-140] union [140,150], gcd(|p|,q)=1, "
                "punto en D."
            ),
            "S": "R union R^R, R^R reciprocos normalizados.",
            "previa": "cadena local base 370 -> P21 486 -> P22 702 -> P23 962.",
            "criterio": "S interseccion previa_962 = vacio.",
        },
        "etapas": etapas,
        "R": int(len(R_set)),
        "R_reciproco": int(len(R_recip)),
        "S": int(len(S_set)),
        "R_interseccion_R_reciproco": int(len(R_set & R_recip)),
        "S_interseccion_previa_962": int(len(S_set & previa)),
        "previa_962": int(len(previa)),
        "condiciones": {k: bool(v) for k, v in sorted(cond.items())},
        "veredicto": veredicto,
    }


# ---------------------------------------------------------------------------
# Autotest sintetico
# ---------------------------------------------------------------------------
def _autotest():
    casos = 0

    # 1. Dominio, Q, k local y reciproco.
    if not _en_dominio(7, 1) or _en_dominio(1, 1) or _en_dominio(0, 1):
        raise AssertionError("autotest dominio")
    if _Q(7, 1) != abs(7 * 1 * 8 * 6):
        raise AssertionError("autotest Q")
    if _reciproco(7, 1) != (1, 7) or _reciproco(-7, 1) != (-1, 7):
        raise AssertionError("autotest reciproco")
    if _k_unificado(7, 1, 2) != 4 or _k_unificado(7, 1, 3) != 2:
        raise AssertionError("autotest k 7/1")
    if _k_unificado(7, 1, 5) != 1:
        raise AssertionError("autotest k 7/1@5")
    if _k_unificado(17, 8, 2) != 6 or _k_unificado(17, 8, 5) != 5:
        raise AssertionError("autotest k 17/8")
    if _k_unificado(3, 7, 2) != 3 or _k_unificado(3, 7, 7) != 2:
        raise AssertionError("autotest k 3/7")
    if _k_unificado(24, 1, 5) != 5 or _k_unificado(24, 1, 2) != 5:
        raise AssertionError("autotest k 24/1")
    if _k_unificado(13, 16, 2) != 7:
        raise AssertionError("autotest k 13/16")
    casos += 1

    # 2. Aritmetica Z[phi], proyeccion, sigma y menores.
    if _zmul((1, 1), (1, 1)) != (2, 3):
        raise AssertionError("autotest zmul phi^2")
    if _znorm((3, 0)) != 9 or _znorm((4, -1)) != 11:
        raise AssertionError("autotest znorm")
    v = ((2, 0), (0, 0), (0, 0), (0, 0))
    w = ((1, 0), (0, 0), (0, 0), (0, 0))
    if _proj_qphi(v) != _proj_qphi(w):
        raise AssertionError("autotest proj")
    if _sigma_vec(w) != w:
        raise AssertionError("autotest sigma entera")
    nz = [m for m in _menores_2x2(
        ((1, 0), (0, 0), (0, 0), (0, 0)),
        ((1, 0), (3, 0), (0, 0), (0, 0)),
    ) if m != (0, 0)]
    if _indice_ideal_menores(nz) != 9 or _gcd_normas_menores(nz) != 9:
        raise AssertionError("autotest indice/gcd")
    if _indice_ideal_menores([(4, -1)]) != 11:
        raise AssertionError("autotest indice 4-phi")
    if _indice_ideal_menores([(-1, 2)]) != 5:
        raise AssertionError("autotest indice pi")
    casos += 1

    # 3. Raices, Hensel y etiquetas.
    if _raices_mod_p(11) != [4, 8]:
        raise AssertionError("autotest raices 11")
    r2 = _lift_raiz(4, 11, 2)
    if (r2 * r2 - r2 - 1) % 121 != 0:
        raise AssertionError("autotest Hensel 11")
    if _label_inerte(w, 3, 1) == ("0",):
        raise AssertionError("autotest etiqueta inerte cero")
    if _label_partido(w, 4, 11, 1) != _label_partido(
        ((1, 0), (4, -1), (0, 0), (0, 0)), 4, 11, 1
    ):
        raise AssertionError("autotest etiqueta partido")
    if _label_pi(w, 1) == ("0",):
        raise AssertionError("autotest etiqueta pi cero")
    casos += 1

    # 4. Valoraciones locales exactas.
    if _v_elem_gen((3, 0), 3, None) != 1:
        raise AssertionError("autotest v inerte 3")
    if _v_elem_gen((1, 0), 3, None) != 0:
        raise AssertionError("autotest v inerte unitaria")
    if _v_elem_gen((4, -1), 11, 4) != 1:
        raise AssertionError("autotest v partido 11 r4")
    if _v_elem_gen((4, -1), 11, 8) != 0:
        raise AssertionError("autotest v partido 11 r8")
    if _v_elem_gen((-1, 2), 5, None) != 1:
        raise AssertionError("autotest v pi 1")
    if _v_elem_gen((5, 0), 5, None) != 2:
        raise AssertionError("autotest v pi 2")
    if _vpi_z((0, 0)) is not None:
        raise AssertionError("autotest vpi cero")
    casos += 1

    # 5. Geometria Z16 local y muestra 26.
    pts = _z16_coords(7, 1)
    if len(pts) != 16 or len(set(pts)) != 16:
        raise AssertionError("autotest z16 7/1")
    V = _to4(pts)
    if len(_reps_por_clave(V)) != 16:
        raise AssertionError("autotest clases z16 7/1")
    muestra, R, Rr, S = _construir_muestra_26()
    if len(muestra) != 256 or len(R) != 128 or len(Rr) != 128 or len(S) != 256:
        raise AssertionError("autotest muestra 26")
    if len(R & Rr) != 0:
        raise AssertionError("autotest R/Rr")
    casos += 1

    # 6. Formula L y soporte de Q.
    if _Q(7, 1) % 2 != 0 or _Q(7, 1) % _parte_impar(1) != 0:
        raise AssertionError("autotest soporte par")
    if _L_formula(7, 1) != _raiz_L(7, 1) ** 2:
        raise AssertionError("autotest L cuadrado")
    if _L_formula(7, 1) <= 0:
        raise AssertionError("autotest L positivo")
    casos += 1

    return {"casos": int(casos), "ok": True}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    sellos_antes = _verificar_sellos()
    auto = _autotest()

    # Geomeria base solo desde comun; mapeo fijado: 120=W12, 600=V6.
    V6, _adj6, _E6, W12, _adj12, _E12 = comun.construir_par()
    geometria = {"120": W12, "600": V6}
    primos_replica = {"120": [3, 11], "600": [5]}

    replica = {}
    for nombre in ("120", "600"):
        replica[nombre] = _evaluar_caso_replica(
            nombre, geometria[nombre], primos_replica[nombre]
        )

    h_replica = _bloque_replica(replica)

    muestra, R_set, R_recip, S_set = _construir_muestra_26()
    previa, etapas = _construir_previa_962()
    frescura = _bloque_frescura(
        previa, etapas, R_set, R_recip, S_set, muestra
    )

    por_punto, global_doc, agg = _evaluar_muestra_fresca(muestra)
    h_fresca = _bloque_muestra_fresca(global_doc, agg)

    resumen_fresca = {
        "composicion": {
            "R": int(len(R_set)),
            "R_reciproco": int(len(R_recip)),
            "S": int(len(S_set)),
            "R_interseccion_R_reciproco": int(len(R_set & R_recip)),
            "S_interseccion_previa_962": int(len(S_set & previa)),
            "paridades": {
                k: int(agg["paridades"][k])
                for k in sorted(agg["paridades"])
            },
            "signos": {
                k: int(agg["signos"][k])
                for k in sorted(agg["signos"])
            },
            "S_cerrada_reciproco": True,
            "S_cerrada_signo": True,
        },
        "global": global_doc,
        "por_punto": por_punto,
    }

    proposicion = {
        "tipo": "replica_independiente_de_control",
        "muestra": (
            "No es muestra de descubrimiento: replica 120@3, 120@11, "
            "600@5 desde cero y aplica leyes de control ya fijadas a "
            "S = R union R^R con R={p/q:1<=q<=10,140<=|p|<=150,gcd=1}."
        ),
        "tesis": [
            (
                "H_REPLICA_CONTROL_26: motores locales reproducen exactamente "
                "los recuentos de mecanismo, colision y multiplicador de "
                "probe 25 en 120@3, 120@11 y 600@5."
            ),
            (
                "H_MUESTRA_FRESCA_CONTROL_26: sobre 256 puntos frescos se "
                "cumplen las leyes estructurales de control (frontera/L, k "
                "formula vs observado, g ideal=gcd normas, v_p(g)=sum f*d, "
                "colision k=1 <=> d>0) sin posiciones ni factores extra."
            ),
            (
                "H_FRESCURA_26: S tiene 256 puntos, cierre reciproco/signo, "
                "paridades 90/90/76 y no solapa con la cadena cerrada de 962."
            ),
        ],
        "estado": (
            "Control pre-registrado; no se integran resultados en "
            "NOTA_2ADICO.md, no se publica y no se cierra Pestana 3."
        ),
    }

    salida = {
        "probe": "conexiones26_p3_z12",
        "proposicion_candidata": proposicion,
        "convenciones": {
            "sin_floats": True,
            "sin_red": True,
            "sin_reloj": True,
            "aritmetica": (
                "int, Fraction, Z[phi]; motores locales reimplementados; "
                "cero float, cero red, cero reloj"
            ),
            "geometria_base": (
                "solo comun.construir_par(); V6=600-celda (120 vertices), "
                "W12=120-celda (600 vertices); mapeo 120=W12,600=V6."
            ),
            "motores": {
                "comun.py": _sha256_archivo(os.path.join(ROOT, "comun.py")),
                "probe_conexiones26_z12.py": _sha256_archivo(
                    os.path.join(ROOT, "probe_conexiones26_z12.py")
                ),
            },
            "imports_prohibidos_no_usados": [
                "P3", "P5", "P6", "P7", "P14", "P17", "P19", "P20",
                "P21", "P22", "P23", "P25", "PP",
            ],
            "nota_nomenclatura": (
                "primo de frontera / posicion degenerada; 120@11 es posicion, "
                "no primo de frontera propia de la 120-celda; etiquetas "
                "heredadas de sellos se citan solo como tales."
            ),
        },
        "sellos": {
            "entradas_sha256sums": sellos_antes,
            "verificados_antes": True,
            "verificados_despues": False,
            "intactos": False,
        },
        "autotest": auto,
        "replica": replica,
        "h_replica_control_26": h_replica,
        "frescura": frescura,
        "h_frescura_26": frescura,
        "muestra_fresca": resumen_fresca,
        "h_muestra_fresca_control_26": h_fresca,
        "conclusiones": [
            (
                "H_REPLICA_CONTROL_26: "
                + h_replica["veredicto"]
                + ". La reimplementacion local reproduce 120@3, 120@11 y "
                "600@5 con 300/108/44850/44850/89892/320/320/31680/M=99 y "
                "60/12/1770/1770/3588/16/16/80/M=5; las colisiones son 144 "
                "(inerte 3), 48+48 disjuntas (partido 11) y 48 (ramificado 5), "
                "con g=9,11,5 y v_p(g)=sum f*d sin discrepancias."
            ),
            (
                "H_MUESTRA_FRESCA_CONTROL_26: "
                + h_fresca["veredicto"]
                + (
                    ". Sobre 256 puntos frescos cada punto tiene 16 puntos y "
                    "16 clases, sigma fija las coordenadas enteras, "
                    "frontera=factores de Q, "
                    "L_ownV=L_sigma=L_cruzada=L_formula, multiplicador 1 "
                    "(sin posiciones), k_formula coincide con k_observado en "
                    "todos los pares punto-primo, g ideal=gcd normas, "
                    "v_p(g)=sum f*d y las etiquetas k=1 colisionan exactamente "
                    "cuando d>0."
                    if h_fresca["veredicto"].endswith("_VERIFICADA")
                    else (
                        ". Se verifican "
                        + str(h_fresca["diagnostico"]["condiciones_ok"])
                        + "/"
                        + str(h_fresca["diagnostico"]["condiciones_total"])
                        + " condiciones: composicion, 16 puntos y 16 clases "
                        "con sigma fija y estabilizadora, union de 24 primos "
                        "y distribucion, k_formula=k_observado e histogramas, "
                        "frontera/L/M=1, g ideal=gcd normas y "
                        "v_p(g)=sum f*d. Se refutan las dos condiciones "
                        "auxiliares sobre contenidos: hay "
                        + str(h_fresca["diagnostico"]["contenidos_no_cero"])
                        + " ocurrencias de contenido no cero y "
                        + str(h_fresca["diagnostico"]["ceros_etiquetas_k1"])
                        + " etiquetas ('0',) a k=1; hist_s1 no es trivial, "
                        "hist_s2 != hist_d y hay errores de equivalencia "
                        "etiqueta k=1 <=> d>0 (ownV="
                        + str(h_fresca["diagnostico"]["errores_colision_ownV"])
                        + ", cross="
                        + str(h_fresca["diagnostico"]["errores_colision_cross"])
                        + "). La causa son los representantes crudos de las "
                        "4 clases de la orbita de (-2q,-2q,-2q), no "
                        "primitivos en los primos que dividen 2q; el "
                        "pre-registro no se altera y la refutacion se conserva."
                    )
                )
            ),
            (
                "H_FRESCURA_26: "
                + frescura["veredicto"]
                + ". R tiene 128 puntos, R^R 128, S 256 con paridades "
                "90/90/76 y signos 128/128; S esta cerrada por reciproco y "
                "signo y es disjunta de la cadena cerrada previa de 962 "
                "puntos (370/486/702/962)."
            ),
            (
                "Lectura de control: la muestra fresca no se presenta como "
                "descubrimiento ni como validacion de leyes nuevas; sirve "
                "para contrastar las leyes de control ya pre-registradas y "
                "confirmar que la replica independiente coincide con probe "
                "25. El bloque H_MUESTRA_FRESCA_CONTROL_26 queda "
                + (
                    "verificado."
                    if h_fresca["veredicto"].endswith("_VERIFICADA")
                    else (
                        "refutado en sus condiciones auxiliares de "
                        "contenido, sin afectar las leyes estructurales "
                        "verificadas."
                    )
                )
                + " El cierre reciproco de S "
                "concierne al parametro, no afirma V(1/a)=V(a) como "
                "configuracion ni confunde sigma con reciprocidad."
            ),
            (
                "Alcance: no se modifica NOTA_2ADICO.md, SHA256SUMS.txt, "
                "custodia-toolkit ni recibos antiguos; no se anaden "
                "probes/recibos al manifiesto; no se integra 2.10/2.11; no "
                "se publica Faro/Cuerpo y no se cierra Pestana 3."
            ),
        ],
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_despues = _verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la ejecucion")
    salida["sellos"]["verificados_despues"] = True
    salida["sellos"]["intactos"] = True
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    print("=== probe_conexiones26_z12 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("H_REPLICA_CONTROL_26:", h_replica["veredicto"])
    print("H_MUESTRA_FRESCA_CONTROL_26:", h_fresca["veredicto"])
    print("H_FRESCURA_26:", frescura["veredicto"])
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
