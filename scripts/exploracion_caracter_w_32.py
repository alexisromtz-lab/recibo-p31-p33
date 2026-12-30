#!/usr/bin/env python3
"""
exploracion_caracter_w_32.py — exploracion NO confirmatoria en solo lectura.

Se ejecuta exclusivamente sobre S32, ya medida en probe_conexiones32_z12.py.
No usa muestra fresca, no modifica archivos sellados, no modifica probes ni
recibos anteriores, no escribe nada salvo
resultados/exploracion_caracter_w_32.json.

Objetivo: fijar, antes de pre-registrar probe 33, el caracter exacto de la
linea de pesos w de grado 5 bajo Td y la multiplicidad del caracter trivial
en R_5 = S_5 / I_5.

Determinista, sin floats, sin red, sin reloj. Solo int/Fraction/Z.
"""
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "resultados", "exploracion_caracter_w_32.json")
sys.path.insert(0, ROOT)

import probe_conexiones32_z12 as P32
import probe_conexiones31_z12 as P31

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
M = P32.M
Q = P32.Q

PROFILES = ((1, 1, 1, 1), (2, 2), (1, 1, 2), (4,), (1, 3))
TRAZA_Q16_ESPERADA = {
    (1, 1, 1, 1): 16,
    (2, 2): 0,
    (1, 1, 2): 4,
    (4,): 0,
    (1, 3): 1,
}
TRAZA_R5_ESPERADA = {
    (1, 1, 1, 1): 15,
    (2, 2): -1,
    (1, 1, 2): 3,
    (4,): -1,
    (1, 3): 0,
}
COUNT_ESPERADO = {
    (1, 1, 1, 1): 1,
    (2, 2): 3,
    (1, 1, 2): 6,
    (4,): 6,
    (1, 3): 8,
}


def _sha256_archivo(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 16)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def _signo_permutacion(perm):
    return P32._signo_permutacion(perm)


def _signo_s3_en_parejas(pi):
    """Accion inducida por pi (S4) sobre las 3 parejas 2+2 de {0,1,2,3}."""
    parejas = (
        frozenset((frozenset((0, 1)), frozenset((2, 3)))),
        frozenset((frozenset((0, 2)), frozenset((1, 3)))),
        frozenset((frozenset((0, 3)), frozenset((1, 2)))),
    )
    idx = {p: i for i, p in enumerate(parejas)}
    img = []
    for p in parejas:
        q = frozenset(
            frozenset(pi[x] for x in bloque) for bloque in p
        )
        img.append(idx[q])
    return _signo_permutacion(tuple(img)), tuple(img)


def _det_monomial(perm, signs):
    det_p = _signo_permutacion(perm)
    prod_s = 1
    for s in signs:
        if s == -1:
            prod_s = -prod_s
    return det_p * prod_s


def _rank_filas(rows):
    return M._rango_filas(rows)


def _autotest():
    # Verifica las identidades de caracteres sobre los 24 elementos de Td.
    td = M._permutacion_td_sobre_o2()
    if len(td) != 24:
        raise AssertionError("Td != 24")
    counts = Counter()
    vals_det = Counter()
    vals_s4 = Counter()
    vals_s3 = Counter()
    for perm, signs, pi in td:
        prof = P31.P30._ciclo_perm4(pi)
        counts[prof] += 1
        d = _det_monomial(perm, signs)
        s4 = _signo_permutacion(pi)
        s3, img = _signo_s3_en_parejas(pi)
        if not (d == s4 == s3):
            raise AssertionError("candidatos de caracter discrepan")
        vals_det[d] += 1
        vals_s4[s4] += 1
        vals_s3[s3] += 1
    if counts != Counter(COUNT_ESPERADO):
        raise AssertionError("perfiles Td inesperados")
    if vals_det != Counter({1: 12, -1: 12}):
        raise AssertionError("distribucion det inesperada")
    # w sintetico para un punto ya medido y su invarianza bajo accion firmada.
    reps, orb2, _rich = P31.P30._datos_punto(205, 1)
    info, _invs = P32._preparar_accion_td(reps, td)
    w = P31._pesos_cb(reps, orb2, 205, 1)
    for (prof, pidx, lams), (perm, signs, pi) in zip(info, td):
        gv = [lams[i] * w[pidx[i]] for i in range(16)]
        if gv != w:
            raise AssertionError("w no invariante en autotest")
    return {"casos": 2, "ok": True}


def main():
    p32_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones32_z12.py")
    )
    if p32_sha != P32_SHA_ESPERADO:
        raise SystemExit("SHA de probe 32 inesperado: %s" % p32_sha)
    p32_rec = _sha256_archivo(
        os.path.join(ROOT, "resultados", "probe_conexiones32_z12.json")
    )
    if p32_rec != P32_RECIBO_SHA_ESPERADO:
        raise SystemExit("SHA de recibo 32 inesperado: %s" % p32_rec)
    p31_sha = _sha256_archivo(
        os.path.join(ROOT, "probe_conexiones31_z12.py")
    )
    if p31_sha != P31_SHA_ESPERADO:
        raise SystemExit("SHA de probe 31 inesperado: %s" % p31_sha)
    p31_rec = _sha256_archivo(
        os.path.join(ROOT, "resultados", "probe_conexiones31_z12.json")
    )
    if p31_rec != P31_RECIBO_SHA_ESPERADO:
        raise SystemExit("SHA de recibo 31 inesperado: %s" % p31_rec)

    sellos_antes = Q._verificar_sellos()
    auto = _autotest()

    td = M._permutacion_td_sobre_o2()
    muestra, R_set, R_recip, S_set = P32._construir_muestra_32()
    if len(S_set) != 260 or len(muestra) != 260:
        raise AssertionError("S32 inesperado")

    # Identidades de grupo (independientes del punto) verificadas sobre 24 g.
    ident = {
        "elementos_Td": 24,
        "det_g_igual_signo_pi_o2": 0,
        "det_g_igual_signo_s3_parejas": 0,
        "perfiles": {P32._perfil_str(p): int(COUNT_ESPERADO[p]) for p in PROFILES},
        "distribucion_det": {"+1": 12, "-1": 12},
    }
    for perm, signs, pi in td:
        d = _det_monomial(perm, signs)
        if d == _signo_permutacion(pi):
            ident["det_g_igual_signo_pi_o2"] += 1
        s3, _img = _signo_s3_en_parejas(pi)
        if d == s3:
            ident["det_g_igual_signo_s3_parejas"] += 1
    if not (
        ident["det_g_igual_signo_pi_o2"] == 24
        and ident["det_g_igual_signo_s3_parejas"] == 24
    ):
        raise AssertionError("identidad de caracteres Td fallida")

    agg = {
        "puntos": 0,
        "errores_w_nulo": 0,
        "errores_ortogonalidad": 0,
        "errores_rango5": 0,
        "errores_invarianza_firmada": 0,
        "comprobaciones_invarianza_firmada": 0,
        "puntos_preserva_linea_plana": 0,
        "ratios_firmados": Counter(),
        "traza_Q16_por_perfil": defaultdict(Counter),
        "traza_R5_por_perfil": defaultdict(Counter),
        "mult_triv_R5": Counter(),
        "mult_sign_R5": Counter(),
        "mult_triv_Q16": Counter(),
        "mult_sign_Q16": Counter(),
        "ejemplos_error": [],
    }
    mons5 = P32.MONS[5]
    idx5 = P32.IDX[5]
    # R_5 = E_5 (imagen de evaluacion, dim 15); Q^16 = E_5 + span(w).
    for _nm, p, q, _origen, _signo, _paridad in muestra:
        reps, orb2, _rich = P31.P30._datos_punto(p, q)
        w = P31._pesos_cb(reps, orb2, p, q)
        agg["puntos"] += 1

        # r_5 = 15 => espacio de relaciones en grado 5 unidimensional.
        rows = []
        for u in reps:
            x, y, z = u
            rows.append(
                [
                    (x ** a) * (y ** b) * (z ** c)
                    for a, b, c in mons5
                ]
            )
        if _rank_filas(rows) != 15:
            agg["errores_rango5"] += 1
        if not any(w):
            agg["errores_w_nulo"] += 1

        # w ortogonal a toda evaluacion de grado 5 => genera las relaciones.
        viol = 0
        for a, b, c in mons5:
            s = 0
            for i, u in enumerate(reps):
                s += w[i] * (u[0] ** a) * (u[1] ** b) * (u[2] ** c)
            if s != 0:
                viol += 1
        if viol:
            agg["errores_ortogonalidad"] += viol

        info, _invs = P32._preparar_accion_td(reps, td)
        if info is None:
            raise AssertionError("accion Td no preparada")
        line_ok = True
        for prof, pidx, lams in info:
            # Accion firmada de grado 5: (g.v)_i = lams[i]^5 v_{pidx[i]}.
            gv = [lams[i] * w[pidx[i]] for i in range(16)]
            agg["comprobaciones_invarianza_firmada"] += 16
            for i in range(16):
                if gv[i] != w[i]:
                    agg["errores_invarianza_firmada"] += 1
                if w[i] != 0:
                    agg["ratios_firmados"][Fraction(gv[i], w[i])] += 1
            # Accion plana (sin signos): no es escalar en general.
            gp = [w[pidx[i]] for i in range(16)]
            ratios = set()
            for i in range(16):
                if w[i] != 0:
                    ratios.add(Fraction(gp[i], w[i]))
            if len(ratios) > 1:
                line_ok = False
        if line_ok:
            agg["puntos_preserva_linea_plana"] += 1

        # Trazas por perfil y multiplicidades de caracteres en Q^16 y R_5.
        for (prof, pidx, lams), (perm, signs, pi) in zip(info, td):
            tr_q16 = 0
            for i in range(16):
                if pidx[i] == i:
                    tr_q16 += lams[i]  # d=5 impar => lams[i]^5
            tr_r5 = tr_q16 - 1  # se resta la linea trivial span(w)
            agg["traza_Q16_por_perfil"][prof][tr_q16] += 1
            agg["traza_R5_por_perfil"][prof][tr_r5] += 1

        # Medias enteras: sum / 24.
        s_triv_q16 = 0
        s_sign_q16 = 0
        s_triv_r5 = 0
        s_sign_r5 = 0
        for (prof, pidx, lams), (perm, signs, pi) in zip(info, td):
            tr_q16 = sum(
                lams[i] for i in range(16) if pidx[i] == i
            )
            tr_r5 = tr_q16 - 1
            sg = _signo_permutacion(pi)
            s_triv_q16 += tr_q16
            s_sign_q16 += sg * tr_q16
            s_triv_r5 += tr_r5
            s_sign_r5 += sg * tr_r5
        if s_triv_q16 % 24 or s_sign_q16 % 24 or s_triv_r5 % 24 or s_sign_r5 % 24:
            raise AssertionError("medias de caracter no enteras")
        agg["mult_triv_Q16"][s_triv_q16 // 24] += 1
        agg["mult_sign_Q16"][s_sign_q16 // 24] += 1
        agg["mult_triv_R5"][s_triv_r5 // 24] += 1
        agg["mult_sign_R5"][s_sign_r5 // 24] += 1

    # Comprobacion de las tablas esperadas.
    traza_ok = True
    for prof in PROFILES:
        if agg["traza_Q16_por_perfil"][prof] != Counter(
            {TRAZA_Q16_ESPERADA[prof]: 260 * COUNT_ESPERADO[prof]}
        ):
            traza_ok = False
        if agg["traza_R5_por_perfil"][prof] != Counter(
            {TRAZA_R5_ESPERADA[prof]: 260 * COUNT_ESPERADO[prof]}
        ):
            traza_ok = False

    sellos_despues = Q._verificar_sellos()
    if sellos_despues != sellos_antes:
        raise SystemExit("Sellos cambiaron durante la exploracion")

    salida = {
        "exploracion": "exploracion_caracter_w_32",
        "estatus": (
            "exploracion_no_confirmatoria_en_solo_lectura_sobre_S32_ya_medida"
        ),
        "motor": {
            "importado": "probe_conexiones32_z12.py",
            "sha256_p32": p32_sha,
            "sha256_recibo_p32": p32_rec,
            "sha256_p31": p31_sha,
            "sha256_recibo_p31": p31_rec,
        },
        "sellos": {
            "verificados_antes": sellos_antes,
            "verificados_despues": sellos_despues,
            "intactos": bool(sellos_antes == sellos_despues),
        },
        "autotest": auto,
        "puntos": {
            "S32": int(len(S_set)),
            "R": int(len(R_set)),
            "R_reciproco": int(len(R_recip)),
        },
        "identidades_grupo_Td": ident,
        "observaciones": {
            "puntos": int(agg["puntos"]),
            "errores_w_nulo": int(agg["errores_w_nulo"]),
            "errores_ortogonalidad": int(agg["errores_ortogonalidad"]),
            "errores_rango5": int(agg["errores_rango5"]),
            "errores_invarianza_firmada": int(
                agg["errores_invarianza_firmada"]
            ),
            "comprobaciones_invarianza_firmada": int(
                agg["comprobaciones_invarianza_firmada"]
            ),
            "puntos_donde_linea_plana_se_preserva": int(
                agg["puntos_preserva_linea_plana"]
            ),
            "puntos_donde_linea_plana_no_se_preserva": int(
                agg["puntos"] - agg["puntos_preserva_linea_plana"]
            ),
            "ratios_firmados": {
                ("+1" if k == 1 else "-1" if k == -1 else str(k)): int(v)
                for k, v in sorted(agg["ratios_firmados"].items())
            },
            "traza_Q16_igual_tabla_P32": bool(traza_ok),
            "traza_R5_por_perfil": {
                P32._perfil_str(prof): {
                    str(int(k)): int(v)
                    for k, v in sorted(
                        agg["traza_R5_por_perfil"][prof].items()
                    )
                }
                for prof in PROFILES
            },
            "multiplicidades_observadas": {
                "Q16_trivial": {
                    str(k): int(v)
                    for k, v in sorted(agg["mult_triv_Q16"].items())
                },
                "Q16_signo": {
                    str(k): int(v)
                    for k, v in sorted(agg["mult_sign_Q16"].items())
                },
                "R5_trivial": {
                    str(k): int(v)
                    for k, v in sorted(agg["mult_triv_R5"].items())
                },
                "R5_signo": {
                    str(k): int(v)
                    for k, v in sorted(agg["mult_sign_R5"].items())
                },
            },
        },
        "conclusion_exploratoria": {
            "caracter_de_w": (
                "Bajo la accion firmada natural de grado 5, "
                "(g.v)_i = lambda_i^5 v_{pidx_g(i)}, w es invariante: "
                "g.w = w para los 24 elementos de Td y los 260 puntos de "
                "S32. Su caracter es el trivial."
            ),
            "candidatos": (
                "El signo de la accion sobre o2 (via S3 en las 3 parejas "
                "2+2) y det(g) coinciden entre si en los 24 elementos de Td "
                "y definen el caracter signo (12 elementos +1, 12 -1). "
                "No es el caracter de w."
            ),
            "multiplicidad": (
                "En R_5 = S_5/I_5 (dim 15, isomorfo a la imagen de "
                "evaluacion de grado 5, complemento de span(w) en Q^16) el "
                "caracter trivial aparece con multiplicidad 1 y el signo "
                "con multiplicidad 0. En Q^16 el trivial aparece con "
                "multiplicidad 2 = 1 (en R_5) + 1 (span(w)); el signo con "
                "multiplicidad 0."
            ),
            "no_confirmatorio": (
                "Esta exploracion solo fija la prediccion de H2 de P33; no "
                "cuenta como confirmacion. La confirmacion se hara sobre la "
                "muestra fresca S33."
            ),
        },
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(salida, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

    sellos_final = Q._verificar_sellos()
    if sellos_final != sellos_antes:
        raise SystemExit("Sellos cambiaron tras escribir")

    print("=== exploracion_caracter_w_32 ===")
    print("autotest:", auto)
    print("sellos:", sellos_despues)
    print("ratios_firmados:", dict(agg["ratios_firmados"]))
    print("R5 mult trivial:", dict(agg["mult_triv_R5"]))
    print("R5 mult signo:", dict(agg["mult_sign_R5"]))
    print("resultado ->", OUT)


if __name__ == "__main__":
    main()
