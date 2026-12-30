#!/usr/bin/env python3
"""Verificación determinista del Recibo Nivel 2 (P31-P33).

Uso:
    python3 -B verificar_recibo.py [RECIBOS_DIR] [--reproducir]

Sin --reproducir comprueba: MANIFIESTO.sha256, sellos 20/20, congelación de
RECIBO.md, evidencia P26-P33 (scripts y recibos) y estructura de los recibos.
Con --reproducir re-ejecuta P26-P33 en un directorio temporal y compara byte a
byte con los recibos congelados. Sin floats, sin red y sin reloj.
"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))

DIGEST_SELLOS = (
    "8c6187d7366df5985ed7073c94cb49677a5fd43866432a03127a7bebaea872a5"
)
SHA256SUMS = "SHA256SUMS.txt"
MANIFIESTO = "MANIFIESTO.sha256"

SCRIPTS = {
    "comun.py":
        "442d29c052dc975e4b8dacae88d94a8b2e18b7ae82177f552da4948192107bb6",
    "probe_conexiones26_z12.py":
        "957c922c04692f269ca1a1881344195c2637e9236f7b47865f79b586489964d7",
    "probe_conexiones27_z12.py":
        "5b090a8c3b305c1e2100c197ccf36e4483abede4eda975f31a333c636d8fd0a0",
    "probe_conexiones28_z12.py":
        "314528807d7973a0c2ea3e8b5652a251357f7eb7bec9f26de548ccb88d9554c1",
    "probe_conexiones29_z12.py":
        "82e94067315590fee12fb7f7392552d716ed27d3a041d6fe4d91e59b7cbb5c88",
    "probe_conexiones30_z12.py":
        "39ef36a345962a5cbfe103851d5506a88b33af76df911d05ae9bed3e4d3c0525",
    "probe_conexiones31_z12.py":
        "db680d6e56c5af21c155284162d15d676b9c2f6244797f367108f57e65d4f1ed",
    "probe_conexiones32_z12.py":
        "65c0f4617fbbf7c0ae2cd75c817bec6606a4df1f3c74644c006cd89fe99f312b",
    "probe_conexiones33_z12.py":
        "1da07624b662ce0c93a86d7787b5055ed4d514f198a1408821f5cafcc922f2a1",
    "exploracion_caracter_w_32.py":
        "f0148f8d6f4e550ba6df1e6b041383c41eb84909725e363fd7de5aa611b40712",
}

RECIBOS = {
    "probe_conexiones26_z12.json":
        "bc5cc22c5148362f011ec26abe1b19f823fc79d65ecdcf236d30889506ade7c1",
    "probe_conexiones27_z12.json":
        "d285f24a7d10c8a4bfba7129858034197d4b177278b136650471386895dc4f6c",
    "probe_conexiones28_z12.json":
        "1ab4d782ae7b6c7a6cb987b1793dfa62dae64933eb2eaa13e6d2a4dea1258e99",
    "probe_conexiones29_z12.json":
        "3a427beae9006ba8f1b077db079d802bc50ec9b8511c5bfc1e419b32001bab8f",
    "probe_conexiones30_z12.json":
        "24c0926ead9d9e194eaa8cd04504c2e22b97d47a21aca66f056815a9cd6ae771",
    "probe_conexiones31_z12.json":
        "ebebbe83fef71d196af758f18d3052669193448e1d79eb2b64c637bc535aba35",
    "probe_conexiones32_z12.json":
        "be4caa9e5b2fca34c9ce72c32222f35b3b5dbaefebf64aaed203a74d7c38955d",
    "probe_conexiones33_z12.json":
        "f73e8869ae94d43f6342b5e7f9095fdb4ac2e07dc1c16722a40aa7902630e02a",
    "exploracion_caracter_w_32.json":
        "c785254621b872dcd642222eb6bc30e6e99fb1e72bb1de1f81980f5195d9487d",
}

AUTOTEST_CASOS = {
    26: 6, 27: 5, 28: 4, 29: 4, 30: 7, 31: 6, 32: 5, 33: 5,
}

MUESTRA_S = {
    26: 256, 27: 276, 28: 272, 29: 284,
    30: 260, 31: 284, 32: 260, 33: 260,
}

VEREDICTOS = {
    26: {
        "h_frescura_26": "H_FRESCURA_26_VERIFICADA",
        "h_replica_control_26": "H_REPLICA_CONTROL_26_VERIFICADA",
        "h_muestra_fresca_control_26":
            "H_MUESTRA_FRESCA_CONTROL_26_REFUTADA",
    },
    27: {
        "h_contenido_orbita_27": "H_CONTENIDO_ORBITA_27_VERIFICADA",
        "h_normalizacion_obstruccion_27":
            "H_NORMALIZACION_OBSTRUCCION_27_VERIFICADA",
        "h_simetria_d4_27": "H_SIMETRIA_D4_27_VERIFICADA",
    },
    28: {
        "h_dual_incidencia_28": "H_DUAL_INCIDENCIA_28_VERIFICADA",
        "h_incidencia_proyectiva_28":
            "H_INCIDENCIA_PROYECTIVA_28_VERIFICADA",
        "h_razon_cruzada_28": "H_RAZON_CRUZADA_28_VERIFICADA",
        "h_sombra_reduccion_28": "H_SOMBRA_REDUCCION_28_VERIFICADA",
    },
    29: {
        "h_automorfismo_moduli_29":
            "H_AUTOMORFISMO_MODULI_29_VERIFICADA",
        "h_conicas_29": "H_CONICAS_29_VERIFICADA",
        "h_sombra_tipos_29": "H_SOMBRA_TIPOS_29_VERIFICADA",
    },
    30: {
        "h_composicion_conicas_30":
            "H_COMPOSICION_CONICAS_30_VERIFICADA",
        "h_diagonales_30": "H_DIAGONALES_30_VERIFICADA",
        "h_incidencia_o2_30": "H_INCIDENCIA_O2_30_VERIFICADA",
        "h_orbitas_td_conicas_30": "H_ORBITAS_TD_CONICAS_30_VERIFICADA",
    },
    31: {
        "h_cuarticas_31": "H_CUARTICAS_31_VERIFICADA",
        "h_dependencia_grado_5_31":
            "H_DEPENDENCIA_GRADO_5_31_VERIFICADA",
        "h_funcion_hilbert_31": "H_FUNCION_HILBERT_31_VERIFICADA",
        "h_generacion_31": "H_GENERACION_31_VERIFICADA",
        "h_representacion_td_31": "H_REPRESENTACION_TD_31_VERIFICADA",
    },
    32: {
        "h_equivarianza_pesos_32":
            "H_EQUIVARIANZA_PESOS_32_VERIFICADA",
        "h_hilbert_estabilizacion_32":
            "H_HILBERT_ESTABILIZACION_32_VERIFICADA",
        "h_representacion_grados_altos_32":
            "H_REPRESENTACION_GRADOS_ALTOS_32_VERIFICADA",
        "h_resolucion_koszul_32": "H_RESOLUCION_KOSZUL_32_VERIFICADA",
    },
    33: {
        "h_caracter_w_33": "H_CARACTER_W_33_VERIFICADA",
        "h_lugar_excepcional_33": "H_LUGAR_EXCEPCIONAL_33_VERIFICADA",
        "h_reciprocidad_33": "H_RECIPROCIDAD_33_VERIFICADA",
        "h_saturacion_bezout_33": "H_SATURACION_BEZOUT_33_VERIFICADA",
        "h_uniformidad_rango_mayor_33":
            "H_UNIFORMIDAD_RANGO_MAYOR_33_VERIFICADA",
    },
}

SELLOS_ESPERADOS = {
    "comun.py",
    "smith_2adico.py",
    "perfil_2adico.py",
    "geometria_pi.py",
    "autotest_smith_2adico.py",
    "NOTA_2ADICO.md",
    "resultados/perfil_2adico_completo.json",
    "resultados/geometria_pi.json",
    "probe_vf_2adico.py",
    "resultados/probe_vf_2adico.json",
    "probe_schur_universalidad.py",
    "resultados/probe_schur_universalidad.json",
    "probe_orbitas_600_y_24.py",
    "resultados/probe_orbitas_600_y_24.json",
    "probe_frank_kasper.py",
    "resultados/probe_frank_kasper.json",
    "probe_teorema_desacoplo.py",
    "resultados/probe_teorema_desacoplo.json",
    "probe_proyeccion_f4.py",
    "resultados/probe_proyeccion_f4.json",
}

REQUERIDOS = {
    "RECIBO.md",
    "README.md",
    "RECIBO_P31_P33.sha256",
    "CITATION.cff",
    ".zenodo.json",
    "LICENSE",
    "LICENSE-CC-BY-4.0.txt",
    "verificar_recibo.py",
    "test_mutacion.py",
    "manifests/RECIBO.sha256",
    "manifests/EVIDENCIA.sha256",
    "sellos/SHA256SUMS.txt",
}
REQUERIDOS |= {"scripts/" + n for n in SCRIPTS}
REQUERIDOS |= {"recibos/" + n for n in RECIBOS}
REQUERIDOS |= {"sellos/" + n for n in SELLOS_ESPERADOS}


class ErrorVerificacion(Exception):
    pass


def _sha256(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        while True:
            bloque = f.read(1 << 16)
            if not bloque:
                break
            h.update(bloque)
    return h.hexdigest()


def _es_hex64(texto):
    if len(texto) != 64:
        return False
    return all(c in "0123456789abcdef" for c in texto)


def _parse_sums(ruta):
    if not os.path.isfile(ruta):
        raise ErrorVerificacion("no existe %s" % os.path.basename(ruta))
    entradas = {}
    orden = []
    with open(ruta, "r", encoding="utf-8") as f:
        for num, linea in enumerate(f, 1):
            texto = linea.rstrip("\n")
            if not texto.strip():
                continue
            partes = texto.split(None, 1)
            if len(partes) != 2:
                raise ErrorVerificacion(
                    "%s:%d: linea mal formada" % (ruta, num)
                )
            digest, rel = partes[0], partes[1].strip()
            if not _es_hex64(digest):
                raise ErrorVerificacion(
                    "%s:%d: SHA-256 invalido" % (ruta, num)
                )
            if (
                not rel
                or rel.startswith("/")
                or rel.startswith("\\")
                or ".." in rel.split("/")
                or rel.split("/")[0] == ""
            ):
                raise ErrorVerificacion(
                    "%s:%d: ruta no permitida" % (ruta, num)
                )
            if rel in entradas:
                raise ErrorVerificacion(
                    "%s:%d: ruta duplicada: %s" % (ruta, num, rel)
                )
            entradas[rel] = digest
            orden.append(rel)
    if not entradas:
        raise ErrorVerificacion("%s: sin entradas" % ruta)
    return entradas, orden


def verificar_manifiesto(root):
    entradas, _ = _parse_sums(os.path.join(root, MANIFIESTO))
    actuales = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        filenames.sort()
        for d in dirnames:
            if d == "__pycache__":
                raise ErrorVerificacion(
                    "residuo __pycache__ en el paquete: %s"
                    % os.path.relpath(os.path.join(dirpath, d), root)
                )
        for nombre in filenames:
            if nombre.endswith(".pyc"):
                raise ErrorVerificacion("residuo .pyc en el paquete")
            ruta = os.path.join(dirpath, nombre)
            rel = os.path.relpath(ruta, root).replace(os.sep, "/")
            if rel == MANIFIESTO:
                continue
            if os.path.islink(ruta):
                raise ErrorVerificacion("enlace simbolico no permitido: %s"
                                        % rel)
            actuales[rel] = ruta
    faltan = sorted(set(entradas) - set(actuales))
    sobran = sorted(set(actuales) - set(entradas))
    if faltan:
        raise ErrorVerificacion(
            "faltan archivos del manifiesto: %s" % ", ".join(faltan)
        )
    if sobran:
        raise ErrorVerificacion(
            "archivos no listados en manifiesto: %s" % ", ".join(sobran)
        )
    for rel in sorted(entradas):
        if _sha256(actuales[rel]) != entradas[rel]:
            raise ErrorVerificacion(
                "hash de manifiesto no coincide: %s" % rel
            )
    for req in sorted(REQUERIDOS):
        if req not in entradas:
            raise ErrorVerificacion(
                "falta archivo requerido en el paquete: %s" % req
            )
    return len(entradas)


def verificar_congelacion(root):
    recibo = os.path.join(root, "RECIBO.md")
    if not os.path.isfile(recibo):
        raise ErrorVerificacion("falta RECIBO.md")
    h = _sha256(recibo)
    for rel in ("RECIBO_P31_P33.sha256", "manifests/RECIBO.sha256"):
        entradas, _ = _parse_sums(os.path.join(root, rel))
        if set(entradas) != {"RECIBO.md"}:
            raise ErrorVerificacion("%s debe congelar solo RECIBO.md" % rel)
        if entradas["RECIBO.md"] != h:
            raise ErrorVerificacion(
                "SHA-256 congelado de RECIBO.md no coincide en %s" % rel
            )
    return h


def verificar_evidencia(root):
    evidencia = {}
    for nombre, digest in SCRIPTS.items():
        evidencia["scripts/" + nombre] = digest
    for nombre, digest in RECIBOS.items():
        evidencia["recibos/" + nombre] = digest
    entradas, _ = _parse_sums(
        os.path.join(root, "manifests", "EVIDENCIA.sha256")
    )
    if set(entradas) != set(evidencia):
        raise ErrorVerificacion(
            "manifests/EVIDENCIA.sha256 no contiene exactamente la evidencia"
        )
    for rel in sorted(evidencia):
        if entradas[rel] != evidencia[rel]:
            raise ErrorVerificacion(
                "hash inesperado en EVIDENCIA.sha256: %s" % rel
            )
        ruta = os.path.join(root, rel)
        if not os.path.isfile(ruta):
            raise ErrorVerificacion("falta archivo de evidencia: %s" % rel)
        if _sha256(ruta) != evidencia[rel]:
            raise ErrorVerificacion(
                "SHA-256 de evidencia no coincide: %s" % rel
            )
    return len(evidencia)


def verificar_sellos(root):
    dir_sellos = os.path.join(root, "sellos")
    sums = os.path.join(dir_sellos, SHA256SUMS)
    if not os.path.isfile(sums):
        raise ErrorVerificacion("falta sellos/SHA256SUMS.txt")
    if _sha256(sums) != DIGEST_SELLOS:
        raise ErrorVerificacion(
            "digest de sellos/SHA256SUMS.txt no coincide"
        )
    entradas, _ = _parse_sums(sums)
    if set(entradas) != SELLOS_ESPERADOS:
        raise ErrorVerificacion(
            "sellos/SHA256SUMS.txt no contiene las 20 entradas esperadas"
        )
    if len(entradas) != 20:
        raise ErrorVerificacion("se esperaban 20 sellos")
    for rel in sorted(entradas):
        ruta = os.path.join(dir_sellos, rel)
        if not os.path.isfile(ruta):
            raise ErrorVerificacion("falta archivo sellado: %s" % rel)
        if _sha256(ruta) != entradas[rel]:
            raise ErrorVerificacion("sello roto: %s" % rel)
    return len(entradas)


def _resolver_dir_recibos(root, arg):
    if arg is None:
        candidatos = [os.path.join(root, "recibos")]
    else:
        if os.path.isabs(arg):
            candidatos = [arg]
        else:
            candidatos = [os.path.abspath(arg), os.path.join(root, arg)]
    for c in candidatos:
        if os.path.isdir(c):
            return os.path.abspath(c)
    raise ErrorVerificacion("no existe el directorio de recibos: %s"
                            % (arg if arg is not None else "recibos"))


def _comprobar_sellos_json(n, d):
    sellos = d.get("sellos")
    if not isinstance(sellos, dict):
        raise ErrorVerificacion("P%d: falta bloque sellos" % n)
    if sellos.get("intactos") is not True:
        raise ErrorVerificacion("P%d: sellos no intactos" % n)
    if n == 26:
        entradas = sellos.get("entradas_sha256sums")
        if not isinstance(entradas, dict):
            raise ErrorVerificacion("P26: falta entradas_sha256sums")
        if (
            entradas.get("lineas") != 20
            or entradas.get("ok") is not True
            or entradas.get("sha256_sums") != DIGEST_SELLOS
            or sellos.get("verificados_antes") is not True
            or sellos.get("verificados_despues") is not True
        ):
            raise ErrorVerificacion("P26: bloque sellos incoherente")
        return
    for clave in ("verificados_antes", "verificados_despues"):
        v = sellos.get(clave)
        if not isinstance(v, dict):
            raise ErrorVerificacion("P%d: falta %s" % (n, clave))
        if (
            v.get("lineas") != 20
            or v.get("ok") is not True
            or v.get("sha256_sums") != DIGEST_SELLOS
        ):
            raise ErrorVerificacion(
                "P%d: %s incoherente" % (n, clave)
            )


def _comprobar_recibo_probe(n, d):
    if not isinstance(d, dict):
        raise ErrorVerificacion("P%d: recibo no es objeto JSON" % n)
    auto = d.get("autotest")
    if (
        not isinstance(auto, dict)
        or auto.get("ok") is not True
        or auto.get("casos") != AUTOTEST_CASOS[n]
    ):
        raise ErrorVerificacion("P%d: autotest inesperado" % n)
    _comprobar_sellos_json(n, d)
    muestra = d.get("frescura") if n == 26 else d.get("muestra")
    if not isinstance(muestra, dict):
        raise ErrorVerificacion("P%d: falta muestra/frescura" % n)
    s = muestra.get("S")
    r = muestra.get("R")
    if s != MUESTRA_S[n]:
        raise ErrorVerificacion(
            "P%d: S esperado %d, obtenido %r" % (n, MUESTRA_S[n], s)
        )
    if r != s // 2:
        raise ErrorVerificacion("P%d: R inesperado" % n)
    if muestra.get("R_reciproco") != r:
        raise ErrorVerificacion("P%d: reciproco inesperado" % n)
    if muestra.get("R_interseccion_R_reciproco") != 0:
        raise ErrorVerificacion("P%d: R no disjunto de R^R" % n)
    esperados = VEREDICTOS[n]
    claves_h = sorted(k for k in d if k.startswith("h_"))
    if set(claves_h) != set(esperados):
        raise ErrorVerificacion("P%d: conjunto de veredictos inesperado" % n)
    for k, veredicto in esperados.items():
        bloque = d.get(k)
        if not isinstance(bloque, dict):
            raise ErrorVerificacion("P%d: %s no es objeto" % (n, k))
        if bloque.get("veredicto") != veredicto:
            raise ErrorVerificacion("P%d: veredicto inesperado en %s" % (n, k))
    if n == 26:
        conds_replica = d["h_replica_control_26"].get("condiciones", {})
        conds_frescura = d["h_frescura_26"].get("condiciones", {})
        conds_muestra = d[
            "h_muestra_fresca_control_26"
        ].get("condiciones", {})
        if (
            len(conds_replica) != 3
            or sum(1 for v in conds_replica.values() if v is True) != 3
        ):
            raise ErrorVerificacion("P26: replica no 3/3")
        if (
            len(conds_frescura) != 4
            or sum(1 for v in conds_frescura.values() if v is True) != 4
        ):
            raise ErrorVerificacion("P26: frescura no 4/4")
        if (
            len(conds_muestra) != 9
            or sum(1 for v in conds_muestra.values() if v is True) != 7
        ):
            raise ErrorVerificacion("P26: muestra fresca no 7/9")


def verificar_recibos(root, rec_dir):
    nombres = sorted(os.listdir(rec_dir))
    esperados = sorted(RECIBOS)
    if nombres != esperados:
        raise ErrorVerificacion(
            "directorio de recibos no contiene exactamente los 9 JSON esperados"
        )
    for nombre in esperados:
        ruta = os.path.join(rec_dir, nombre)
        if not os.path.isfile(ruta) or os.path.islink(ruta):
            raise ErrorVerificacion("recibo invalido: %s" % nombre)
        if _sha256(ruta) != RECIBOS[nombre]:
            raise ErrorVerificacion("SHA-256 de recibo no coincide: %s"
                                    % nombre)
        with open(ruta, "r", encoding="utf-8") as f:
            d = json.load(f)
        if nombre.startswith("probe_conexiones"):
            n = int(nombre[len("probe_conexiones"):][:2])
            _comprobar_recibo_probe(n, d)
        else:
            if not isinstance(d, dict):
                raise ErrorVerificacion("exploracion: JSON invalido")
            if d.get("estatus") != (
                "exploracion_no_confirmatoria_en_solo_lectura_sobre_S32_ya_medida"
            ):
                raise ErrorVerificacion("exploracion: estatus inesperado")
            auto = d.get("autotest")
            if (
                not isinstance(auto, dict)
                or auto.get("ok") is not True
                or auto.get("casos") != 2
            ):
                raise ErrorVerificacion("exploracion: autotest inesperado")
            if not isinstance(d.get("conclusion_exploratoria"), dict):
                raise ErrorVerificacion("exploracion: falta conclusion")
    return len(esperados)


def reproducir(root):
    with tempfile.TemporaryDirectory(prefix="recibo_p31_p33_") as tmp:
        sellos = os.path.join(root, "sellos")
        for dirpath, dirnames, filenames in os.walk(sellos):
            dirnames.sort()
            filenames.sort()
            rel_dir = os.path.relpath(dirpath, sellos)
            dst_dir = tmp if rel_dir == "." else os.path.join(tmp, rel_dir)
            os.makedirs(dst_dir, exist_ok=True)
            for nombre in filenames:
                shutil.copy2(
                    os.path.join(dirpath, nombre),
                    os.path.join(dst_dir, nombre),
                )
        for nombre in sorted(SCRIPTS):
            shutil.copy2(
                os.path.join(root, "scripts", nombre),
                os.path.join(tmp, nombre),
            )
        res_dir = os.path.join(tmp, "resultados")
        os.makedirs(res_dir, exist_ok=True)
        for nombre in sorted(RECIBOS):
            shutil.copy2(
                os.path.join(root, "recibos", nombre),
                os.path.join(res_dir, nombre),
            )
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        for n in range(26, 34):
            script = os.path.join(tmp, "probe_conexiones%d_z12.py" % n)
            proc = subprocess.run(
                [sys.executable, "-B", script],
                cwd=tmp,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            if proc.returncode != 0:
                detalle = (proc.stderr or proc.stdout or "").strip()
                if len(detalle) > 400:
                    detalle = detalle[-400:]
                raise ErrorVerificacion(
                    "P%d fallo al reproducir (RC %d): %s"
                    % (n, proc.returncode, detalle)
                )
            nombre = "probe_conexiones%d_z12.json" % n
            gen = os.path.join(res_dir, nombre)
            ref = os.path.join(root, "recibos", nombre)
            if not os.path.isfile(gen):
                raise ErrorVerificacion("P%d no genero su recibo" % n)
            with open(gen, "rb") as f1:
                b1 = f1.read()
            with open(ref, "rb") as f2:
                b2 = f2.read()
            if b1 != b2:
                raise ErrorVerificacion(
                    "P%d: recibo reproducido difiere del congelado" % n
                )
    return 8


def main(argv):
    reproducir_flag = False
    posicionales = []
    for arg in argv:
        if arg == "--reproducir":
            reproducir_flag = True
        elif arg in ("-h", "--help"):
            print(__doc__.strip())
            return 0
        elif arg.startswith("-"):
            raise ErrorVerificacion("opcion desconocida: %s" % arg)
        else:
            posicionales.append(arg)
    if len(posicionales) > 1:
        raise ErrorVerificacion("como maximo un directorio de recibos")
    rec_arg = posicionales[0] if posicionales else None
    n_manif = verificar_manifiesto(ROOT)
    h_recibo = verificar_congelacion(ROOT)
    n_evid = verificar_evidencia(ROOT)
    n_sellos = verificar_sellos(ROOT)
    rec_dir = _resolver_dir_recibos(ROOT, rec_arg)
    n_recibos = verificar_recibos(ROOT, rec_dir)
    print("manifiesto: %d archivos OK" % n_manif)
    print("recibo: SHA-256 %s OK" % h_recibo)
    print("evidencia: %d archivos OK" % n_evid)
    print("sellos: %d/20 OK" % n_sellos)
    print("recibos: %d/9 OK" % n_recibos)
    if reproducir_flag:
        n_rep = reproducir(ROOT)
        print("reproduccion: %d/8 probes byte a byte OK" % n_rep)
    print("VERIFICACION OK")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except ErrorVerificacion as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        sys.exit(1)
