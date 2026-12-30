#!/usr/bin/env python3
"""Prueba de mutación del verificador del Recibo Nivel 2 (P31-P33).

Exige 4/4 casos sanos aceptados (RC 0) y 6/6 manipulaciones detectadas
(RC distinto de 0). Trabaja solo sobre copias temporales; nunca modifica el
paquete original. Sin floats, sin red y sin reloj.
"""

import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))


def _sha256(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        while True:
            bloque = f.read(1 << 16)
            if not bloque:
                break
            h.update(bloque)
    return h.hexdigest()


def _copiar_paquete(destino):
    def ignorar(_dir, nombres):
        return [
            n for n in nombres
            if n == "__pycache__" or n.endswith(".pyc")
        ]

    shutil.copytree(ROOT, destino, ignore=ignorar)


def _recalcular_manifiesto(pkg):
    rutas = []
    for dirpath, dirnames, filenames in os.walk(pkg):
        dirnames.sort()
        filenames.sort()
        for nombre in filenames:
            ruta = os.path.join(dirpath, nombre)
            rel = os.path.relpath(ruta, pkg).replace(os.sep, "/")
            if rel == "MANIFIESTO.sha256":
                continue
            rutas.append(rel)
    rutas.sort()
    lineas = []
    for rel in rutas:
        lineas.append("%s  %s\n" % (_sha256(os.path.join(pkg, rel)), rel))
    with open(os.path.join(pkg, "MANIFIESTO.sha256"), "w",
              encoding="utf-8", newline="\n") as f:
        f.writelines(lineas)


def _ejecutar(pkg, args=(), cwd=None):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B",
         os.path.join(pkg, "verificar_recibo.py")] + list(args),
        cwd=pkg if cwd is None else cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    return proc.returncode, proc.stdout, proc.stderr


def _sano_1(pkg, _base):
    return _ejecutar(pkg)


def _sano_2(pkg, _base):
    return _ejecutar(pkg, ("recibos/",))


def _sano_3(pkg, base):
    return _ejecutar(pkg, cwd=base)


def _sano_4(pkg, base):
    return _ejecutar(pkg, (os.path.join(pkg, "recibos"),), cwd=base)


def _mutar_recibo(pkg, _base):
    with open(os.path.join(pkg, "RECIBO.md"), "a",
              encoding="utf-8", newline="\n") as f:
        f.write("\n")


def _mutar_script(pkg, _base):
    with open(os.path.join(pkg, "scripts", "probe_conexiones31_z12.py"),
              "a", encoding="utf-8", newline="\n") as f:
        f.write("\n# mutacion\n")
    _recalcular_manifiesto(pkg)


def _mutar_sello(pkg, _base):
    with open(os.path.join(pkg, "sellos", "comun.py"), "a",
              encoding="utf-8", newline="\n") as f:
        f.write("\n")
    _recalcular_manifiesto(pkg)


def _mutar_sums(pkg, _base):
    ruta = os.path.join(pkg, "sellos", "SHA256SUMS.txt")
    with open(ruta, "r", encoding="utf-8") as f:
        texto = f.read()
    if not texto or texto[0] not in "0123456789abcdef":
        raise RuntimeError("SHA256SUMS.txt inesperado")
    nuevo = ("0" if texto[0] != "0" else "1") + texto[1:]
    with open(ruta, "w", encoding="utf-8", newline="\n") as f:
        f.write(nuevo)
    _recalcular_manifiesto(pkg)


def _mutar_falta(pkg, _base):
    os.remove(os.path.join(pkg, "CITATION.cff"))
    _recalcular_manifiesto(pkg)


def _mutar_congelacion(pkg, _base):
    ruta = os.path.join(pkg, "RECIBO_P31_P33.sha256")
    with open(ruta, "r", encoding="utf-8") as f:
        texto = f.read()
    if not texto or texto[0] not in "0123456789abcdef":
        raise RuntimeError("RECIBO_P31_P33.sha256 inesperado")
    nuevo = ("0" if texto[0] != "0" else "1") + texto[1:]
    with open(ruta, "w", encoding="utf-8", newline="\n") as f:
        f.write(nuevo)
    _recalcular_manifiesto(pkg)


SANOS = [
    ("paquete_intacto", _sano_1),
    ("recibos_relativo", _sano_2),
    ("cwd_externo", _sano_3),
    ("recibos_absoluto", _sano_4),
]

MUTACIONES = [
    ("recibo_modificado", _mutar_recibo),
    ("script_modificado", _mutar_script),
    ("sello_modificado", _mutar_sello),
    ("sha256sums_modificado", _mutar_sums),
    ("archivo_requerido_ausente", _mutar_falta),
    ("congelacion_recibo_modificada", _mutar_congelacion),
]


def main():
    ok_sanos = 0
    ok_mutaciones = 0
    with tempfile.TemporaryDirectory(prefix="test_mutacion_") as base:
        for i, (nombre, accion) in enumerate(SANOS, 1):
            pkg = os.path.join(base, "sano_%d" % i)
            _copiar_paquete(pkg)
            rc, out, err = accion(pkg, base)
            bien = (
                rc == 0
                and "VERIFICACION OK" in out
                and "ERROR:" not in err
            )
            if bien:
                ok_sanos += 1
                print("sano %d/4 OK: %s" % (i, nombre))
            else:
                print("sano %d/4 FALLO: %s (RC %d)" % (i, nombre, rc))
        for i, (nombre, mutar) in enumerate(MUTACIONES, 1):
            pkg = os.path.join(base, "mut_%d" % i)
            _copiar_paquete(pkg)
            mutar(pkg, base)
            rc, _out, err = _ejecutar(pkg)
            bien = rc != 0 and "ERROR:" in err
            if bien:
                ok_mutaciones += 1
                print("manipulacion %d/6 detectada: %s" % (i, nombre))
            else:
                print(
                    "manipulacion %d/6 NO detectada: %s (RC %d)"
                    % (i, nombre, rc)
                )
    print(
        "test_mutacion: %d/4 sanos aceptados, %d/6 manipulaciones detectadas"
        % (ok_sanos, ok_mutaciones)
    )
    return 0 if ok_sanos == 4 and ok_mutaciones == 6 else 1


if __name__ == "__main__":
    sys.exit(main())
