# Recibo Nivel 2 — Bloque P31–P33 (v1.0.0)

Verificación computacional con protocolo reproducible sobre el bloque P31–P33:
`V(a)` como intersección completa de 16 puntos en `P²` para `a ∈ D`, con
muestras frescas disjuntas y control P26.

- **Texto principal:** [`RECIBO.md`](RECIBO.md) (firmado 2026-12-30).
- **Autor:** José Alexis Román Martínez (ORCID `0009-0001-9116-075X`).
- **DOI:** `10.5281/zenodo.25799024` (DOI de concepto;
  https://doi.org/10.5281/zenodo.25799024). El DOI de esta versión se enlaza
  desde el registro de Zenodo del concepto.
- **Repositorio:** https://github.com/alexisromtz-lab/recibo-p31-p33 (release
  `v1.0`).
- **Estado:** versión 1.0.0 final, depositada en Zenodo.
- **Licencia:** texto CC-BY 4.0 (`LICENSE-CC-BY-4.0.txt`); código MIT
  (`LICENSE`).
- **Límite:** este recibo no es un teorema; es una verificación computacional
  con protocolo reproducible. No afirma resultados para todo `D` fuera del
  alcance declarado en `RECIBO.md`.

## Verificación rápida y prueba de mutación

Desde la raíz del paquete:

```sh
python3 -B verificar_recibo.py recibos/
python3 -B test_mutacion.py
```

`verificar_recibo.py` comprueba el manifiesto raíz, los 20 sellos previos
(`sellos/SHA256SUMS.txt`, digest
`8c6187d7366df5985ed7073c94cb49677a5fd43866432a03127a7bebaea872a5`), los
SHA-256 congelados de scripts y recibos, y la estructura de los recibos
P26–P33. `test_mutacion.py` exige 4/4 casos sanos aceptados y 6/6
manipulaciones detectadas.

## Reproducción completa

```sh
python3 -B verificar_recibo.py recibos/ --reproducir
```

Re-ejecuta P26–P33 en un directorio temporal con `python3 -B` y
`PYTHONDONTWRITEBYTECODE=1`, y compara los recibos generados byte a byte con
los congelados en `recibos/`. No modifica los archivos sellados del paquete.

## Contenido del paquete

- `RECIBO.md` — recibo firmado; `RECIBO_P31_P33.sha256` y
  `manifests/RECIBO.sha256` congelan su SHA-256 final.
- `manifests/EVIDENCIA.sha256` — hashes de evidencia P26–P33 y exploración
  citada.
- `scripts/` — `comun.py`, probes P26–P33 y `exploracion_caracter_w_32.py`
  (exploración no confirmatoria citada por P33).
- `recibos/` — recibos JSON congelados de P26–P33 y exploración.
- `sellos/` — copia de los 20 archivos sellados previos y su
  `SHA256SUMS.txt`; se verifica con `cd sellos && sha256sum -c SHA256SUMS.txt`.
- `LICENSE` (MIT), `LICENSE-CC-BY-4.0.txt` (CC-BY 4.0), `CITATION.cff`,
  `.zenodo.json` y `MANIFIESTO.sha256` (cubre todos los archivos del paquete).

## Cómo citar

José Alexis Román Martínez (2026). *Recibo Nivel 2 — Bloque P31–P33: `V(a)`
como intersección completa de 16 puntos en `P²`*. Zenodo. Versión 1.0.0.
DOI de concepto: `10.5281/zenodo.25799024`.
https://doi.org/10.5281/zenodo.25799024
