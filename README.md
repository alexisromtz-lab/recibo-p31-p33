# Recibo Nivel 2 — Bloque P31–P33: `V(a)` como intersección completa de 16 puntos en `P²`

Verificación computacional con protocolo reproducible (Nivel 2, **no es un
teorema**). Para cada `a = p/q ∈ D`, `V(a) ⊂ P²` es una intersección completa
de dos cuárticas `Q_x, Q_y` con resolución mínima `0 → S(-8) → S(-4)² → S → R → 0`.

- **Autor:** José Alexis Román Martínez (independiente)
- **ORCID:** 0009-0001-9116-075X
- **Contacto:** alexis_romtz@hotmail.com · https://github.com/alexisromtz-lab
- **Versión:** 1.0.0 (post-DOI; fecha 2026-12-30)
- **DOI:** `10.5281/zenodo.25799025` (versión 1.0.0; concepto `10.5281/zenodo.25799024`) — https://doi.org/10.5281/zenodo.25799025
- **Repositorio:** https://github.com/alexisromtz-lab/recibo-p31-p33 (release `v1.0`)
- **Licencia:** texto CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`); código MIT (`LICENSE`); ver `LICENSES.md`

## Contenido

- `RECIBO.md` — recibo firmado pre-DOI; evidencia congelada en §13 y firma en §14.
- `RECIBO_P31_P33_v1.0.sha256` — SHA-256 del recibo final post-DOI.
- `scripts/` — árbol ejecutable P26–P33 más los 20 archivos sellados por `SHA256SUMS.txt` (copias sin modificar) y `resultados/`; permite re-ejecutar los probes en su lugar original.
- `receipts/` — copias canónicas de los JSON P26–P33 y `exploracion_caracter_w_32.json`.
- `manifests/SHA256SUMS.txt` — manifiesto sellado original (20 líneas, no modificado).
- `manifests/SHA256SUMS_P26_P33.txt` — hashes de scripts y recibos de P26–P33 (coinciden con `RECIBO.md` §13).
- `MANIFIESTO.sha256` — manifiesto raíz que cubre todos los archivos del paquete (excepto él mismo).
- `RELEASE_NOTES_v1.0.0.md`, `zenodo.md` — notas de release y registro del depósito Zenodo.
- `LICENSE`, `LICENSE-CC-BY-4.0.txt`, `LICENSES.md`, `CITATION.cff`, `.zenodo.json`.

## Verificación

```bash
sha256sum -c MANIFIESTO.sha256
sha256sum -c manifests/SHA256SUMS_P26_P33.txt
(cd scripts && sha256sum -c SHA256SUMS.txt)
```

La firma de `RECIBO.md` usa el prefijo anterior a `## 14. Firma y empaquetado`:
su SHA-256 coincide con el valor anotado en §14. El SHA-256 del archivo final
está en `RECIBO_P31_P33_v1.0.sha256`.

El paquete pre-DOI depositado en Zenodo (con `RECIBO.md` firmado pre-DOI y
`RECIBO_P31_P33_v1.0_preDOI.sha256`) queda archivado en
`publicacion/recibo_p31_p33_v1.0.0.tar.gz`; esta versión post-DOI añade el DOI
al recibo y a los metadatos, y vuelve a firmar.

## Reproducción

```bash
cd scripts
env PYTHONDONTWRITEBYTECODE=1 python3 -B probe_conexiones31_z12.py
env PYTHONDONTWRITEBYTECODE=1 python3 -B probe_conexiones32_z12.py
env PYTHONDONTWRITEBYTECODE=1 python3 -B probe_conexiones33_z12.py
```

Cada probe escribe `scripts/resultados/probe_conexionesNN_z12.json`; la
ejecución es determinista (`stdlib` pura, sin float, red ni reloj) y los
resultados deben ser idénticos byte a byte a `receipts/probe_conexionesNN_z12.json`
(comparar con `cmp`). P33 verifica además la cadena P26–P32 y los sellos.

## Alcance

Verificado sobre muestras frescas disjuntas S26–S33 (2,152 puntos), unión
acumulada 3,114 puntos; **no se afirma para todo `D`**. La extensión simbólica
de P33 cubre `gcd(Q_x,Q_y) = 1` en todo `P¹(Q)` y la frontera
`B = {0, 1, −1, ∞}` con cardinales de unión `10, 4, 4, 7` (no multiplicidades).
Control P26: réplica 3/3 verificada, hipótesis de muestra fresca refutada 7/9.
