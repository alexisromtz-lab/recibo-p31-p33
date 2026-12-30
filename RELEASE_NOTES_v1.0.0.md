# Release v1.0 — Recibo Nivel 2 P31–P33

**Estado:** publicada el 2026-12-30 en Zenodo (DOI `10.5281/zenodo.25799025`, concepto
`10.5281/zenodo.25799024`) y en el repositorio `https://github.com/alexisromtz-lab/recibo-p31-p33` (tag `v1.0`).

## Qué es

Recibo Nivel 2 (verificación computacional con protocolo reproducible; **no es
un teorema**) del bloque P31–P33: para cada `a = p/q ∈ D`, `V(a) ⊂ P²` es una
intersección completa saturada de dos cuárticas `Q_x, Q_y`, con resolución
mínima `0 → S(−8) → S(−4)² → S → R → 0` y función de Hilbert
`1, 3, 6, 10, 13, 15, 16, 16, …`; representación de `Td` sobre `I_4` irreducible
`(2,2)` (núcleo `V4`, imagen de orden 6 `≅ S3`). Extensión simbólica de P33:
`gcd(Q_x,Q_y) = 1` en todo `P¹(Q)` y frontera `B = {0, 1, −1, ∞}` con
cardinales de unión `10, 4, 4, 7` (no multiplicidades).

## Alcance

Muestras frescas disjuntas S26–S33 (2,152 puntos); unión acumulada certificada
3,114 puntos. **No se afirma para todo `D`.** Control P26: réplica 3/3
verificada; hipótesis de muestra fresca refutada 7/9 sin cambiar el
pre-registro.

## Verificación

```bash
sha256sum -c MANIFIESTO.sha256
sha256sum -c manifests/SHA256SUMS_P26_P33.txt
(cd scripts && sha256sum -c SHA256SUMS.txt)
```

El paquete pre-DOI depositado en Zenodo (`recibo_p31_p33_v1.0.0.tar.gz`,
SHA-256 `4465a5d2ada84b76b9b4036fc6bd53ea95c75a75689981c9ae5093f55ad1dec4`) usa
la firma pre-DOI (`RECIBO_P31_P33_v1.0_preDOI.sha256`); esta release añade el
DOI al recibo y vuelve a firmar (`RECIBO_P31_P33_v1.0.sha256`).

## Cita

José Alexis Román Martínez (2026). *Recibo Nivel 2 — Bloque P31–P33: `V(a)`
como intersección completa de 16 puntos en `P²`*. Zenodo.
https://doi.org/10.5281/zenodo.25799025
