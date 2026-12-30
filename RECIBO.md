# Recibo Nivel 2 — Bloque P31–P33: `V(a)` como intersección completa de 16 puntos en `P²`

**Estado:** FIRMADO (v1.0 post-DOI). Nivel 2 (Recibo). Publicado en Zenodo con
DOI `10.5281/zenodo.25799025` (concepto `10.5281/zenodo.25799024`); el paquete
depositado conserva la firma pre-DOI. No incorporado a `SHA256SUMS.txt`, no
cierra Pestaña 3 y no modifica `NOTA_2ADICO.md` ni `~/custodia-toolkit`.

**Versión:** 1.0 (post-DOI; firmado).
**Fecha de firma:** 2026-12-30.
**Autor:** José Alexis Román Martínez (independiente).
**Contacto:** alexis_romtz@hotmail.com · https://github.com/alexisromtz-lab.
**DOI:** `10.5281/zenodo.25799025` (concepto `10.5281/zenodo.25799024`).
**Repositorio:** https://github.com/alexisromtz-lab/recibo-p31-p33 (release `v1.0`).
**Licencia:** texto CC-BY 4.0; código MIT (archivos `LICENSE` y
`LICENSE-CC-BY-4.0.txt` incluidos en la raíz del paquete; reparto en
`LICENSES.md`).

---

## 1. Contexto y cadena

Este recibo continúa P1–P25 (base aritmética sellada, sin re-sellar). La cadena
completa es **P1–P25 → P26 (control) → P27–P33 (verificación)**. No se modifica
ningún recibo anterior, ni `NOTA_2ADICO.md`, ni `SHA256SUMS.txt`, ni
`~/custodia-toolkit`.

---

## 2. Resumen

Para cada `a = p/q ∈ D` (con `q > 0`, `gcd(p,q) = 1`, `p ≠ 0, ±q`), el conjunto
`V(a) ⊂ P²` de 16 puntos es `o1 ∪ o2`, con `o1` la órbita de `(p,q,q)` bajo el
grupo tetraédrico `Td` (12 puntos) y `o2` la órbita de `(-2q,-2q,-2q)` (4 puntos,
`[1:±1:±1]`). El bloque P31–P33 verifica, sobre muestras frescas disjuntas, que:

- `V(a)` es una intersección completa saturada de dos cuartas `Q_x, Q_y` en `P²`,
  con resolución libre mínima
  `0 → S(-8) → S(-4)² → S → R → 0`;
- la función de Hilbert es `1, 3, 6, 10, 13, 15, 16, 16, …` (estable en 16 desde
  grado 6), con `dim I_d = 0,0,0,0,2,6,12,20,29,39,50,62,75,89,104` para
  `d = 0..14`;
- el único peso de grado 5 (`r_5 = 15`) es explícito, no nulo, `Td`-equivariante
  y de carácter trivial bajo la acción firmada natural;
- la representación de `Td` sobre `I_4 = span{Q_x,Q_y}` es la irreducible de
  partición `(2,2)`, con núcleo `V4` e imagen de orden 6 (`≅ S3`).

**Alcance cuantitativo exacto de la verificación:** la unión acumulada
certificada es de **3,114 puntos de `D`**: 962 de la cadena cerrada previa + 2,152
de S26–S33; dentro de S26–S33, S27–S33 aportan 1,896 puntos y S31–S33 (objeto
directo de P31–P33) aportan 804 puntos (284 + 260 + 260). Cada muestra fresca es
disjunta por certificado de las anteriores. **No se afirma para todo `D`.**

La extensión simbólica de P33 certifica además, en `P¹(Q)` de parámetros:

- `gcd(Q_x,Q_y) = 1` para todo `[p:q]`;
- el lugar excepcional donde `o1 ∪ o2` deja de tener 16 puntos distintos es
  exactamente la frontera `B = {0, 1, -1, ∞}`, raíces de `p q (p²−q²)`;
- los cardinales de unión en `B` son `10, 4, 4, 7`. Estos cardinales son los de
  `o1 ∪ o2 = V(a)` en los cuatro puntos excepcionales; **no son multiplicidades
  de una saturación** ni se afirma la partición de multiplicidades de
  intersección en `B`.

El protocolo está congelado por SHA-256 y el control P26 demuestra que
discrimina: una hipótesis de muestra fresca fue refutada (7/9) mientras la
réplica de control se verificó (3/3), sin cambiar el pre-registro.

---

## 3. Objeto y definiciones

- `D = { p/q : q > 0, gcd(p,q) = 1, p q (p+q)(p−q) ≠ 0 }`.
- `Td`: grupo de 24 matrices monomiales que preservan el tetraedro
  `{(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)}`; `Td ≅ S4`, acción fiel.
- `o1 = Órbita_Td(p,q,q)` (12 clases), `o2 = Órbita_Td(-2q,-2q,-2q)` (4 clases),
  `X = V(a) = o1 ∪ o2` en `P²` (representantes enteros primitivos).
- Con `A = p² + q²`, `B = q²`:
  - `D_x = A x² − B(y² + z²)`, `D_y = A y² − B(x² + z²)`,
    `D_z = A z² − B(x² + y²)`;
  - `Q_x = (y² − z²) D_x`, `Q_y = (x² − z²) D_y`,
    `Q_z = (x² − y²) D_z`;
  - identidad exacta `Q_x − Q_y + Q_z ≡ 0`; `I_4 = span{Q_x, Q_y}`.
- `S_d`: formas homogéneas de grado `d`; `I_d` el espacio de las que se anulan
  en `X`; `R = Q[x,y,z]/I`.
- Peso de grado 5: `w_u = σ(u)` en `o1`, `w_u = −M(a) σ(u)` en `o2`, con
  `σ(u) = sign(xyz)` y `M(a) = |p| q² (p² + 2q²)`.

---

## 4. Resultado verificado (N1)

### 4.1 Sobre muestras frescas (P31–P33)

- **P31** (`S31 = 284`, `|p| ∈ [205,215]`, `1 ≤ q ≤ 10`):
  - `H_FUNCION_HILBERT_31`: rangos `d = 0..8` = `1,3,6,10,13,15,16,16,16`;
    `dim I_d = 0,0,0,0,2,6,12,20,29`.
  - `H_CUARTICAS_31`: `Q_x,Q_y,Q_z` se anulan en `X`, `Q_x,Q_y` independientes,
    `dim I_4 = 2`, relación `Q_x − Q_y + Q_z = 0`.
  - `H_GENERACION_31`: los múltiplos de `Q_x,Q_y` generan `I_d` en `d = 4..8`.
  - `H_DEPENDENCIA_GRADO_5_31`: `r_5 = 15`; relación única `w` explícita,
    ortogonal a todas las evaluaciones de grado 5.
  - `H_REPRESENTACION_TD_31`: `I_4` es irreducible `(2,2)`, imagen de orden 6,
    núcleo `V4`, tabla exacta de trazas/determinantes por perfil.
- **P32** (`S32 = 260`, `|p| ∈ [216,226]`, `1 ≤ q ≤ 10`):
  - `H_HILBERT_ESTABILIZACION_32`: rangos `d = 0..11` =
    `1,3,6,10,13,15,16,16,16,16,16,16`; `dim I_d` hasta grado 11 =
    `0,0,0,0,2,6,12,20,29,39,50,62`.
  - `H_RESOLUCION_KOSZUL_32`: 5200 comprobaciones de Koszul en núcleo;
    exactitud de la resolución mínima hasta grado 11, con rangos del mapa
    `Phi_d(A,B) = A Q_x + B Q_y` exactamente `29,39,50,62` en `d=8..11`.
  - `H_REPRESENTACION_GRADOS_ALTOS_32`: para `d=6..10`, `R_d` es permutación
    con signos sobre 16 puntos; trazas/determinantes por perfil exactos; traza
    de `I_d` igual a `tr S_d − tr R_d`; determinante global `1` en los 260 puntos.
  - `H_EQUIVARIANZA_PESOS_32`: 99 840 comprobaciones de `w_{u_j}=λ_i w_{u_i}`
    bajo `Td`, con `w` no nulo en todo `X`.
- **P33** (`S33 = 260`, `31 ≤ q ≤ 40`, `|p| ∈ [264,274]`, 21 denominadores):
  - `H_SATURACION_BEZOUT_33`: para todo `a ∈ S33`, `gcd(Q_x,Q_y) = 1`
    certificado, cuárticas anulan en `X`, `r_12 = r_13 = r_14 = 16`,
    `dim I_d = 75,89,104` en `d=12,13,14`.
  - `H_CARACTER_W_33`: `w` es relación única (`r_5=15`), no nula, `Td`-equivariante
    e invariante bajo la acción firmada de grado 5 (carácter trivial);
    `R_5`: trivial mult. 1 / signo 0; `Q^16`: trivial mult. 2 / signo 0; traza
    `R_5` por perfil `(1,1,1,1):15`, `(1,1,2):3`, `(1,3):0`, `(2,2):−1`, `(4):−1`.
  - `H_UNIFORMIDAD_RANGO_MAYOR_33`: Hilbert `d=0..11`, identidad de Koszul
    `d=8..11`, rangos del mapa en `d=8..11`, representación de `Td` en `d=6..10`
    y resolución mínima exacta; Betti mínima `1@0`, `2@4`, `1@8`.
  - `H_RECIPROCIDAD_33`: S33 cerrada en 130 pares `{a, 1/a}` sin puntos fijos,
    con signatura estructural idéntica en cada par.
  - `H_LUGAR_EXCEPCIONAL_33`: identidades simbólicas de factorización de
    `Q_x,Q_y`; `gcd(Q_x,Q_y)=1` en todo `P¹`; polinomio excepcional
    `p q (p²−q²)` con raíces proyectivas `[0:1],[1:1],[-1:1],[1:0]`; cuentas de
    frontera `a=0:(o1=6,o2=4,int=0,union=10)`,
    `a=1:(4,4,4,4)`, `a=−1:(4,4,4,4)`, `a=∞:(3,4,0,7)`;
    `gcd(Q_x,Q_y)=1` certificado también en esos cuatro puntos.

### 4.2 Extensión simbólica y frontera

- Cálculo simbólico en `Z[p,q,x,y,z]` para las identidades de `Q_x,Q_y` y las
  identidades cuadráticas `A = p²+q²`, `B = q²`, `A−B = p²`,
  `A+B = p²+2q²`, `det(D_x,D_y) = A B² = p²q⁴ + q⁶`.
- `gcd(Q_x,Q_y) = 1` en todo `P¹(Q)` por certificado de factores y restricciones;
  lugar excepcional de `gcd` vacío.
- `16` puntos distintos en `o1 ∪ o2` si y solo si `p q (p²−q²) ≠ 0`, es decir
  `a ∈ D`; la frontera es `B = {0,1,−1,∞}`. En `B` solo se afirma la cuenta de
  unión y `gcd=1`; no se afirma la partición de multiplicidades de intersección.
  Los cardinales `10,4,4,7` son los de `o1 ∪ o2 = V(a)` en los puntos
  excepcionales; no son multiplicidades de una saturación.

### 4.3 Base aritmética previa (P1–P25, sellada)

Se conserva como antecedente sellado: frontera propia en `Z16`, fórmula local de
`k`, `L_propia`, reciprocidad, contabilidad `240 = 5·48`, tricotomía de pares,
borde `B = P¹(Q) \\ D` y acción de `Td`. No se modifica ni se re-sella.

---

## 5. Protocolo reproducible

- **Pre-registro:** cada probe fija su pre-registro y su criterio de veredicto
  antes de medir; las exploraciones no confirmatorias se declaran como tales
  (P33 declara `exploracion_caracter_w_32`, SHA-256 de script
  `f0148f8d…b40712` y recibo `c7852546…9487d`; se usa solo para formular la
  hipótesis, no como confirmación).
- **Muestra fresca disjunta:** S31, S32 y S33 son disjuntas entre sí y de la
  cadena previa (`previa_2854`), de `EXPLORADOS_31` y de `EXPLORADOS_POST_31`
  (`205/1`); cada una está cerrada por reciprocidad y por signo. S26–S33 suman
  2,152 puntos frescos; unión acumulada con la cadena cerrada previa (962) =
  **3,114 puntos**; S27–S33 = 1,896; S31–S33 = 804. Disjuntos por certificado;
  **no para todo `D`**.
- **Doble ejecución byte a byte:** cada probe se ejecutó dos veces con
  `env PYTHONDONTWRITEBYTECODE=1 python3 -B`; los dos JSON son idénticos byte a
  byte (`cmp`, RC 0), con RC 0.
- **Autotest propio:** P26 6/6, P27 5/5, P28 4/4, P29 4/4, P30 7/7, P31 6/6,
  P32 5/5, P33 5/5.
- **Sellos:** `sha256sum -c SHA256SUMS.txt` da 20/20 OK antes y después de cada
  probe; digest del manifiesto
  `8c6187d7366df5985ed7073c94cb49677a5fd43866432a03127a7bebaea872a5`.
  `SHA256SUMS.txt` no se modifica y los probes 26–33 no se añaden al manifiesto.
- **Determinismo:** `stdlib` pura, `int`/`Fraction`/`Z[φ]`, cero `float`, cero
  red, cero reloj; sin `__pycache__` ni `*.pyc`.

---

## 6. Control y discriminación (P26)

P26 es réplica de control sobre muestra fresca (`S26 = 256`, `R = 128`,
`R^R = 128`, disjunta de la cadena previa 962):

- `H_REPLICA_CONTROL_26_VERIFICADA` (3/3 condiciones).
- `H_FRESCURA_26_VERIFICADA` (4/4 condiciones).
- `H_MUESTRA_FRESCA_CONTROL_26_REFUTADA` (7/9 condiciones; falsas
  `colision_k1_equivale_d_positiva_sin_ceros` y
  `contenidos_cero_s1_cero_s2_igual_d_smith_ok`), por representantes crudos no
  primitivos de `o2`; no es error del motor y no se cambió el pre-registro.

**Qué habría falsado el control:** si la réplica de control hubiera dado 0/3 (o
no hubiera alcanzado 3/3), el protocolo no discriminaría; si la frescura
hubiera dado 0/4, el protocolo confundiría muestra con réplica; el resultado
7/9 refuta la hipótesis de muestra fresca sin tocar el pre-registro. Esto
demuestra que el protocolo discrimina: verifica cuando corresponde y refuta
cuando corresponde.

---

## 7. Motor de certificados exactos

Cadena de importación verificada por SHA-256 congelado en cada recibo:

- `comun.py` — base geométrica de 120/600 y 16 clases;
- `probe_conexiones26_z12.py` — motor base `Z16`, `Td`, `o1/o2`, `to4`, sellos;
- `probe_conexiones27_z12.py` — contenido de órbitas y normalización;
- `probe_conexiones28_z12.py` — incidencia proyectiva y razón cruzada;
- `probe_conexiones29_z12.py` — rango entero exacto (Bareiss) y permutación `Td`;
- `probe_conexiones30_z12.py` — datos por punto, cónicas y ciclos;
- `probe_conexiones31_z12.py` — cuárticas, evaluación de formas y pesos `w`;
- `probe_conexiones32_z12.py` — acción `Td`, rangos certificados y Koszul;
- `probe_conexiones33_z12.py` — frontera simbólica, certificados Bézout y
  uniformidad de grados altos.

Patrón reutilizable: forma fija + parámetro `a ∈ D`, sin reescribir el motor.

---

## 8. Límites declarados

- La extensión simbólica de P33 cubre factorizaciones, `gcd(Q_x,Q_y)=1` en todo
  `P¹` y el lugar excepcional `B` con sus cardinales.
- La uniformidad de rangos, las tablas de representación de `Td` y el carácter
  de `w` están verificados sobre las muestras frescas S27–S33; no se presentan
  como teorema simbólico cerrado para todo `D` en este bloque.
- En `B` no se afirma la partición de multiplicidades de intersección; los
  cardinales `10,4,4,7` son tamaños de `V(a)`, no multiplicidades de una
  saturación.
- No se identifica `X` con otra geometría ni se cruza con otras pestañas.
- No hay medición de latencia/energía ni de «capas dimensionales»; esa lectura
  es analogía N4, no resultado.
- No se afirma novedad mundial, prioridad ni licencia; una patentación o
  licencia requiere búsqueda bibliográfica de novedad y, para licenciar, un
  artefacto aplicado con métrica pre-registrada, control y línea base.

---

## 9. Lo que no se afirma

- **Este recibo no es un teorema; es una verificación computacional con
  protocolo reproducible.** No es un teorema universal sobre todo `D` para
  rangos, representación o `w`.
- No es una auditoría de seguridad ni un análisis criptográfico/ZK; el alcance
  es el bloque algebraico P31–P33.
- No es física, no es «fórmula del universo» y no es una explicación de
  latencia/energía.
- No es novedad ni licencia ni reclama prioridad.
- No cierra Pestaña 3, no publica Faro ni Cuerpo, no integra §2.10/§2.11 y no
  modifica `NOTA_2ADICO.md`, `SHA256SUMS.txt`, `~/custodia-toolkit` ni recibos
  antiguos.
- No se añaden probe/recibo nuevos al manifiesto sellado sin autorización.

---

## 10. Cómo citar

José Alexis Román Martínez (2026). *Recibo Nivel 2 — Bloque P31–P33: `V(a)` como
intersección completa de 16 puntos en `P²`*. Zenodo. DOI: `10.5281/zenodo.25799025` (concepto `10.5281/zenodo.25799024`).

---

## 11. Reproducibilidad en una línea

Estado actual del borrador:

`sha256sum -c SHA256SUMS.txt` → 20/20 OK (sellos previos intactos).

Para reproducir el bloque P31–P33: ejecutar dos veces cada
`probe_conexiones31_z12.py`, `probe_conexiones32_z12.py` y
`probe_conexiones33_z12.py` con
`env PYTHONDONTWRITEBYTECODE=1 python3 -B` y comparar los JSON byte a byte con
`cmp`. El envoltorio de un comando (`verificar_recibo.py recibos/`) y la prueba
de mutación (`test_mutacion.py`) quedan pendientes de crear en el paquete; no se
cita ningún resultado de ellos hasta que existan.

---

## 12. Licencia

Texto: CC-BY 4.0. Código: MIT. Pendiente de adjuntar `LICENSE` (MIT) y
`LICENSE-CC-BY-4.0.txt` (CC-BY 4.0) en el paquete final.

---

## 13. Evidencia congelada (SHA-256)

| Probe | Script SHA-256 | Recibo SHA-256 | Muestra S |
|---:|---|---|---:|
| 26 | `957c922c04692f269ca1a1881344195c2637e9236f7b47865f79b586489964d7` | `bc5cc22c5148362f011ec26abe1b19f823fc79d65ecdcf236d30889506ade7c1` | 256 |
| 27 | `5b090a8c3b305c1e2100c197ccf36e4483abede4eda975f31a333c636d8fd0a0` | `d285f24a7d10c8a4bfba7129858034197d4b177278b136650471386895dc4f6c` | 276 |
| 28 | `314528807d7973a0c2ea3e8b5652a251357f7eb7bec9f26de548ccb88d9554c1` | `1ab4d782ae7b6c7a6cb987b1793dfa62dae64933eb2eaa13e6d2a4dea1258e99` | 272 |
| 29 | `82e94067315590fee12fb7f7392552d716ed27d3a041d6fe4d91e59b7cbb5c88` | `3a427beae9006ba8f1b077db079d802bc50ec9b8511c5bfc1e419b32001bab8f` | 284 |
| 30 | `39ef36a345962a5cbfe103851d5506a88b33af76df911d05ae9bed3e4d3c0525` | `24c0926ead9d9e194eaa8cd04504c2e22b97d47a21aca66f056815a9cd6ae771` | 260 |
| 31 | `db680d6e56c5af21c155284162d15d676b9c2f6244797f367108f57e65d4f1ed` | `ebebbe83fef71d196af758f18d3052669193448e1d79eb2b64c637bc535aba35` | 284 |
| 32 | `65c0f4617fbbf7c0ae2cd75c817bec6606a4df1f3c74644c006cd89fe99f312b` | `be4caa9e5b2fca34c9ce72c32222f35b3b5dbaefebf64aaed203a74d7c38955d` | 260 |
| 33 | `1da07624b662ce0c93a86d7787b5055ed4d514f198a1408821f5cafcc922f2a1` | `f73e8869ae94d43f6342b5e7f9095fdb4ac2e07dc1c16722a40aa7902630e02a` | 260 |

Exploración no confirmatoria citada por P33:
`exploracion_caracter_w_32.py` SHA-256
`f0148f8d6f4e550ba6df1e6b041383c41eb84909725e363fd7de5aa611b40712`;
recibo `resultados/exploracion_caracter_w_32.json` SHA-256
`c785254621b872dcd642222eb6bc30e6e99fb1e72bb1de1f81980f5195d9487d`.

---

## 14. Firma y empaquetado

Estado del paquete v1.0 post-DOI: publicado en Zenodo (`10.5281/zenodo.25799025`, concepto
`10.5281/zenodo.25799024`); repositorio y release `v1.0` en `https://github.com/alexisromtz-lab/recibo-p31-p33`. El paquete pre-DOI
depositado en Zenodo está archivado con `RECIBO_P31_P33_v1.0_preDOI.sha256`.

- Firmado por: José Alexis Román Martínez, 2026-12-30.
  SHA-256 de este archivo antes de esta firma post-DOI: `4c27a4c39f28e566fc32c58252243036f0bd1103b1c774e402b2c2686ed5637a`.
  Clave GPG: no aplica.
- Congelado el SHA-256 del recibo final post-DOI en `RECIBO_P31_P33_v1.0.sha256`
  (fuera del recibo).
- Paquete: `RECIBO.md`, `README.md`, `scripts/` (P26–P33 y árbol sellado para
  reproducción), `receipts/` (JSON), `manifests/` (SHA-256), `LICENSE` (MIT),
  `LICENSE-CC-BY-4.0.txt`, `LICENSES.md`, `CITATION.cff`, `.zenodo.json`,
  `RELEASE_NOTES_v1.0.0.md`, `zenodo.md`; `MANIFIESTO.sha256` en la raíz cubre
  todo el paquete.
- No se toca `SHA256SUMS.txt`; no se cierra Pestaña 3 (abierta para P34).
