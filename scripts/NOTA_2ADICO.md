# NOTA_2ADICO.md — SNF 2-ádica sobre `Z[phi]` y origen geométrico de la caída `pi`

Rama independiente `cruce_puentes_v2_2adico` (no toca `cruce_puentes v1.1.0`,
`2ef5290`, DOI `10.5281/zenodo.25721713`, ni `scratchpad/`).

Resumen:
- **SNF local 2-ádica sobre `Z[phi]`** calculada exactamente (2 inerte,
  uniformizador 2, cuerpo residual `F_4`) para la rigidez base y truncada
  (`t = 1/2`, filas primitivas) de los 4 politopos racionales, la 120-celda
  y la 600-celda.
- **120-celda:** perfil idéntico en base y truncada en la parte no unidad
  (`88` factores de valoración `1`, ninguno `>= 2`).
- **600-celda:** el corte **no** conserva la filtración 2-ádica completa:
  base `c = {0:285, 1:181, 2:4}` (profundidad 2), truncada
  `c = {0:308, 1:193, 2:5, 3:2}` (profundidad 3): aparecen **un factor
  `2^2` nuevo y dos factores `2^3` nuevos**.
- **Geometría de `pi` (5-ádico):** `H_3 = Stab(V_0)` (orden 120, `A_5 x C_2`,
  24 elementos de orden 5) fija exactamente `w` (clase VF, 12 vértices de
  corte = icosaedro) y actúa trivialmente sobre `[w']` (clase base); en la
  120 el estabilizador es `S_4` (orden 24, sin orden 5) y no hay torsión `pi`.

## 1. Objeto y método

Anillo `R = Z[phi]`, `phi^2 = phi + 1`. El primo 2 es **inerte**: `R/(2) =
F_4 = F_2[phi]` (`phi^2 + phi + 1 = 0 mod 2`), y `R` localizado en (2) es un
DVR con uniformizador 2. Matriz de rigidez con filas primitivas (dirección
de la arista dividida por el gcd entero de sus 8 componentes `(a_k, b_k)`),
la misma normalización sellada en `v1.1.0`.

Para una matriz `A` sobre `Z[phi]` de rango `r = rank_Q`, el perfil 2-ádico
es `c_v = #{ i : v_2(a_i) = v }` (factores invariantes `2^{a_i}` salvo
unidad del anillo local) y los acumulados `R(k) = sum_{v<k} c_v` (número de
factores no divisibles por `2^k`; `R(1) = rango_{F_4}(A mod 2)`).

Algoritmo (`smith_2adico.py`), exacto:
- `s = rango_{F_4}(C mod 2)` por eliminación con bitsets (`F_4` empaquetado
  en dos enteros por fila); `s` es el número de factores con valoración
  exacta `v`.
- Se elige una submatriz `U` (`s x s`) invertible mod 2 (por tanto
  invertible mod `2^(K-v)`), se invierte por Gauss-Jordan mod 2 (bitsets) +
  Newton 2-ádico, y se forma el complemento de Schur
  `S = B22 - B21 U^{-1} B12 mod 2^(K-v)` (par entrada a entrada);
  `C <- S/2`, `v <- v+1`. Si `s = 0`, `C <- C/2`.
- Aritmética: pares `(a, b)` enteros exactos; `numpy` solo se usa para
  productos matriciales exactos en `int64` (sin floats).
- Precisión `K = 6`: se corre hasta bloquear; el residual
  `>= K` es `0` en los doce objetos (suma de `c_v = rank_Q`), luego todas
  las valoraciones son `< 6` y **exactas**.

Validaciones:
- `autotest_smith_2adico.py`: 125/125 matrices aleatorias sobre `Z[phi]`
  (tamaños `4x5, 5x4, 6x6, 3x6, 5x5`, entradas en `[-7,7]^2`) coinciden con
  la SNF entera exacta de `sympy` de la matriz embebida `2m x 2n`
  (multiplicación por `a + b*phi`): cada valoración `v` aparece con
  multiplicidad 2. RC 0.
- Los 4 politopos racionales reproducen exactamente las SNF primitivas
  selladas en `NOTA_TRUNCACION_4D.md` (sección 2).
- Los rangos mod 2 reproducen los sellados: `600 base 285`, `600 trunc 308`,
  `120 base 1112`, `120 trunc 1118`.

Invarianza en `t`: las filas primitivas truncadas son **idénticas** (como
multiconjunto) en los cinco cortes `t = 1/2, 1/3, 2/5, 3/7, 4/9` para 600
(n=750) y 120 (n=1206). Por tanto el perfil 2-ádico no depende de `t`.

## 2. Perfil local 2-ádico (K = 6, t = 1/2, filas primitivas)

### 2.1 Validación y línea base: 4 politopos racionales

| Objeto | `m x n` | `rank_Q` | `c_v` | prof. | `R(1)..R(4)` | `sum v_2` |
| --- | --- | ---: | --- | ---: | --- | ---: |
| 5-celda base | `10 x 20` | 10 | `{0:10}` | 0 | `10, 10, 10, 10` | 0 |
| 5-celda trunc | `16 x 32` | 16 | `{0:16}` | 0 | `16, 16, 16, 16` | 0 |
| 16-celda base | `24 x 32` | 22 | `{0:18, 1:3, 2:1}` | 2 | `18, 21, 22, 22` | 5 |
| 16-celda trunc | `36 x 52` | 36 | `{0:30, 1:4, 2:2}` | 2 | `30, 34, 36, 36` | 8 |
| 8-celda base | `32 x 64` | 32 | `{0:32}` | 0 | `32, 32, 32, 32` | 0 |
| 8-celda trunc | `38 x 76` | 38 | `{0:38}` | 0 | `38, 38, 38, 38` | 0 |
| 24-celda base | `96 x 96` | 86 | `{0:54, 1:20, 2:10, 3:2}` | 3 | `54, 74, 84, 86` | 46 |
| 24-celda trunc | `108 x 124` | 102 | `{0:73, 1:17, 2:10, 3:2}` | 3 | `73, 90, 100, 102` | 43 |

### 2.2 Par áureo 600/120

| Objeto | `m x n` | `rank_Q` | `c_v` | prof. | `R(1)..R(4)` | `sum v_2` | tiempo |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: |
| 120-celda base | `1200 x 2400` | 1200 | `{0:1112, 1:88}` | 1 | `1112, 1200, 1200, 1200` | 88 | 51 s |
| 120-celda trunc | `1206 x 2412` | 1206 | `{0:1118, 1:88}` | 1 | `1118, 1206, 1206, 1206` | 88 | 77 s |
| 600-celda base | `720 x 480` | 470 | `{0:285, 1:181, 2:4}` | 2 | `285, 466, 470, 470` | 189 | 1.3 s |
| 600-celda trunc | `750 x 524` | 508 | `{0:308, 1:193, 2:5, 3:2}` | 3 | `308, 501, 506, 508` | 209 | 1.6 s |

(Tiempos medidos en esta máquina; 600 es barata porque `m,n` son menores.)

### 2.3 Falsador: ¿el corte conserva la filtración 2-ádica completa?

**No en general.** Diferencias `trunc - base` de los conteos `c_v`:

| Politopo | `Δc_0` | `Δc_1` | `Δc_2` | `Δc_3` | lectura |
| --- | ---: | ---: | ---: | ---: | --- |
| 5-celda | +6 | 0 | 0 | 0 | solo unidades nuevas |
| 16-celda | +12 | +1 | **+1** | 0 | **gana un `2^2`** (`c_2: 1 -> 2`) |
| 8-celda | +6 | 0 | 0 | 0 | solo unidades nuevas |
| 24-celda | +19 | -3 | 0 | 0 | `c_2 = 10`, `c_3 = 2` iguales; solo cambia `c_1` (`20 -> 17`) |
| 120-celda | +6 | 0 | 0 | 0 | parte no unidad **idéntica** (`88` factores `2^1`) |
| 600-celda | +23 | +12 | **+1** | **+2** | **gana un `2^2` (`c_2: 4 -> 5`) y dos `2^3` (`c_3: 0 -> 2`)**; profundidad `2 -> 3` |

- En la 600 el corte racional **introduce nuevas caídas `2^k` con `k >= 2`**:
  un factor de valoración 2 y dos de valoración 3; la suma de valoraciones
  sube `189 -> 209` (`+20`).
- En la 120 la filtración 2-ádica no unidad se conserva exactamente
  (`88` factores `2^1` en base y truncada; `c_{>=2} = 0` en ambas) y la
  truncación solo añade 6 unidades (`rank_Q: 1200 -> 1206`).
- En los racionales el mismo fenómeno aparece ya en la 16-celda (`c_2: 1 -> 2`),
  mientras que la 24-celda conserva `c_2, c_3` (`10, 2`) y solo cambia
  `c_1` (`20 -> 17`); 5-celda y 8-celda son todas unidades (sin parte 2).

### 2.4 Localización de los factores nuevos en el bloque VF (`probe_vf_2adico.py`, 2026-12-28)

Se separan las filas nuevas de la truncación en dos bloques: **radiales**
(`deg(V_0)` filas, una por arista nueva `u -> corte_u`) y **VF** (las `nvf`
aristas de la figura de vértice entre puntos de corte). Se restringen a las
`4 * deg(V_0)` columnas de corte y se mide su perfil 2-ádico exacto (K = 6,
t = 1/2, filas primitivas):

| Politopo | `Δc = c(trunc) - c(base)` | bloque VF `m x n` | `c(VF)` | `Δc_{k>=2}` | `c(VF)_{k>=2}` | bloque radial |
| --- | --- | ---: | --- | --- | --- | --- |
| 5-celda | `{0: +6}` | `6 x 16` | `{0: 6}` | `{}` | `{}` | `{0: 4}` |
| 16-celda | `{0: +12, 1: +1, 2: +1}` | `12 x 24` | `{0: 9, 1: 2, 2: 1}` | `{2: +1}` | `{2: 1}` | `{0: 6}` |
| 8-celda | `{0: +6}` | `6 x 16` | `{0: 6}` | `{}` | `{}` | `{0: 4}` |
| 24-celda | `{0: +19, 1: -3}` | `12 x 32` | `{0: 12}` | `{}` | `{}` | `{0: 8}` |
| 600-celda | `{0: +23, 1: +12, 2: +1, 3: +2}` | `30 x 48` | `{0: 23, 1: 4, 2: 1, 3: 2}` | `{2: +1, 3: +2}` | `{2: 1, 3: 2}` | `{0: 12}` |
| 120-celda | `{0: +6}` | `6 x 16` | `{0: 6}` | `{}` | `{}` | `{0: 4}` |

**Invariante localizado (verificado en los 6 politopos regulares; no universal, ver §2.5):**

> Para todo `k >= 2`: `c_k(trunc) - c_k(base) = c_k(bloque VF)`.
> El bloque radial es **siempre unimodular** (sólo unidades) en los 6 regulares.

Consecuencias:

- El único `2^2` nuevo de la 16-celda y el `2^2` + dos `2^3` nuevos de la
  600-celda **ya están íntegros en el bloque VF aislado**; no vienen del
  bloque viejo (aristas no incidentes a `V_0`) ni del radial.
- Los politopos cuyo bloque VF es todo unidades (5, 8, 24 y 120) **no ganan**
  factores `k >= 2` al truncar. En la 120 el bloque VF (tetraedro) es `{0: 6}`
  y la truncada conserva `c_1 = 88`.
- En `k = 1` el VF **no** explica todo `Δc_1` (16: `c_1(VF)=2` frente a
  `Δc_1=+1`; 600: `4` frente a `+12`; 24: `0` frente a `-3`): las unidades y
  el bloque viejo/radial se mezclan en valoración 1. El invariante de
  localización es específico de `k >= 2`.
- Validación: los conteos base/trunc recomputados coinciden exactamente con
  `resultados/perfil_2adico_completo.json` en los cuatro racionales y en la
  600; para la 120 el probe lee el perfil sellado y mide el bloque VF aparte.

Esto responde parcialmente la conjetura 1 de §4(c): los factores nuevos con
`k >= 2` se soportan en el bloque VF en los seis politopos regulares; queda
derivar el perfil 2-ádico del bloque VF como función del enlace (icosaedro
`30x48`, octaedro/cubo `12x24`, tetraedro `6x16`) y probar que no hay
cancelación con el resto de la matriz. El probe de §2.5 muestra además que
la localización **no es universal** para grafos/poliedros irregulares.
Recibo: `resultados/probe_vf_2adico.json` · instrumento: `probe_vf_2adico.py`
(~1.6 s).

### 2.5 H_VF_DESACOPLO: complemento de Schur, primos y contraejemplos (`probe_schur_universalidad.py`, 2026-12-28)

Se probó la hipótesis reforzada de que el desacoplo VF fuera una reducción
exacta por bloques (pivotando el radial unimodular) y universal para todo
politopo. El resultado es: **cierta en los 6 regulares y en perturbaciones de
la 600; falsa como afirmación universal y falsa si se pide igualdad literal
del complemento de Schur con la matriz VF aislada**.

#### a) Complemento de Schur radial en la 600 sobre `Z[phi]/(2^6)`

- Las 12 filas radiales tienen pivotes unidades disjuntos en las 48 columnas
  de corte; el bloque radial `12 x 48` restringido a esos pivotes es
  invertible sobre `Z[phi]/(2^6)` (determinante unidad).
- Al eliminarlo, el complemento de Schur `738 x 512` tiene perfil 2-ádico
  `{0:296, 1:193, 2:5, 3:2}` (`residual >= 6 = 0`).
- Ese complemento más las **12 unidades radiales** reconstruye exactamente el
  perfil de la truncada: `{0:308, 1:193, 2:5, 3:2}`.
- **No coincide** con el bloque VF aislado (`30 x 48`, perfil
  `{0:23, 1:4, 2:1, 3:2}`): la igualdad literal del enunciado es falsa; lo que
  se conserva es la localización de los factores con `k >= 2`.

#### b) Descomposición por bloques en los 6 regulares (K = 6)

`coupling = trunc - old - VF` (resta de perfiles de Smith):

| Politopo | base | trunc | old (`E` sin `V_0`, cols viejas) | VF aislado | coupling |
| --- | --- | --- | --- | --- | --- |
| 5-celda | `{0:10}` | `{0:16}` | `{0:6}` | `{0:6}` | `{0:4}` |
| 16-celda | `{0:18,1:3,2:1}` | `{0:30,1:4,2:2}` | `{0:15,1:2,2:1}` | `{0:9,1:2,2:1}` | `{0:6}` |
| 8-celda | `{0:32}` | `{0:38}` | `{0:28}` | `{0:6}` | `{0:4}` |
| 24-celda | `{0:54,1:20,2:10,3:2}` | `{0:73,1:17,2:10,3:2}` | `{0:53,1:17,2:10,3:2}` | `{0:12}` | `{0:8}` |
| 600-celda | `{0:285,1:181,2:4}` | `{0:308,1:193,2:5,3:2}` | `{0:282,1:180,2:4}` | `{0:23,1:4,2:1,3:2}` | `{0:3,1:9}` |
| 120-celda | `{0:1112,1:88}` | `{0:1118,1:88}` | —* | `{0:6}` | —* |

\* En la 120 el bloque `old` no se recomputó en este probe (1196×2396, ~50 s);
una medición previa dio `{0:1109,1:87}` y `coupling {0:3,1:1}`. El punto
relevante no depende de ello: base, trunc y VF tienen `c_k = 0` para `k >= 2`.

**Fórmula estructural verificada (cálculo exacto, no teorema general):**

> En los 6 regulares: `c_k(trunc) = c_k(old) + c_k(VF)` para todo `k >= 2`;
> `coupling` no tiene ningún factor con `v_2 >= 2`.
> Además `base` y `old` coinciden en `k >= 2` en los seis casos.

**Corrección §2.6:** en la 600-celda, la identidad con `VF` depende de la
órbita de `v_0`; en la órbita `half` el VF aislado da `{2:2,3:1}` y la
identidad correcta usa `[rad; VF]`. El bloque estable es `[rad; VF]`, no `VF`.

En la 600, `Δc_1` relativo a `base ⊕ VF` es **+8 factores de valoración
exacta 1** (`base + VF = {0:308,1:185,2:5,3:2}`; truncada
`{0:308,1:193,2:5,3:2}`). Equivalentemente, partiendo de `old ⊕ VF ⊕ radial`
(`{0:317,1:184,2:5,3:2}`), el acoplamiento convierte **9 unidades en 9 factores
de valoración 1** (mismo rango 508). Esos 9 factores vienen de las 9
dependencias mod 2 de las 12 filas radiales sobre `old ⊕ VF` (el radial sólo
añade rango mod 2 = 3): 9 de las 12 unidades radiales dejan de ser pivotes
mod 2 y reaparecen en valoración 1. No se aisló una fila/relación escalar
única; el sobrante es un módulo de 2-torsión de orden 2 de dimensión 9.

#### c) Universalidad en primos: p = 3 y p = 5 (rango mód, nivel 1)

| Politopo | `rank_Q(VF)` | VF mod 3 (F9) | VF mod 5 (π) | base mod 3 / mod 5 | trunc mod 3 / mod 5 |
| --- | ---: | ---: | ---: | --- | --- |
| 5-celda | 6 | 6 | 6 | 10 / 10 | 16 / 16 |
| 16-celda | 12 | 12 | 12 | 22 / 22 | 36 / 36 |
| 8-celda | 6 | 6 | 6 | 32 / 32 | 38 / 38 |
| 24-celda | 12 | 12 | 12 | 86 / 86 | 102 / 102 |
| **600-celda** | **30** | 30 | **29** | **470 / 469** | **508 / 506** |
| 120-celda | 6 | 6 | 6 | 1200 / 1200 | 1206 / 1206 |

- **p = 3:** no hay caída de rango en ningún bloque VF ni en las matrices
  completas: `rank mod 3 = rank_Q` en todos los casos ⇒ no hay torsión
  3-ádica (todos los `c_k(3) = 0`).
- **p = 5 (π = φ − 3):** sólo la 600 pierde rango. En su VF aislado cae
  `30 → 29` (`drop5 = 1`); la base completa cae `470 → 469` (1 factor π) y la
  truncada `508 → 506` (2 factores π): **Δπ = +1 = drop5(VF)**. La 120 y los
  demás no tienen caída mod 5. La parte 5-ádica de la truncada es
  `1^506 + 2π` (factores de valoración 1, coherente con §4(c)); este probe
  mide el nivel 1 y no vuelve a computar potencias `π^2`.
- Por tanto el desacoplo **no es exclusivo de la torsión 2-ádica**, pero
  **tampoco vale para todo primo**: el perfil local depende del enlace
  (icosaedro: torsión 2 y un factor π; octaedro/16: sólo 2-ádica; tetraedro/
  cubo/5/8/120: sin torsión `k >= 2` ni π).

#### d) No regulares / parciales: evidencia y falsador

- **Perturbaciones de la 600 (mismo grafo, una coordenada movida):** en las
  tres (`neigh2+e0`, `no_neigh5+e1`, `neigh10+e2`) se sigue cumpliendo
  `c_k(trunc) = c_k(old) + c_k(VF)` para `k >= 2` y el coupling sigue sin
  `k >= 2` (aunque los perfiles cambian, p. ej. el VF pasa de
  `{0:23,1:4,2:1,3:2}` a `{0:25,1:4,2:1}` en dos de ellas). La regularidad
  global **no es estrictamente necesaria** en estas perturbaciones.
- **Contraejemplo irregular (`K5` deformado en `Z^4`):** `base {0:9,2:1}`,
  `trunc {0:15,2:1}`, `old {0:6}`, `VF {0:6}`, `coupling {0:3,2:1}` ⇒ el
  `2^2` vive en el acoplamiento radial/estrella, **no** en el VF; la identidad
  `c_2(trunc) = c_2(old) + c_2(VF)` falla (`1 != 0`). En un `K5` regular
  estándar la identidad se cumple trivialmente (`todo unidades`).
- **Enlace parcial (`K5` con link en camino `{3 aristas}`):** `base {0:7}`,
  `trunc {0:10}`, `old {0:3}`, `VF {0:3}`, `coupling {0:4}`, `k >= 2` OK.
  (Con link reducido a 1 arista también OK; todo unidades en estos juguetes.)

**Veredicto:**

1. **Establecido por cálculo exacto (Schur/peeling):** el bloque radial de la
   600 es unimodular con 12 pivotes; su Schur `738x512` tiene perfil
   `{0:296,1:193,2:5,3:2}`; añadir las 12 unidades radiales reproduce la
   truncada `{0:308,1:193,2:5,3:2}`; el Schur **no** es la matriz VF aislada.
2. **Verificado exactamente en los 6 regulares (empírico, no teorema):**
   `c_k(trunc) = c_k(old) + c_k(VF)` para `k >= 2`; el coupling no aporta
   `k >= 2`; en 600 el sobrante de `Δc_1` es 8 (o 9 unidades→9 factores v=1
   frente a `old ⊕ VF ⊕ radial`). **Matiz §2.6:** en la 600 esto vale para
   las órbitas `axis/even`; en `half` hay que reemplazar `VF` por
   `[rad; VF]`, que da la igualdad exacta en las tres órbitas.
3. **Refutado como universal:** hay un contraejemplo irregular (`K5`
   deformado) donde el coupling aporta un `2^2`; y el complemento de Schur no
   coincide literalmente con el VF aislado en general.
4. **Abierto:** condición suficiente sobre coordenadas/estrella para que el
   coupling no aporte `k >= 2`; relación escalar explícita detrás de los 8
   factores `v=1`; perfil `π^2` y truncaciones parciales en la 600; ley
   cerrada del perfil del VF en función del enlace.

Recibo: `resultados/probe_schur_universalidad.json` · instrumento:
`probe_schur_universalidad.py` (~18 s, RC 0).

### 2.6 H_ORBITA_RAD_VF: tres órbitas de `v_0`, `[rad; VF]` y el cociente GF(4) (`probe_orbitas_600_y_24.py`, 2026-12-28)

**Corrección de §2.4–§2.5.** El perfil del bloque VF aislado de la 600 depende
de la órbita de coordenadas de `v_0` sobre `Z[phi]_2`; el objeto estable no es
`VF`, sino el bloque de columnas de corte `[rad; VF]` (`42 x 48` en la 600).
La truncación tiene bloques diagonales `old` y `[rad; VF]`; en las tres
órbitas de la 600 y en los tres modelos de la 24 el acoplamiento `old -> corte`
**no altera el perfil de Smith**: `trunc = old (+) [rad; VF]` exacto para
*todos* los `k`, no sólo `k >= 2`.

#### a) 600-celda: tres órbitas de `v_0` (K = 6)

Las coordenadas de `comun.py` son `phi` veces las de las notas originales;
multiplicar por `phi` es una unidad y no cambia el perfil. Las tres órbitas
tienen tamaños `axis 8`, `half 16`, `even 96`.

| Órbita | base | trunc | old | VF aislado | `[rad; VF]` | coupling `trunc-old-[rad;VF]` |
| --- | --- | --- | --- | --- | --- | --- |
| axis `(2φ,0,0,0)` | `{0:285,1:181,2:4}` | `{0:312,1:189,2:5,3:2}` | `{0:283,1:179,2:4}` | `{0:17,1:10,2:1,3:2}` | `{0:29,1:10,2:1,3:2}` | `{}` |
| half `(φ,φ,φ,φ)` | `{0:285,1:181,2:4}` | `{0:306,1:195,2:5,3:2}` | `{0:283,1:179,2:4}` | `{0:20,1:7,2:2,3:1}` | `{0:23,1:16,2:1,3:2}` | `{}` |
| even `(φ²,φ,1,0)` | `{0:285,1:181,2:4}` | `{0:308,1:193,2:5,3:2}` | `{0:282,1:180,2:4}` | `{0:23,1:4,2:1,3:2}` | `{0:26,1:13,2:1,3:2}` | `{}` |

- **`VF` no es invariante de órbita:** en `half` da `{2:2,3:1}`, no
  `{2:1,3:2}`. Allí falla `trunc-old = VF` en `k>=2`.
- **`[rad; VF]` sí lo es:** en las tres órbitas `trunc = old (+) [rad; VF]`
  exacto (coupling vacío) y `[rad; VF]` aporta `{2:1,3:2}`.
- La truncada completa conserva **`(c_2,c_3) = (5,2)`** en las tres órbitas;
  cambian `c_0/c_1` (`312/189`, `306/195`, `308/193`) y el `old` (axis/half
  `{0:283,1:179,2:4}`, even `{0:282,1:180,2:4}`).
- Esto explica el `+9` de `c_1` de §2.5: `c_0([rad;VF])-c_0(VF) = 3` en `half`
  y `even` (y `12` en `axis`); las 9 filas radiales dependientes mod 2 se
  convierten en 9 factores de valoración 1. En `axis`, `v_0 ≡ 0 mod 2`, las
  radiales son independientes y no hay conversión extra.

#### b) 24-celda: tres modelos enteros (K = 6)

| Modelo / `v_0` | base | trunc | old | VF aislado | `[rad; VF]` | coupling |
| --- | --- | --- | --- | --- | --- | --- |
| std `(±1,±1,0,0)` | `{0:61,1:18,2:5,3:2}` | `{0:76,1:19,2:5,3:2}` | `{0:58,1:17,2:5,3:2}` | `{0:10,1:2}` | `{0:18,1:2}` | `{}` |
| Hurwitz axis `(2,0,0,0)` | `{0:54,1:20,2:10,3:2}` | `{0:73,1:17,2:10,3:2}` | `{0:53,1:17,2:10,3:2}` | `{0:12}` | `{0:20}` | `{}` |
| Hurwitz half `(1,1,1,1)` | `{0:54,1:20,2:10,3:2}` | `{0:62,1:28,2:10,3:2}` | `{0:50,1:20,2:10,3:2}` | `{0:7,1:5}` | `{0:12,1:8}` | `{}` |

- En los tres modelos `trunc = old (+) [rad; VF]` exacto (`coupling = {}`);
  `trunc` conserva `(c_2,c_3)` de la base (`{5,2}` en std, `{10,2}` en
  Hurwitz), aunque `c_0/c_1` cambian (`c_1`: `18→19`, `20→17`, `20→28`).
- Los modelos `std` y Hurwitz **no son equivalentes por GL4(Z[phi])** y las
  cuentas absolutas de `k>=2` difieren (`c_2=5` vs `c_2=10`); lo estable es
  la conservación dentro de cada modelo al mover `v_0`.
- La 24 no tiene torsión `π` en VF ni en `[rad; VF]` en ningún modelo
  (`c_0 = rank_Q`, `c_1 = 0`).

#### c) Cociente `[rad; VF] / VF mod 2` y el hiperplano `H = v_0^perp`

| Órbita 600 | `v_0 mod 2` | rk VF | rk `[rad;VF]` | dim cociente | radiales `d·v_0=0` | rk mapa suma (F4^4) | imagen ⊂ H? | dim H |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| axis | 0 | 17 | 29 | 12 | 12/12 | 2 | trivial | 4 |
| half | ≠ 0 | 20 | 23 | **3** | 12/12 | **2** | sí, dim 2 < 3 | 3 |
| even | ≠ 0 | 23 | 26 | **3** | 11/12 | **3** | **no** (intersección H dim 2) | 3 |

- Los 30 vectores VF cumplen `d·v_0 = 0 mod 2` en las tres órbitas (porque
  `(u_a-u_b)·v_0 = 0` exacto). En `half/even`, `v_0 mod 2 ≠ 0`, y las
  radiales primitivas caen en `H = v_0^perp` (12/12 en half; 11/12 en even,
  la restante con gcd=2 tras dividir); de ahí dim cociente = dim H = 3.
- En `axis`, `v_0 ≡ 0 mod 2`, las radiales tienen componente `x_0 = phi`
  fuera de `{x_0=0}` y el cociente es 12 (no 3).
- **No se confirma** que el cociente 3D sea exactamente el subespacio `H` vía
  suma por bloques: en `half` el mapa suma tiene rango 2 (núcleo 1D en el
  cociente); en `even` tiene rango 3 pero no es ortogonal a `v_0` (intersección
  con `H` de dim 2). El subespacio exacto de las 3 clases radiales queda por
  identificar; los índices radiales independientes en nuestro orden son
  `[0,1,2]` (half) y `[0,2,9]` (even).

#### d) Perfil `π`-ádico hasta `π²` (`π = 2φ-1`, `π² = 5`)

Calculado exactamente en `R/(π²) ≅ F_5[ε]/ε²` (`dual numbers`):

- En las **tres órbitas de la 600**: VF tiene `rank_Q=30`, `c_0=29`, `c_1=1`,
  `residual >=2 = 0`; `[rad; VF]` tiene `rank_Q=42`, `c_0=41`, `c_1=1`,
  `residual >=2 = 0`. Hay **exactamente un factor `π` de valoración 1 y
  ningún `π²`**, invariante por órbita.
- En los tres modelos de la 24: VF y `[rad; VF]` tienen `c_0 = rank_Q`,
  `c_1=0`, `residual=0`: sin torsión `π` en ningún modelo.
- (El 5-ádico sigue siendo exclusivo de la 600; el total `2π` de la truncada
  se reparte como `old` con `1π` + `[rad;VF]` con `1π`.)

#### Veredicto §2.6

1. **Corregido:** el bloque diagonal estable es `[rad; VF]`, no `VF` aislado;
   `trunc = old (+) [rad; VF]` exacto para todos los `k` en las tres órbitas
   de la 600 y los tres modelos de la 24 (`coupling = {}`).
2. **En la 600**, `(c_2,c_3)=(5,2)` de la truncada es invariante por órbita de
   `v_0`; `c_0/c_1` y el `VF` aislado son artefactos de la coordenada en
   `Z[phi]_2`. En `half`, `VF` da `{2:2,3:1}` y sólo `[rad;VF]` recupera
   `{2:1,3:2}`.
3. **En la 24**, `trunc` conserva `(c_2,c_3)` de la base dentro de cada modelo
   (`Δ_{k>=2}=0`), pero el valor absoluto depende del modelo entero
   (`std` vs Hurwitz).
4. **`π`:** un único factor de valoración 1, sin `π²`, invariante por órbita
   en la 600; ausente en la 24.
5. **Abierto:** demostrar la descomposición `old (+) [rad; VF]` más allá de
   estos casos; caracterizar el cociente radial 3D (no es simplemente `H` por
   suma de bloques); aplicar el operador a los deltaedros Frank–Kasper
   `Z14/Z15/Z16` una vez fijada esta base invariante.

Recibo: `resultados/probe_orbitas_600_y_24.json` · instrumento:
`probe_orbitas_600_y_24.py` (~27 s, RC 0).

### 2.7 Primer test en los deltaedros Frank–Kasper Z14/Z15/Z16 (`probe_frank_kasper.py`, 2026-12-28)

Se construyeron los grafos duales de los fullerenos pequeños C24 (D6d),
C26 (D3h), C28 (Td): Z14 (14v/36e, grados `12x5 + 2x6`), Z15
(15v/39e, `12x5 + 3x6`), Z16 (16v/42e, `12x5 + 4x6`). Se verificó convexidad
exacta de los modelos de centros de cara (precisiones decimales 1e3/1e4/1e5
y sin redondear) y del modelo Td exacto de Z16 (t = 2).
Se midió el perfil 2-ádico K = 14 de la rigidez 3D. **Hallazgo: los factores
`2²`/`2³` no son invariantes del grafo; mutan con el embedding entero.**

| Modelo | V/E | grados | convexo | perfil 2-ádico (K=14) |
| --- | --- | --- | --- | --- |
| Z14 = dual C24, exacto decimal | 14/36 | 12×5+2×6 | sí | `{0:33,1:3}` |
| Z14, precisión 1e3 | 14/36 | íd. | sí | `{0:34,1:1,2:1}` |
| Z15 = dual C26, exacto decimal | 15/39 | 12×5+3×6 | sí | `{0:32,1:5,3:1,7:1}` |
| Z15, precisión 1e3 | 15/39 | íd. | sí | `{0:34,1:3,4:2}` |
| Z16 = dual C28, exacto decimal | 16/42 | 12×5+4×6 | sí | `{0:33,1:6,2:2,6:1}` |
| Z16, precisión 1e4 | 16/42 | íd. | sí | `{0:36,1:2,2:3,3:1}` |
| Z16 exacto Td (t=2) | 16/42 | 12×5+4×6 | sí | `{0:32,1:5,2:1,3:4}` |

- En Z14 un cambio de redondeo (`1e3`) hace aparecer un `2²` que no está en
  el modelo exacto decimal; en Z15 el modelo exacto tiene un `2^7` y el `1e3`
  lo mueve a `2^4`; en Z16 dos modelos convexos válidos del **mismo grafo**
  dan `{2:2,6:1}` y `{2:1,3:4}` respectivamente. `2²`/`2³` mutan con la base.
- **Control:** una transformación unimodular GL3(Z) sobre el modelo Z14
  (`shear`) deja el perfil idéntico (`{0:33,1:3}`): la variación no es un
  simple cambio de base entero, sino de embedido/geometría entera.
- El modelo Z16 exacto `t=2` es convexo; `t ≠ 2` (tapas más altas) deja de
  ser convexo (hay caras coplanares / vértices a ambos lados), así que no son
  modelos válidos del mismo deltaedro.

**Consecuencia:** no hay un “perfil 2-ádico intrínseco” de Z14/Z15/Z16 sin
fijar un retículo entero/canónico. Los `2²`/`2³` de la 600-cell sí son
invariantes de las tres órbitas de `v0` en el **mismo** retículo de
`Z[phi]^4`; para comparar Frank–Kasper con la 600 habría que elegir una
realización entera canónica (p. ej. la del tiling tetraédrico o un
`Z[phi]`-modelo) antes de afirmar supervivencia.

**Cierre de §2.7.** Los embeddings `.xyz` redondeados a `1e3` quedan
descartados como objeto de comparación 2-ádica: redondear floats a `1e-3`
introduce factores primos arbitrarios en el determinante de la rigidez.
La comparación con la 600 debe hacerse sólo en retículos canónicos (`A15`
para `Z12`/`Z14`, `C15` para `Z16`) o familias polinomiales (`Z12(t)`).
El cruce con `probe_fk_vf.py` (Pestaña 3) confirma que el modelo canónico
`Z16_C15_Td` (C15 MgCu2, octavos; centro Mg 8a) tiene exactamente el mismo
perfil 2-ádico que nuestro Z16 Td exacto `t=2`: `{0:32,1:5,2:1,3:4}`
(en `probe_fk_vf.json`: `Z16_C15_Td`). No se vuelve a usar el modelo
redondeado para conclusiones.

Recibo: `resultados/probe_frank_kasper.json` · instrumento:
`probe_frank_kasper.py` (~0.4 s, RC 0).

### 2.8 Teorema `A ∨ B`, verificación literal y test de la 120-celda (`probe_teorema_desacoplo.py`, 2026-12-28)

**Teorema (suficiencia, exacto sobre cualquier DIP, en particular `Z` y
`Z[phi]`).** Ordenando filas `(old, [rad; VF])` y columnas
`(old_verts sin v_0, cut_verts)`:

`M_trunc = [[M_old, 0], [B, M_[rad;VF]]]`, con `B` soportado sólo en las
filas radiales. Hay dos condiciones suficientes independientes para
`M_trunc ~ M_old ⊕ M_[rad;VF]` exacto (todo `k`, todo primo):
- **A (caras triangulares en `old`):** si toda arista VF `(u_a,u_b)` ya es
  arista de `old`, el cambio unimodular de variables
  `x'_{c_a} = x_{c_a} - x_{u_a}` anula `B` (columna old `u_a` += columna
  cut `c_a` en las filas) y deja en cada fila VF un término
  `±d_{ab}^T(x_{u_a}-x_{u_b})`, que se cancela restando `±1` vez la fila
  primitiva de la arista `(u_a,u_b)` de `old`. Las direcciones primitivas
  son independientes de `t=p/q ∉ {0,1}` (verificado para
  `t=1/2,1/3,2/5,3/7` en las 3 órbitas de la 600).
- **B (`[rad;VF]` unimodular):** si todos los factores invariantes de
  `M_[rad;VF]` son `1`, una inversa derecha entera `X` (`C X=I`) elimina
  `B` por operaciones de columna sin tocar `old`: columna old `j` -=
  `∑_r B_{rj} X[:,r]`.

**Verificación literal de A (`B` queda exactamente en cero):**

| Caso | missing VF en old | `B_zero` | bloque diagonal exacto |
| --- | ---: | --- | --- |
| 600, 3 órbitas (`axis/half/even`) | 0 | sí | sí |
| 24, 3 modelos (`std`, Hurwitz axis/half) | 0 | sí | sí |
| 16-celda | 0 | sí | sí |
| 5-celda | 0 | sí | sí |
| `K5` deformado aleatorio (`Z^4`) | 0 | sí | sí (y `trunc=old+radVF` en p=2,3,5) |
| `K5` deformado sin arista `(1,2)` | 1 | **no** | **no** (p=2,5 fallan; p=3 aún coincide) |

- **Condición B (8-celda):** la 8-celda regular tiene `missing=6` (caras
  cuadradas) y `[rad;VF] = {0:10}`; se encontró un menor `10x10` con
  `det=±1`, se construyó la inversa derecha entera y se eliminó `B` por
  columnas: `B_zero=True`, `top/C` intactos → bloque diagonal exacto.
  La 8-celda deformada (determinista) tiene `missing=6`,
  `[rad;VF] = {0:9,4:1}`, sin menor unimodular, `B` no se elimina y no
  hay bloque diagonal. Esto confirma que B es suficiente y que sin A ni B
  puede romperse.

**Test decisivo de la 120-celda (2 órbitas):** la 120-celda tiene caras
pentagonales; en las dos órbitas `missing=6` (A falla) y
`[rad;VF] = {0:9,1:1}` (B falla: hay un factor 2). Sin embargo los perfiles
completos K=6 coinciden **exactamente en todo `k`**:

| Órbita de `v0` | `trunc` | `old` | `[rad;VF]` | coupling | A | B |
| --- | --- | --- | --- | --- | --- | --- |
| `(φ²,1,φ⁻²,0)` | `{0:1118,1:88}` | `{0:1109,1:87}` | `{0:9,1:1}` | `{}` | no | no |
| `(2,2,0,0)` | `{0:1117,1:89}` | `{0:1108,1:88}` | `{0:9,1:1}` | `{}` | no | no |

(`rank_Q` = 1206, 1196, 10 respectivamente; sin residuales `>=6`.)

**Veredicto §2.8:**
1. **Establecido exactamente (álgebra + código):** A y B son condiciones
   **suficientes** para `trunc = old ⊕ [rad;VF]` sobre cualquier DIP; la
   transformación literal se verificó con `B` exactamente cero en 600 (3
   órbitas), 24 (3 modelos), 16, 5, K5 deformado y 8-celda regular.
2. **Refutada la necesidad de A ∨ B:** la 120-celda falla A (`missing=6`) y
   B (`[rad;VF]={0:9,1:1}`), pero conserva `trunc = old ⊕ [rad;VF]` en
   `k=0,1` y en todo `k` en las dos órbitas. Se abre una **tercera
   condición oculta** (posiblemente: el término VF extra pertenece a una
   combinación entera de filas `old` usando relaciones de los pentágonos,
   no a una sola fila; o equivalencia de Smith no literal). No se afirma
   todavía bloque diagonal literal en la 120: sólo igualdad de perfiles.
3. **K5 sin arista** sí rompe A y los perfiles en p=2,5 (p=3 coincide por
   ser todo unidad), y la **8-celda** muestra el contraste A/B limpio.
4. **Abierto:** caracterizar la tercera condición; comprobar si en la 120
   hay bloque diagonal literal mediante combinaciones de filas old; y
   seguir con los retículos canónicos FK (`A15`, `C15`) y `Z12(t)`.

Recibo: `resultados/probe_teorema_desacoplo.json` · instrumento:
`probe_teorema_desacoplo.py` (~5m57s, RC 0).

### 2.9 Sombra proyectiva sobre `F4`, fibras y caminos nuevos (`probe_proyeccion_f4.py`, 2026-12-28)

Como `Z[phi]/(2) ≅ F4 = F2[phi]/(phi^2+phi+1)` (con `w = phi`, `w^2 = phi^2`),
cada vértice se reduce a un punto de `PG(3,4)` o a la fibra cero (si todas
sus coordenadas son pares). Medido exactamente:

| politopo | fibras módulo `2` (multiplicidad) | pts | rango `F4` | configuración proyectiva | cociente de aristas por color |
| --- | --- | ---: | ---: | --- | --- |
| 600 | `8·Z + 16·1111 + 24·{4 pts}` | 5 | 2 | recta isotrópica `PG(1,4)`; `q=0`, dot 0 entre los 5 | 6 pares×48, 4 fibras `24` autocontienen 36, `Z` conecta sólo a las 4 fibras `24` (24 c/u); `1111` no toca `Z` |
| 120 | `24·Z + 192·1111 + 96·{4 pts}` | 5 | 2 | misma recta isotrópica `PG(1,4)` | mismo patrón escalado; `1111` tiene 96 aristas internas |
| 24 std | `4·{6 pts}` | 6 | 3 | cuadrilátero completo en `PG(2,4)`: 6 puntos, 4 rectas triples | `K6` menos matching de 3 pares disjuntos (octaedro), 12 pares×8 |
| 24 Hurwitz | `8·Z + 16·1111` | 1 | 1 | un punto isotrópico + fibra cero | 64 aristas `Z–1111`, 32 internas `1111`; nada `Z–Z` |
| 16 | `2·{4 pts}` | 4 | 4 | marco ortogonal `0001,0010,0100,1000`; `q=1`, dot 0 | `K4`, 4 aristas por par |
| 8 | `16·1111` | 1 | 1 | un punto isotrópico | todo el grafo cae en un color |
| 5 | `1·Z + 1·{4 pts}` | 4 | 4 | marco ortogonal + vértice cero | `K5` completo, peso 1 |

**Órbitas y familias.**
- 600: `axis` (8) → fibra `Z`; `half` (16) → único punto `1111`; `even` (96)
  → los otros 4 puntos de la recta, 24 por punto. Esto explica por qué elegir
  `v0` en `axis`, `half` o `even` cambia el cociente `GF(4)` de §2.6: son
  tres posiciones proyectivas distintas (cero, punto distinguido `1111`,
  punto genérico de la recta).
- 24 Hurwitz: `axis` (8) → `Z`; `half` (16) → `1111`.
- 120 (7 familias de coordenadas): `(2,2,0,0)` (24) → `Z`; las tres familias
  `(s5,1,1,1)`, `(ph2,pm1^3)`, `(ph,ph,ph,pm2)` (64 c/u, total 192) → `1111`;
  las tres familias pares `(ph2,1,pm2,0)`, `(s5,ph,pm1,0)`, `(2,ph,1,pm1)`
  (96, 96, 192) → los 4 puntos restantes (24, 24, 48 por punto).

**Lectura geométrica.** La reducción módulo `2` no ve las aristas como
incidencia arbitraria: las organiza en fibras sobre una configuración
proyectiva mínima. La 600/120 comparten la **misma recta isotrópica
`PG(1,4)`** (polaridad ortogonal mod `2`); la 24 estándar es un **cuadrilátero
completo** (dual de un cuadrángulo) y la 24 Hurwitz colapsa a un punto; la
16 da un marco ortogonal y la 5 un marco con cero. La 8 también colapsa a
`1111`. El cociente de colores de aristas muestra que la sombra no determina
el grafo (600 y 120 tienen el mismo conjunto de 5 puntos pero pesos y
autoconexiones distintos), sino que **estratifica** las fibras que el
límite 2-ádico va resolviendo al subir a `mod 4`, `mod 8`, ..., `mod 2^K`.

**Rutas abiertas que toman forma (concretas):**
1. **Torre de lifting 2-ádico / geometría de fibras.** Subir de `mod 2` a
   `mod 2^K` y medir cómo se separan las fibras (tamaños 8/16/24/96 en 600;
   24/192/96 en 120) y cómo aparece cada factor invariante de Smith. Test
   directo: comparar el rango de las matrices de rigidez reducidas con el
   rango de tangentes/cotangentes de las fibras sobre cada punto de la recta;
   en particular explicar por qué el cociente `GF(4)` es dim 12 en `axis`
   (fibra cero) y dim 3 en `half/even` (puntos `1111` y genérico).
2. **Tercera condición de la 120 vía geometría de fibras y pentágonos.**
   Ya sabemos que `A ∨ B` no es necesario. Buscar si el término VF extra
   (las 6 aristas faltantes) pertenece a una combinación entera de filas
   `old` usando ciclos/flujos de la 120 (caras pentagonales); si sí, hay
   bloque diagonal literal con una condición C de “flujo de rigidez” y no
   mera coincidencia de Smith. La arista con `gcd=2` en un camino observado
   muestra que la obstrucción exacta puede ser un ciclo con coeficiente 2,
   no un camino simple.
3. **H4 → `PG(1,4)` y simetría.** El grupo de rotaciones de la 600 actúa
   sobre los 5 puntos de la recta isotrópica vía un subgrupo de
   `PGL(2,4) ≅ S5` (imagen natural `A5`/`S5`). Calcular imagen y núcleo de
   la acción modular, y comparar los estabilizadores de `axis`/`half`/`even`
   con los rangos 2-ádicos y el cociente `GF(4)`. Esto abre el puente con
   `PSL(2,4) ≅ A5`, el enlace icosaédrico y posibles códigos/arcos sobre `F4`.
4. **Dualidad proyectiva de politopos.** Pares que se espejan: `16` (marco)
   ↔ `8` (un punto); `24 std` (cuadrilátero) ↔ `24 Hurwitz` (un punto);
   `600/120` (misma recta); `5` (marco + cero, autodual). Test: construir la
   polaridad ortogonal mod `2` de cada configuración y ver si el dual
   proyectivo se corresponde con el dual del politopo o con otra
   coordenada/retículo (¿la no equivalencia de la 24 estándar/Hurwitz ya se
   ve aquí?).
5. **Puente Frank–Kasper canónico.** Proyectar los retículos `A15` (`Z12`,
   `Z14`) y `C15` (`Z16`) módulo `2`, clasificar sus sombras `F4`
   (puntos/rectas/cuadriláteros) y comparar con `2^2/2^3` de §2.7; esto
   reemplaza definitivamente los embeddings `.xyz` redondeados.
6. **Ramificación en `5` y pentágonos.** En `Z[phi]`, `5` ramifica
   (`(sqrt5)^2=5`): la degeneración `pi=sqrt5` relaciona la torsión
   `pi` de la 600 (sin `pi` en la 120) con el enlace icosaédrico frente a
   las caras pentagonales de la 120. Explorar la geometría proyectiva sobre
   `F5`/`F_pi` y su lifting, en paralelo a la torre `F4`.

Recibo: `resultados/probe_proyeccion_f4.json` · instrumento:
`probe_proyeccion_f4.py` (~2 s, RC 0).

## 3. Origen geométrico de la caída `pi` (5-ádica) en 600 vs 120

### 3.1 Grupo de simetría y estabilizadores (construidos exactamente)

- `H_4` tiene orden **14400** y se genera por 4 de las 120 reflexiones en
  las raíces (= vértices de la 600-celda), representadas como permutaciones
  de los 120 vértices (`geometria_pi.py`, 1.4 s).
- `Stab(V_0)` en la 600: orden **120**, `H_3 = A_5 x C_2`, grados de los
  elementos `{1:1, 2:31, 3:20, 5:24, 6:20, 10:24}` → **24 elementos de
  orden 5**. Figura de vértice: **icosaedro** (12 vecinos, 30 aristas VF;
  una órbita de 12 vértices y una de 30 aristas bajo `H_3`).
- `Stab(W_0)` en la 120: orden **24**, `S_4` (grados
  `{1:1, 2:9, 3:8, 4:6}`), **sin elementos de orden 5**. Figura de vértice:
  **tetraedro** (4 vecinos, 6 aristas VF; una órbita de 4 vértices).
- `|H_3| = 120 = 5 * 24` y el número de aristas VF `30 = 5 * 6` son
  múltiplos de 5; en la 120, `|S_4| = 24` y `6` aristas VF no lo son.

### 3.2 Testigos sellados (recomputados exactos en `Z[phi]`, `t = 1/2`)

- `S = pi * w` (suma de las 30 filas VF): `w = 0` en los 119 vértices
  viejos y `w(c_u) = -2 V_u + phi V_0` en los 12 vértices de corte
  (`pi = phi - 3`).
- `S' = pi * w'` (57 aristas viejas de `c`, coeficientes en `{1,2,3,4}`):
  `w'` soportado en **21 de los 119 vértices viejos**.

### 3.3 Acción de `H_3` sobre los testigos

- **`w` (clase VF): equivariante exacta.** Para los 120 elementos
  `g in H_3`: `g . w = w` (y el soporte de `w`, los 12 vértices de corte,
  es una órbita de `H_3`, el icosaedro). La clase `[w]` es un generador
  `H_3`-invariante de la recta `T_VF`.
- **`[w']` (clase base): carácter trivial.** Para los 120 elementos
  `g in H_3`, la clase en `T_base = F_5` cumple `g . [w'] = chi(g) [w']`
  con `chi(g) = 1` en **todas** (valores `{1: 120}`). Es decir, `H_3`
  actúa trivialmente sobre todo `T = T_base (+) T_VF` (dimensión 2 sobre
  `F_5`).
- El **soporte** del representante sellado `w'` (21 vértices) tiene
  estabilizador en `H_3` de orden **2** (`C_2`): órbitas `[1,1,1,1,1,1,1,
  2,2,2,2,2,2,2]` (7 vértices fijos y 7 pares). El representante `w'` no es
  invariante; lo es su clase.

### 3.4 Geometría del soporte de `w'` (21 vértices, conectado)

- Por conchas de distancia al cuadrado a `V_0` (tamaños de concha
  `12, 20, 12, 30, ...`): `d^2=(4,0)`: **6 de 12**; `(4,4)`: **8 de 20**;
  `(8,4)`: **2 de 12**; `(8,8)`: **5 de 30**; 0 en el resto (nada más allá
  de `d^2=(8,8)`). Total 21.
- Los **6 vecinos** de `V_0` presentes en el soporte inducen en el
  icosaedro `10` aristas VF, grados `[3,3,3,3,3,5]`, un solo componente:
  es la **rueda `W_5`** = vecindad cerrada de un vértice del icosaedro
  (un 5-ciclo + su centro).
- Subgrafo inducido por los 21 vértices en la 600-celda: **72 aristas**,
  conectado (un componente de 21), grados `{5:6, 6:7, 7:3, 9:1, 10:2, 11:2}`;
  distancias al cuadrado entre pares:
  `(4,0):72, (4,4):69, (8,4):26, (8,8):32, (8,12):7, (12,12):4`.
  Los 21 vértices generan todo `R^4` (span de dimensión 4).
- Las 57 aristas viejas de `c` por conchas de sus extremos:
  `(4,0)-(4,0):8, (4,0)-(4,4):17, (4,0)-(8,4):2, (4,4)-(4,4):4,
  (4,4)-(8,4):9, (4,4)-(8,8):10, (8,4)-(8,8):2, (8,8)-(8,8):5`.

### 3.5 Contraste con la 120-celda

- Rangos mod 5 (`phi -> 3`): `600 base 469`, `600 trunc 506`,
  `120 base 1200`, `120 trunc 1206` = `rank_Q` en la 120 (sin caída mod 5:
  no hay torsión `pi` en base ni en truncada; `dim T = 0`).
- El análogo directo de `S = pi w` no existe en la 120: la suma de las 6
  filas VF (tetraedro) **no es divisible por `pi`** (12 entradas con residuo
  no nulo mod `pi`, todas en los 4 vértices de corte).
- Lo que tiene la 600 y no la 120: figura de vértice **icosaédrica**
  (12 vértices, 30 aristas VF, `H_3` con 24 elementos de orden 5),
  frente a la **tetraédrica** (4 vértices, 6 aristas VF, `S_4` sin orden 5).
  La clase VF vive en el enlace icosaédrico (`w` sobre sus 12 vértices) y
  es un invariante exacto de `H_3`; la clase base es `H_3`-invariante y su
  representante sellado es un parche conectado de 21 vértices que contiene
  una estrella `W_5` (vecindad cerrada de un vértice) del icosaedro.

## 4. Cierre: (a) exacto, (b) módulo `2^k` finito, (c) conjetura abierta

### (a) Verificado exactamente (aritmética entera en `Z[phi]` / `Z`)

1. Motor de Smith local 2-ádico validado: 125/125 matrices aleatorias
   coinciden con la SNF entera exacta de `sympy` de la matriz embebida.
2. Perfiles de los 4 politopos racionales = SNF selladas de `v1.1.0`
   (`16-celda {0:18,1:3,2:1}`, `24-celda {0:54,1:20,2:10,3:2}`, etc.).
3. Filas primitivas truncadas idénticas en los 5 cortes `t` (600 y 120):
   el perfil 2-ádico es independiente de `t`.
4. Grupo `H_4` (14400) generado por 4 reflexiones; `Stab(V_0)` orden 120
   (`A_5 x C_2`, 24 de orden 5); `Stab(W_0)` orden 24 (`S_4`, 0 de orden 5).
5. Testigos `S = pi w`, `S' = pi w'` recomputados exactos: `w` en 12
   vértices de corte; `c` en 57 aristas viejas; `w'` en 21 vértices viejos.
6. `g . w = w` para los 120 `g in H_3` (equivarianza exacta).
7. `g . [w'] = [w']` para los 120 `g in H_3` (carácter trivial).
8. Soporte de `w'`: 21 vértices, conectado, 72 aristas inducidas, span 4;
   6 vecinos de `V_0` = rueda `W_5` del icosaedro; estabilizador `C_2`.
9. 120: sin torsión `pi` (rank mod 5 = rankQ en base y truncada); suma de
   las 6 filas VF no divisible por `pi`; figura de vértice tetraédrica.

### (b) Medido en módulo `2^k` finito (`K = 6`, residual `>= 6` = 0)

- La medición mod `2^6` es exacta para estas matrices porque el peeling
  termina con bloque vacío antes de `v = 6` (`sum c_v = rank_Q`); certifica
  que no hay factores de valoración `>= 6`.
- Perfiles `c_v` de la tabla 2.2 (120 y 600, base y truncada) y tabla 2.1
  (racionales); `R(k)` acumulados hasta `k = 4`.
- **Falsador de la conservación de la filtración 2-ádica por el corte:**
  refutada en general:
  - 600-celda: `c_2: 4 -> 5` y `c_3: 0 -> 2` (nuevas caídas `2^2` y `2^3`);
  - 16-celda: `c_2: 1 -> 2`;
  - 24-celda: `c_2 = 10`, `c_3 = 2` iguales (`c_1: 20 -> 17`);
  - 5-celda, 8-celda y 120-celda: parte no unidad sin cambios
    (`120: 88` factores `2^1` en base y truncada, ninguno `>= 2`).

### (c) Conjetura abierta

1. **Ley de truncación para la filtración 2-ádica.** Parcialmente respondida
   en §2.4, §2.5 y corregida en §2.6: el bloque diagonal estable no es `VF`
   aislado sino `[rad; VF]`; en las tres órbitas de la 600 y los tres modelos
   de la 24 vale exactamente `trunc = old (+) [rad; VF]` para todo `k`. En la
   600 la truncada conserva `(c_2,c_3)=(5,2)` al cambiar de órbita, mientras
   `c_0/c_1` y el `VF` aislado cambian; en `half`, `VF` da `{2:2,3:1}` y sólo
   `[rad;VF]` recupera `{2:1,3:2}`. §2.5 además refuta la universalidad para
   grafos irregulares. §2.8 demuestra que las condiciones A (todas las VF ya
   en old) y B (`[rad;VF]` unimodular) son suficientes para la identidad
   exacta (con cambio unimodular explícito), pero la 120-celda muestra que
   **no son necesarias**: falla A y B y aun así coincide en todo `k` (tercera
   condición oculta). Queda identificar esa condición, ver si la 120 admite
   bloque diagonal literal, caracterizar el cociente radial 3D (no es
   simplemente `H=v_0^perp`) y aplicar el operador en retículos canónicos
   Frank–Kasper (`A15`, `C15`) o familias `Z12(t)`. El primer test (§2.7)
   mostró que los `2²`/`2³` de embeddings sueltos mutan con la base.
2. **Origen 5-ádico.** Conjetura: la torsión `pi` de la 600-celda es un
   fenómeno `H_3`-equivariante del enlace icosaédrico: `H_3` actúa
   trivialmente sobre `T = T_base (+) T_VF` (dim 2, `F_5`), `5 | |H_3| = 120`
   y `5 | 30` aristas VF, con 24 rotaciones de orden 5; en la 120 el
   estabilizador `S_4` no tiene orden 5, `6` aristas VF no son múltiplo de
   5 y la suma VF no es divisible por `pi`. §2.6 añade que el perfil `π` de
   `[rad;VF]` tiene exactamente un factor de valoración 1, sin `π²`, y es
   invariante en las tres órbitas de la 600; en la 24 no hay `π`. Falta
   probar que la torsión `pi` del retículo `H_4` (600) se genera por sumas
   de órbitas del enlace y explicar por qué la 120 no la tiene.
3. **Representante invariante de la clase base.** No se ha buscado si
   `[w']` admite un cociclo `H_3`-invariante (el sellado tiene solo `C_2`);
   además `|H_3| = 120 = 0 mod 5`, así que promediar mod 5 sobre `H_3`
   no da un representante no nulo. Queda abierto encontrar el soporte
   mínimo o un representante con simetría.
4. **SNF completa sobre `Z[phi]`.** Con la parte 5-ádica (`1^506, pi, pi`),
   la 2-ádica (esta nota) y los primos partidos sin caída (`p = 11, 19,
   ...`), falta cerrar la presencia de otros primos (norma de elementos
   primos) y la estructura global del cokernel; la SNF completa sobre el
   anillo euclídeo `Z[phi]` sigue abierta.
5. **Torre proyectiva `F4` y lifting 2-ádico.** §2.9 identifica la sombra
   módulo `2` de cada politopo: 600/120 → recta isotrópica `PG(1,4)`; 24
   estándar → cuadrilátero completo en `PG(2,4)`; 24 Hurwitz y 8 → un punto
   isotrópico; 16 → marco ortogonal; 5 → cero + marco. Queda abierto el
   lifting a `mod 2^K` (cómo las fibras 8/16/24/96 resuelven los factores de
   Smith), la tercera condición de la 120 vía flujos de rigidez/pentágonos,
   la acción `H4 → PGL(2,4) ≅ S5`, y el puente proyectivo con los retículos
   canónicos `A15`/`C15` de Frank–Kasper.

## 5. Reproducción y archivos

```sh
cd ~/lanzamiento-corpus/investigacion-cruce-puentes-2adico
python3 -B autotest_smith_2adico.py       # RC 0, 125/125 OK (~1 s; usa sympy)
python3 -B perfil_2adico.py racionales    # RC 0 (~0.02 s)
python3 -B perfil_2adico.py 120           # RC 0 (~0.5-1.3 min)
python3 -B perfil_2adico.py 600           # RC 0 (~4 s)
python3 -B perfil_2adico.py todo          # RC 0 (~2 min, JSON completo)
python3 -B geometria_pi.py                # RC 0 (~3 s)
python3 -B probe_vf_2adico.py             # RC 0, invariante VF ~1.6 s
python3 -B probe_schur_universalidad.py   # RC 0, Schur/primos/irregulares ~18 s
python3 -B probe_orbitas_600_y_24.py      # RC 0, orbitas 600/24 y pi ~27 s
python3 -B probe_frank_kasper.py          # RC 0, Z14/Z15/Z16 y base ~0.4 s
python3 -B probe_teorema_desacoplo.py     # RC 0, teorema A/B y 120-cell ~5m57s
python3 -B probe_proyeccion_f4.py          # RC 0, sombra proyectiva F4 ~2 s
```

Archivos:
- `comun.py` — `Z[phi]`, 4-politopos racionales, par 600/120, truncación,
  rigidez con filas primitivas, álgebra lineal `F_4` con bitsets y rango
  mod primo.
- `smith_2adico.py` — motor de Smith local 2-ádico exacto (peeling con
  pivotes unidad, Schur, Newton 2-ádico).
- `perfil_2adico.py` — perfiles 2-ádicos de racionales, 120 y 600 (base vs
  truncada), invarianza en `t` y salida JSON.
- `geometria_pi.py` — `H_4`, estabilizadores, testigos `pi`, acción de
  `H_3`, geometría de soportes y contraste 120.
- `autotest_smith_2adico.py` — validación contra `sympy` (SNF entera
  exacta de la matriz embebida).
- `probe_vf_2adico.py` — localización de los factores nuevos `k >= 2` en el
  bloque VF (base/truncada, seis politopos).
- `probe_schur_universalidad.py` — complemento de Schur radial en la 600,
  descomposición old/VF, rangos mod 3 y mod 5, perturbaciones no regulares y
  contraejemplo irregular.
- `probe_orbitas_600_y_24.py` — tres órbitas de v0 en la 600, tres modelos
  de la 24, perfil `[rad;VF]`, cociente GF(4) y perfil π hasta π².
- `probe_frank_kasper.py` — grafos duales Z14/Z15/Z16 (C24/C26/C28),
  convexidad exacta, perfiles 2-ádicos K=14 en varios embedidos y control
  GL3(Z).
- `probe_teorema_desacoplo.py` — verificación literal de las condiciones
  suficientes A/B (600, 24, 16, 5, K5, 8-celda) y perfiles completos de la
  120-celda en dos órbitas.
- `probe_proyeccion_f4.py` — sombra proyectiva módulo `2` sobre `F4`
  (configuración, fibras, rango, dot/norma, cociente de aristas, órbitas de
  600/24 y familias de 120).
- `resultados/perfil_2adico_completo.json`, `resultados/geometria_pi.json`,
  `resultados/probe_vf_2adico.json`,
  `resultados/probe_schur_universalidad.json`,
  `resultados/probe_orbitas_600_y_24.json`,
  `resultados/probe_frank_kasper.json`,
  `resultados/probe_teorema_desacoplo.json`,
  `resultados/probe_proyeccion_f4.json`.
- `NOTA_2ADICO.md` — esta nota.
