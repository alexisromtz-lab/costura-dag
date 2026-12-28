# Salida 3 — `costura-dag` v1.2.0

Corte 24 de la línea `costura_dag`: se cierra `Z_9` (`s(Z_9)=19`) fijando las
rectas 4-secantes y se verifica la ley de `g_t` en un test quirúrgico de Paley
`2-(47,23,11)`.

## Bloques cerrados

1. **Zarankiewicz diagonal `K_{2k+1}^k` (`k ≤ 6`).**
   `τ_box(K_13^6) = 27` exacto (`z = 142`). Poda `2164 → 451 → 32` perfiles de
   fila; `32/32 UNSAT` en Glucose42 con ruptura lexicográfica, sin timeouts;
   testigo `w=27` verificado. Refutación doble de `H32a`: asintótica y ya en
   `k=6` (`3k+8 = 26` era la predicción).
2. **Bicliques máximos de `Z_q` (`q = 2, 3, 4, 5, 7, 8, 9`).**
   Secuencia exacta `2, 3, 6, 7, 13, 16, 19`. `Z_8 = 16` cerrado con testigo
   `K_{16,16}` verificado y cota de doble conteo `n_0 ≤ 49/3 = 16.333 < 17`.
   `Z_9 = 19` cerrado en §34.1: los 8 subcasos de las distribuciones D (`n_4=2`)
   y E (`n_4=3`) son `INFEASIBLE` en CP-SAT con las rectas 4-secantes fijadas;
   `K_{19,19}` verificado; `s=21` ya excluido por Ball–Blokhuis–Mazzocca.
3. **Lema corto de Paley.**
   En todo diseño simétrico `2-(v,k,λ)` con `0 < λ < k`:
   `g_λ = 0`, `g_k = 0`, y `g_{k-1} = 1` para Paley `2-(2k+1,k,(k-1)/2)`.
   Verificado en Paley 19, 23 y 31.
4. **Paley `2-(43,21,10)` completo (`t=1..21`, más `t=22`).**
   `τ_t = 4,7,9,11,13,15,17,19,20,21,25,27,29,31,33,35,37,39,41,42,43`;
   `g_t = 1,2,2,2,2,2,2,2,1,0,2,2,2,2,2,2,2,2,2,1,0`.
   `max g_t = 2`; ceros exactamente en `t=λ=10` y `t=k=21`; `g_{λ+1}=2`,
   `g_{k-1}=1`, `g_1=1`; `τ_22=47=τ_1+43`, `g_22=1=g_1`.
   Optimalidad de `t=4..7` probada: `t=4` CP-SAT `OPTIMAL=11`; para `t=5,6,7`
   el mínimo no binario (`x_0≥2`) es `13,15,17` y el binario con `Σx≤τ_t−1`
   es `INFEASIBLE`. `H_BINARIO_PALEY` se sostiene en `t=4..7` y `17..19`.
   `H33b` no se falsa en el barrido completo.
5. **`Z_9` (`s=20`): cierre exacto (`s(Z_9)=19`).**
   Se fijan las 2 o 3 rectas 4-secantes y se parte por topología (D: `p` en
   `S`/fuera; E concurrente: `p` en `S`/fuera; E triángulo: `r=0..3` vértices
   en `S`), con puntos canónicos `WLOG` y la identidad local
   `-r_0+r_2+2r_3+3r_4 = 10+9x_P`. Los 8 subcasos son `INFEASIBLE`
   (tiempo máximo 37.62 s). La órbita de tamaño 13 del ciclo de Singer
   (subplano de Baer `PG(2,3)`) se descarta a mano. Secuencia suma `q=9:19`.
6. **Paley `2-(47,23,11)`: test quirúrgico de la ley de `g_t`.**
   En `t ∈ {1,10,11,12,22,23,24}` (MILP exacto HiGHS, todos óptimos):
   `τ_t = 4,22,23,27,46,47,51` y
   `g_t = 1,1,0,2,1,0,1`, coincidiendo con la ley extrapolada de Paley 43:
   `g=0` en `{λ,k}={11,23}`, `g=1` en `{1,λ−1,k−1,k+1}={1,10,22,24}`,
   `g_{λ+1}=g_{12}=2`. Además `τ_24=51=τ_1+47` (primer desplazamiento del
   periodo `k=23` observado).

## Trabajo abierto (no incluido en el cierre)

- **Ley de `g_t` en Paley `2-(2k+1,k,(k-1)/2)`:** evidencia en `p=43` (barrido
  completo) y `p=47` (7 valores quirúrgicos); no hay prueba para todo
  `p≡3 (mod 4)`.
- **`H_BINARIO_PALEY` y periodicidad `τ_{t+k}=τ_t+v`:** observados en `p=43`
  y `p=47` (en `t=24=1+23`); quedan como corolarios abiertos.

## Contenido

- `costura_dag/` — bundle de investigación con **234 archivos** y
  `costura_dag/SHA256SUMS.txt` (233 entradas, verificado).
  - `costura_dag/NOTA_RANGO_FILTRADO_Y_ACOPLAMIENTO.md` — nota completa, §34
    (cierre de `Z_9` y test Paley 47).
  - `costura_dag/corte_34a_z9_s20_rectas_fijas.py` (+ `.json`) — cierre de
    `Z_9` (`s=20`) con rectas 4-secantes fijadas y 8 subcasos.
  - `costura_dag/corte_34b_paley47_quirurgico.py` (+ `.json`) — test quirúrgico
    `t={1,10,11,12,22,23,24}` en Paley `2-(47,23,11)`.
  - `costura_dag/corte_34c_verificacion.py` (+ `.json`) — verificación
    independiente (solo stdlib) del corte 34; `RC 0`, `todas_ok: true`.
  - `costura_dag/corte_33a_verificacion_teoria.py` (+ `.json`) — testigo `Z_7`,
    lema Paley y cotas espectrales.
  - `costura_dag/sat_k6_lex.py`, `run_sat_profiles.py`,
    `sat_k6_profiles_resultado.json`, `testigo_k6_w27.json`,
    `corte_33b_cierre_k6.py` (+ `.json`) — cierre exacto `τ_box(K_13^6)=27`.
  - `costura_dag/corte_33c_paley43_dirigido.py` (+ `.json`),
    `corte_33f_paley43_completo.py` (+ `.json`),
    `corte_33f_optimalidad_t4_7.py` (+ `.json`) — Paley 43 completo y
    optimalidad `t=4..7`.
  - `costura_dag/corte_33d_z8_z9_particion.py`, `corte_33d_cierre_z8.py`,
    `corte_33d_Z8_s16_testigo.json`, `corte_33d_Z9_s19_testigo.json`,
    `corte_33d_Z9_s20_milp.json`, `corte_33d_cierre.json` — `Z_8` cerrado y
    testigo `K_{19,19}`.
  - `costura_dag/corte_33e_z9_s20_sat.py`, `corte_33e_z9_s20_sat_m5_*.json`,
    `corte_33e_z9_s20_cpsat_m4.py` (+ `.json`), `corte_33e_z9_s20_u.py`,
    `corte_33e_z9_s20_resumen.json`, `anneal_z9.c` — reducción previa de `Z_9`.
- `LICENSE` — GPLv3 (texto completo) para código.
- `LICENSE-CC-BY-4.0.txt` — CC BY 4.0 (texto legal completo) para nota/datos.
- `LICENSES.md` — reparto exacto por patrón de archivo.
- `CITATION.cff`, `.zenodo.json`, `zenodo.md` — metadatos de cita y depósito.
- `depositar_zenodo.py` — despachador en seco por defecto; requiere
  `ZENODO_TOKEN` en el entorno para publicar.
- `RELEASE_NOTES_v1.0.0.md`, `RELEASE_NOTES_v1.1.0.md`,
  `RELEASE_NOTES_v1.2.0.md` — notas de etiquetas.
- `SHA256SUMS_PUBLICACION.txt` — hashes de los entregables de publicación.

## Reproducir

```bash
cd costura_dag
shasum -a 256 -c SHA256SUMS.txt

# Corte 34: cierre Z_9 y Paley 47
python3 -B corte_34a_z9_s20_rectas_fijas.py all 120 1
python3 -B corte_34b_paley47_quirurgico.py 1,10,11,12,22,23,24 300
python3 -B corte_34c_verificacion.py

# Cierre k=6
python3 sat_k6_lex.py 26 3,3,3,2,2,2,2,2,2,2,1,1,1 glucose42
python3 run_sat_profiles.py
python3 corte_33b_cierre_k6.py

# Paley 43 completo y optimalidad t=4..7
python3 corte_33f_paley43_completo.py
python3 corte_33f_optimalidad_t4_7.py all

# Z_8 / Z_9 (reducción previa)
python3 corte_33d_z8_z9_particion.py 8 16
python3 corte_33d_cierre_z8.py
python3 corte_33e_z9_s20_sat.py 3
python3 corte_33e_z9_s20_cpsat_m4.py C 600
```

## Cita

Si usas este corte, cita la release `v1.2.0` del repositorio
`https://github.com/alexisromtz-lab/costura-dag` (DOI de concepto
`10.5281/zenodo.25538055`; versiones previas: v1.1.0
`10.5281/zenodo.25544114`, v1.0.0 `10.5281/zenodo.25538056`).
