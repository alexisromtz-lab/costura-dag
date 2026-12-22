# Salida 3 — `costura-dag` v1.0.0

Corte 23 de la línea `costura_dag`: dos bloques cerrados y verificables, con
Paley 43 y `Z_9` (`s=20`) declarados como trabajo abierto.

## Bloques cerrados

1. **Zarankiewicz diagonal `K_{2k+1}^k` (`k ≤ 6`).**
   `τ_box(K_13^6) = 27` exacto (`z = 142`). Poda `2164 → 451 → 32` perfiles de
   fila; `32/32 UNSAT` en Glucose42 con ruptura lexicográfica, sin timeouts;
   testigo `w=27` verificado. Refutación doble de `H32a`: asintótica y ya en
   `k=6` (`3k+8 = 26` era la predicción).
2. **Bicliques máximos de `Z_q` (`q = 2, 3, 4, 5, 7, 8`).**
   Secuencia exacta `2, 3, 6, 7, 13, 16`. `Z_8 = 16` cerrado con testigo
   `K_{16,16}` verificado y cota de doble conteo `n_0 ≤ 49/3 = 16.333 < 17`.
   En `Z_9` Desarguesiano, `s=21` queda excluido por Ball–Blokhuis–Mazzocca.
3. **Lema corto de Paley.**
   En todo diseño simétrico `2-(v,k,λ)` con `0 < λ < k`:
   `g_λ = 0`, `g_k = 0`, y `g_{k-1} = 1` para Paley `2-(2k+1,k,(k-1)/2)`.
   Verificado en Paley 19, 23 y 31.

## Trabajo abierto (no incluido en el cierre)

- **`Z_9`:** `19 ≤ s ≤ 20`. `K_{19,19}` verificado; `s=20` sigue abierto
  (SAT y MILP agotaron presupuesto sin decidir).
- **Paley `2-(43,21,10)` / `H33b`:** barrido parcial
  `t = 1, 11, 12, 17, 18, 19, 22` (`τ = 4,25,27,37,39,41,47`; `g_t = 1,2,2,2,2,2,1`).
  `τ_22 = 47 = τ_1 + 43` confirma la periodicidad `k=21` en ese punto, pero no
  cierra el techo `max g_t = 2`.

## Contenido

- `costura_dag/` — bundle de investigación con **184 archivos** y
  `costura_dag/SHA256SUMS.txt` (184 entradas, verificado).
  - `costura_dag/NOTA_RANGO_FILTRADO_Y_ACOPLAMIENTO.md` — nota completa, §33.
  - `costura_dag/corte_33a_verificacion_teoria.py` (+ `.json`) — testigo `Z_7`,
    lema Paley y cotas espectrales.
  - `costura_dag/sat_k6_lex.py`, `run_sat_profiles.py`,
    `sat_k6_profiles_resultado.json`, `testigo_k6_w27.json`,
    `corte_33b_cierre_k6.py` (+ `.json`) — cierre exacto `τ_box(K_13^6)=27`.
  - `costura_dag/corte_33c_paley43_dirigido.py` (+ `.json`) — Paley 43 dirigido.
  - `costura_dag/corte_33d_z8_z9_particion.py`, `corte_33d_cierre_z8.py`,
    `corte_33d_Z8_s16_testigo.json`, `corte_33d_Z9_s19_testigo.json`,
    `corte_33d_Z9_s20_milp.json`, `corte_33d_cierre.json` — `Z_8` cerrado y
    estado de `Z_9`.
- `LICENSE` — GPLv3 (texto completo) para código.
- `LICENSE-CC-BY-4.0.txt` — CC BY 4.0 (texto legal completo) para nota/datos.
- `LICENSES.md` — reparto exacto por patrón de archivo.
- `CITATION.cff`, `.zenodo.json`, `zenodo.md` — metadatos de cita y depósito.
- `depositar_zenodo.py` — despachador en seco por defecto; requiere
  `ZENODO_TOKEN` en el entorno para publicar.
- `RELEASE_NOTES_v1.0.0.md` — notas de la etiqueta `v1.0.0`.
- `SHA256SUMS_PUBLICACION.txt` — hashes de los entregables de publicación.

## Reproducir

```bash
cd costura_dag
shasum -a 256 -c SHA256SUMS.txt

# Cierre k=6
python3 sat_k6_lex.py 26 3,3,3,2,2,2,2,2,2,2,1,1,1 glucose42
python3 run_sat_profiles.py
python3 corte_33b_cierre_k6.py

# Z_8 / Z_9
python3 corte_33d_z8_z9_particion.py 8 16
python3 corte_33d_cierre_z8.py
```

## Cita

Si usas este corte, cita la release `v1.0.0` del repositorio
`https://github.com/alexisromtz-lab/costura-dag` y el DOI de Zenodo (pendiente
de depósito; ver `zenodo.md`).
