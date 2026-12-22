# costura-dag v1.1.0 — Corte 23 (actualización)

## Nuevo / cerrado

- **Paley `2-(43,21,10)` completo (`t=1..21`, más `t=22`):**
  `τ_t = 4,7,9,11,13,15,17,19,20,21,25,27,29,31,33,35,37,39,41,42,43`;
  `g_t = 1,2,2,2,2,2,2,2,1,0,2,2,2,2,2,2,2,2,2,1,0`.
  `max g_t = 2`; ceros en `t=λ=10` y `t=k=21`; `g_{λ+1}=2`, `g_{k-1}=1`,
  `g_1=1`; `τ_22=47=τ_1+43`, `g_22=g_1=1`.
- **Optimalidad `t=4..7`:** `t=4` CP-SAT `OPTIMAL=11`; `t=5,6,7` no binario
  mínimo `13,15,17` y binario con `Σx≤τ_t−1` `INFEASIBLE`.
  `H_BINARIO_PALEY` se sostiene en `t=4..7` y `17..19`; `H33b` no se falsa.
- **`Z_9` (`s=20`):** reducción a seis distribuciones de intersección:
  `m=3` (A,B) UNSAT; `m=5` (F) 21/21 UNSAT; `m=4` (C,D,E) con C INFEASIBLE.
  Sólo D y E quedan abiertos; `19 ≤ s(Z_9) ≤ 20`.

## Sin cambios

- `τ_box(K_13^6) = 27` exacto; `Z_q` `q=2,3,4,5,7,8`: `2,3,6,7,13,16`;
  `Z_8=16`; lema de Paley `g_λ=g_k=0`, `g_{k-1}=1`.

## Verificación

- `costura_dag/SHA256SUMS.txt`: 227/227 entradas OK.
- Licencia dual: código GPL-3.0-or-later (`LICENSE`); nota, testigos, tablas y
  manifiesto CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`).

## DOI

- Zenodo v1.1.0: `10.5281/zenodo.25544114` — https://zenodo.org/records/25544114
- Zenodo v1.0.0: `10.5281/zenodo.25538056`
