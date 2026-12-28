# costura-dag v1.2.0 — Corte 24

## Nuevo / cerrado

- **`Z_9` (`s=20`): cierre exacto `s(Z_9)=19`.**
  Se fijan las 2 o 3 rectas 4-secantes de las únicas distribuciones posibles
  (`D`: `n_4=2`, `[20,1,13,55,2]`; `E`: `n_4=3`, `[20,0,16,52,3]`) y se parte
  por topología: `D` con `L_1∩L_2 ∈ S` o fuera; `E` concurrente con el punto
  común en `S` o fuera; `E` triángulo con `r=0..3` vértices en `S`. Con puntos
  canónicos `WLOG` y la identidad local `-r_0+r_2+2r_3+3r_4 = 10+9x_P`,
  los **8/8 subcasos son `INFEASIBLE`** (CP-SAT, máximo 37.62 s).
  `K_{19,19}` verificado; secuencia `q=2,3,4,5,7,8,9: 2,3,6,7,13,16,19`.
  La órbita de tamaño 13 del ciclo de Singer (subplano de Baer `PG(2,3)`) se
  descarta a mano.
- **Paley `2-(47,23,11)`: test quirúrgico de `g_t`.**
  En `t ∈ {1,10,11,12,22,23,24}`, MILP exacto (HiGHS, óptimos probados):
  `τ_t = 4,22,23,27,46,47,51`;
  `g_t = 1,1,0,2,1,0,1`.
  Coincide con la ley extrapolada de Paley 43: `g=0` en `{11,23}`,
  `g=1` en `{1,10,22,24}`, `g_{λ+1}=2`; `τ_24=51=τ_1+47`.

## Sin cambios

- `τ_box(K_13^6) = 27` exacto; `Z_8=16`; lema de Paley `g_λ=g_k=0`,
  `g_{k-1}=1`; Paley 43 completo (`max g_t=2`).

## Verificación

- `costura_dag/SHA256SUMS.txt`: 233/233 entradas OK.
- `corte_34c_verificacion.py`: `RC 0`, `todas_ok: true`
  (`corte_34c_verificacion.json`).
- Licencia dual: código GPL-3.0-or-later (`LICENSE`); nota, testigos, tablas y
  manifiesto CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`).
- DOI de concepto: `10.5281/zenodo.25538055` (v1.1.0: `10.5281/zenodo.25544114`;
  v1.0.0: `10.5281/zenodo.25538056`).
