# Zenodo — Salida 3 (`costura-dag` v1.1.0)

## Registro

- **Título:** Corte 23: cota exacta de Zarankiewicz para `k ≤ 6`, Paley 43 completo y bicliques máximos en planos proyectivos `q ≤ 8`
- **Autor:** José Alexis Román Martínez (`Román Martínez, José Alexis`)
- **ORCID:** `0009-0001-9116-075X`
- **Correo:** `alexis_romtz@hotmail.com`
- **Afiliación:** Platino Labs
- **Tipo:** Preprint (nota) + Software/Dataset (código, testigos y manifiesto)
- **Versión:** v1.1.0
- **Idioma:** Español (`spa`)
- **Fecha:** 2026-12-22
- **Licencia del registro:** CC BY 4.0 (nota, testigos, tablas y manifiesto); el código/scripts/verificadores se distribuyen bajo **GPLv3 (GPL-3.0-or-later)**. Ver `LICENSES.md`.
- **DOI v1.0.0:** `10.5281/zenodo.25538056` (https://zenodo.org/records/25538056)
- **DOI v1.1.0:** `10.5281/zenodo.25544114`
- **Registro Zenodo v1.1.0:** https://zenodo.org/records/25544114
- **Repositorio:** https://github.com/alexisromtz-lab/costura-dag (tag `v1.1.0`)

## Abstract

Actualización v1.1.0 del corte 23 de `costura_dag`.
(1) **Zarankiewicz diagonal `K_{2k+1}^k` hasta `k=6`:** `τ_box(K_13^6) = 27` exacto (`z = 142`); poda `2164→451→32`, `32/32 UNSAT` en Glucose42 y testigo `w=27` verificado; refuta `H32a` asintóticamente y ya en `k=6`.
(2) **Bicliques máximos de `Z_q` para `q=2,3,4,5,7,8`:** secuencia exacta `2,3,6,7,13,16`; `Z_8=16` por testigo `K_{16,16}` y doble conteo `n_0 ≤ 49/3 < 17`; en `Z_9` Desarguesiano `s=21` excluido por Ball–Blokhuis–Mazzocca.
(3) **Lema de Paley:** `g_λ=g_k=0` en todo diseño simétrico `2-(v,k,λ)` con `0<λ<k`, y `g_{k-1}=1` en Paley.
(4) **Paley `2-(43,21,10)` completo:** `t=1..21` con `τ_t = 4,7,9,11,13,15,17,19,20,21,25,27,29,31,33,35,37,39,41,42,43` y `g_t = 1,2,2,2,2,2,2,2,1,0,2,2,2,2,2,2,2,2,2,1,0`; `max g_t=2`, ceros en `t=λ=10` y `t=k=21`, `τ_22=47=τ_1+43`, `g_22=g_1=1`. Optimalidad de `t=4..7` probada; `H_BINARIO_PALEY` se sostiene en `t=4..7` y `17..19`; `H33b` no se falsa.
(5) **`Z_9` (`s=20`):** `19 ≤ s ≤ 20`; `K_{19,19}` verificado. Seis distribuciones posibles de intersección: `m=3` (A,B) UNSAT; `m=5` (F) 21/21 UNSAT; `m=4` (C,D,E) con C INFEASIBLE y D,E abiertos. Si D y E son infactibles, `s(Z_9)=19`.

## Métodos (resumen)

SAT con variables por celda, cardinalidades exactas y ruptura de simetría (Glucose42); CP-SAT (OR-Tools) para Paley 43 y `Z_9`; MILP entero con `scipy.optimize.milp`/HiGHS; recocido simulado en C para cotas inferiores; verificación independiente de cada testigo; manifiesto SHA-256 de 227 archivos. Entorno: Python 3.9, `python-sat`, `scipy` 1.13, OR-Tools 9.15, HiGHS; `anneal_k6.c` y `anneal_z9.c` compilados localmente.

## Límites

- `Z_9`: `s=20` sólo puede existir en las distribuciones D (`n4=2`) o E (`n4=3`); se reporta `19 ≤ s ≤ 20`, no un máximo.
- Paley 43: barrido completo `t=1..21` y optimalidad `t=4..7`; `H33b` no se falsa ni se prueba para todo `t`.
- La refutación asintótica de `H32a` es la derivación del corte §33; el `k=6` se cierra por SAT exacto.
- `Z_8 = 16` usa la cota de doble conteo `n_i`; no depende del MILP.

## Keywords

Zarankiewicz; `K_{k,k}`-free matrices; block designs; Paley designs; symmetric designs; projective planes; bicliques; SAT; MILP; CP-SAT; exact computation; combinatorics.

## Ficheros para subir

- `costura_dag-v1.1.0.tar.gz` (archivo determinista del tag `v1.1.0`)
- `SHA256SUMS_PUBLICACION.txt`
- `README.md`, `LICENSES.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`
- `zenodo.md`, `CITATION.cff`, `.zenodo.json`

## Metadatos JSON

Bloque listo para pegar/llamar a la API en `.zenodo.json` y al final de este archivo:

```json
{
  "title": "Corte 23: cota exacta de Zarankiewicz para k ≤ 6, Paley 43 completo y bicliques máximos en planos proyectivos q ≤ 8",
  "upload_type": "publication",
  "publication_type": "preprint",
  "description": "<p>Corte 23 de la línea <code>costura_dag</code>, versión 1.1.0: bloques cerrados y frontera abierta declarada.</p><p><strong>Zarankiewicz diagonal <code>K_{2k+1}^k</code> (k ≤ 6):</strong> <code>τ_box(K_13^6) = 27</code> exacto (<code>z = 142</code>). Poda de perfiles <code>2164 → 451 → 32</code>, <code>32/32 UNSAT</code> en Glucose42 con ruptura lexicográfica, sin timeouts, y testigo <code>w=27</code> verificado. Refuta <code>H32a</code> de forma asintótica y ya en <code>k=6</code>.</p><p><strong>Bicliques máximos de <code>Z_q = J − A<sub>PG(2,q)</sub></code> para q = 2,3,4,5,7,8:</strong> secuencia exacta <code>2,3,6,7,13,16</code>. <code>Z_8 = 16</code> por testigo <code>K_{16,16}</code> y doble conteo <code>n_0 ≤ 49/3 = 16.333 &lt; 17</code>; en <code>Z_9</code> Desarguesiano se excluye <code>s=21</code> por Ball–Blokhuis–Mazzocca.</p><p><strong>Lema de Paley:</strong> en todo diseño simétrico <code>2-(v,k,λ)</code> con <code>0&lt;λ&lt;k</code>, <code>g_λ = g_k = 0</code>, y en Paley <code>2-(2k+1,k,(k-1)/2)</code>, <code>g_{k-1} = 1</code>.</p><p><strong>Paley 2-(43,21,10) completo (t=1..21, más t=22):</strong> <code>τ_t = 4,7,9,11,13,15,17,19,20,21,25,27,29,31,33,35,37,39,41,42,43</code>; <code>g_t = 1,2,2,2,2,2,2,2,1,0,2,2,2,2,2,2,2,2,2,1,0</code>; <code>max g_t = 2</code>; ceros exactamente en <code>t=λ=10</code> y <code>t=k=21</code>; <code>g_{λ+1}=2</code>, <code>g_{k-1}=1</code>, <code>g_1=1</code>; <code>τ_22=47=τ_1+43</code>, <code>g_22=1=g_1</code>. Optimalidad de <code>t=4..7</code> probada (CP-SAT <code>OPTIMAL=11</code> en t=4; no binario mínimo 13,15,17 y binario con suma ≤τ−1 INFEASIBLE en t=5,6,7). <code>H_BINARIO_PALEY</code> se sostiene en t=4..7 y 17..19; <code>H33b</code> no se falsa en el barrido completo.</p><p><strong>Z_9 (s=20):</strong> <code>19 ≤ s ≤ 20</code>; <code>K_{19,19}</code> verificado. Las seis distribuciones de intersección posibles se reducen a: m=3 (A,B) UNSAT; m=5 (F) 21/21 UNSAT; m=4 (C,D,E) con C INFEASIBLE y D,E abiertos. Si D y E son infactibles, <code>s(Z_9)=19</code>.</p><p>Licencia: nota, testigos, tablas y manifiesto bajo CC BY 4.0; código, scripts SAT/MILP y verificadores bajo GPLv3 (GPL-3.0-or-later).</p>",
  "language": "spa",
  "license": "cc-by-4.0",
  "access_right": "open",
  "version": "1.1.0",
  "publication_date": "2026-12-22",
  "creators": [
    {
      "name": "Román Martínez, José Alexis",
      "affiliation": "Platino Labs",
      "orcid": "0009-0001-9116-075X"
    }
  ],
  "keywords": [
    "Zarankiewicz",
    "K_{k,k}-free matrices",
    "block designs",
    "Paley designs",
    "symmetric designs",
    "projective planes",
    "bicliques",
    "SAT",
    "MILP",
    "CP-SAT",
    "exact computation",
    "combinatorics"
  ],
  "related_identifiers": [
    {
      "identifier": "https://github.com/alexisromtz-lab/costura-dag",
      "relation": "isSupplementTo",
      "resource_type": "software",
      "scheme": "url"
    }
  ],
  "notes": "Bundle de investigación de 227 archivos con manifiesto SHA-256 verificado. Código bajo GPL-3.0-or-later; nota, testigos, tablas y manifiesto bajo CC BY 4.0. Repositorio: https://github.com/alexisromtz-lab/costura-dag (tag v1.1.0)."
}
```
