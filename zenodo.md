# Zenodo — Salida 3 (`costura-dag` v1.0.0)

## Registro

- **Título:** Corte 23: cota exacta de Zarankiewicz para `k ≤ 6` y bicliques máximos en planos proyectivos `q ≤ 8`
- **Autor:** José Alexis Román Martínez (`Román Martínez, José Alexis`)
- **ORCID:** `0009-0001-9116-075X`
- **Correo:** `alexis_romtz@hotmail.com`
- **Afiliación:** Platino Labs
- **Tipo:** Preprint (nota) + Software/Dataset (código, testigos y manifiesto)
- **Versión:** v1.0.0
- **Idioma:** Español (`spa`)
- **Fecha:** 2026-12-22
- **Licencia del registro:** CC BY 4.0 (nota, testigos, tablas y manifiesto); el código/scripts/verificadores se distribuyen bajo **GPLv3 (GPL-3.0-or-later)**. Ver `LICENSES.md`.
- **DOI:** `10.5281/zenodo.25538056`
- **Registro Zenodo:** https://zenodo.org/records/25538056
- **Repositorio:** https://github.com/alexisromtz-lab/costura-dag (tag `v1.0.0`)

## Abstract

Cierre exacto de dos bloques de la línea `costura_dag` y frontera abierta declarada.
(1) **Zarankiewicz diagonal `K_{2k+1}^k` hasta `k=6`:** `τ_box(K_13^6) = 27` exacto (`z = 142`). La poda de perfiles de fila pasa de 2164 a 451 y luego a 32 casos; los 32 resultan UNSAT en SAT con ruptura lexicográfica (Glucose42), sin timeouts, y se exhibe un testigo `w=27` verificado. Esto refuta `H32a` dos veces: asintóticamente y ya en `k=6` (`3k+8 = 26`).
(2) **Bicliques máximos de `Z_q = J − A_{PG(2,q)}` para `q = 2,3,4,5,7,8`:** secuencia exacta `2,3,6,7,13,16`; `Z_8 = 16` se cierra con testigo `K_{16,16}` y la cota elemental de doble conteo `n_0 ≤ 49/3 = 16.333 < 17`; en `Z_9` Desarguesiano se excluye `s=21` por Ball–Blokhuis–Mazzocca.
(3) **Lema de Paley:** en todo diseño simétrico `2-(v,k,λ)` con `0<λ<k`, `g_λ = g_k = 0`, y en Paley `2-(2k+1,k,(k-1)/2)`, `g_{k-1} = 1`.
Trabajo abierto: `Z_9` con `19 ≤ s ≤ 20` (`K_{19,19}` verificado; `s=20` sin decidir), y Paley `2-(43,21,10)` con barrido parcial `t=1,11,12,17,18,19,22` (`τ_22 = τ_1 + 43`), sin cerrar aún el techo `max g_t = 2`.

## Métodos (resumen)

SAT codificado con variables por celda, cardinalidades exactas y ruptura de simetría lexicográfica fila/columna; MILP entero con `scipy.optimize.milp`/HiGHS para Paley 43 y `Z_9`; recocido simulado en C para cotas inferiores; verificación independiente de cada testigo; manifiesto SHA-256 de 184 archivos. Entorno: Python 3.9, `python-sat` (Glucose42), `scipy` 1.13, HiGHS; `anneal_k6.c` compilado localmente.

## Límites

- `Z_9`: `s=20` no se decide con el presupuesto usado; se reporta `19 ≤ s ≤ 20`, no un máximo.
- Paley 43: sólo barrido dirigido; `H33b` no se falsa ni se prueba.
- La refutación asintótica de `H32a` es la derivación del corte §33; el `k=6` se cierra por SAT exacto.
- `Z_8 = 16` usa la cota de doble conteo `n_i`; no depende del MILP.

## Keywords

Zarankiewicz; `K_{k,k}`-free matrices; block designs; Paley designs; symmetric designs; projective planes; bicliques; SAT; MILP; exact computation; combinatorics.

## Ficheros para subir

- `costura_dag-v1.0.0.tar.gz` (archivo determinista del tag `v1.0.0`)
- `SHA256SUMS_PUBLICACION.txt`
- `README.md`, `LICENSES.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`
- `zenodo.md`, `CITATION.cff`, `.zenodo.json`

## Metadatos JSON

Bloque listo para pegar/llamar a la API en `.zenodo.json` y al final de este archivo:

```json
{
  "title": "Corte 23: cota exacta de Zarankiewicz para k ≤ 6 y bicliques máximos en planos proyectivos q ≤ 8",
  "upload_type": "publication",
  "publication_type": "preprint",
  "description": "<p>Corte 23 de la línea <code>costura_dag</code>: dos bloques cerrados y verificables, con frontera abierta declarada.</p><p><strong>Zarankiewicz diagonal <code>K_{2k+1}^k</code> (k ≤ 6):</strong> <code>τ_box(K_13^6) = 27</code> exacto (<code>z = 142</code>). Poda de perfiles <code>2164 → 451 → 32</code>, <code>32/32 UNSAT</code> en Glucose42 con ruptura lexicográfica, sin timeouts, y testigo <code>w=27</code> verificado. Refuta <code>H32a</code> de forma asintótica y ya en <code>k=6</code>.</p><p><strong>Bicliques máximos de <code>Z_q = J − A<sub>PG(2,q)</sub></code> para q = 2,3,4,5,7,8:</strong> secuencia exacta <code>2,3,6,7,13,16</code>. <code>Z_8 = 16</code> por testigo <code>K_{16,16}</code> y doble conteo <code>n_0 ≤ 49/3 = 16.333 &lt; 17</code>; en <code>Z_9</code> Desarguesiano se excluye <code>s=21</code> por Ball–Blokhuis–Mazzocca.</p><p><strong>Lema de Paley:</strong> en todo diseño simétrico <code>2-(v,k,λ)</code> con <code>0&lt;λ&lt;k</code>, <code>g_λ = g_k = 0</code>, y en Paley <code>2-(2k+1,k,(k-1)/2)</code>, <code>g_{k-1} = 1</code>.</p><p><strong>Abierto:</strong> <code>Z_9</code> con <code>19 ≤ s ≤ 20</code> (<code>K_{19,19}</code> verificado; <code>s=20</code> sin decidir); Paley <code>2-(43,21,10)</code> con barrido parcial <code>t=1,11,12,17,18,19,22</code> y <code>τ_22 = τ_1 + 43</code>, sin cerrar <code>max g_t = 2</code>.</p><p>Licencia: nota, testigos, tablas y manifiesto bajo CC BY 4.0; código, scripts SAT/MILP y verificadores bajo GPLv3 (GPL-3.0-or-later).</p>",
  "language": "spa",
  "license": "cc-by-4.0",
  "access_right": "open",
  "version": "1.0.0",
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
  "notes": "Bundle de investigación de 184 archivos con manifiesto SHA-256 verificado. Código bajo GPL-3.0-or-later; nota, testigos, tablas y manifiesto bajo CC BY 4.0. Repositorio: https://github.com/alexisromtz-lab/costura-dag (tag v1.0.0)."
}
```
