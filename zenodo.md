# Zenodo — Salida 3 (`costura-dag` v1.2.0)

## Registro

- **Título:** Corte 24: cierre exacto de `Z_9` (`s=19`), test quirúrgico Paley 47 y bloques previos
- **Autor:** José Alexis Román Martínez (`Román Martínez, José Alexis`)
- **ORCID:** `0009-0001-9116-075X`
- **Correo:** `alexis_romtz@hotmail.com`
- **Afiliación:** Platino Labs
- **Tipo:** Preprint (nota) + Software/Dataset (código, testigos y manifiesto)
- **Versión:** v1.2.0
- **Idioma:** Español (`spa`)
- **Fecha:** 2026-12-22
- **Licencia del registro:** CC BY 4.0 (nota, testigos, tablas y manifiesto); el código/scripts/verificadores se distribuyen bajo **GPLv3 (GPL-3.0-or-later)**. Ver `LICENSES.md`.
- **DOI v1.0.0:** `10.5281/zenodo.25538056` (https://zenodo.org/records/25538056)
- **DOI v1.1.0:** `10.5281/zenodo.25544114` (https://zenodo.org/records/25544114)
- **DOI de concepto:** `10.5281/zenodo.25538055` (la versión v1.2.0 queda bajo este concepto)
- **Repositorio:** https://github.com/alexisromtz-lab/costura-dag (tag `v1.2.0`)

## Abstract

Actualización v1.2.0 del corte 24 de `costura_dag`.
(1) **`Z_9` (`s=20`): cierre exacto `s(Z_9)=19`.** Se fijan las 2 o 3 rectas 4-secantes de las distribuciones D (`n_4=2`, `[20,1,13,55,2]`) y E (`n_4=3`, `[20,0,16,52,3]`) y se parte por topología: D con `p=L_1∩L_2` en `S` o fuera; E concurrente con el punto común en `S` o fuera; E triángulo con `r=0..3` vértices en `S`. Con puntos canónicos `WLOG` y la identidad local `-r_0+r_2+2r_3+3r_4 = 10+9x_P`, los **8/8 subcasos son `INFEASIBLE`** en CP-SAT (máximo 37.62 s). `K_{19,19}` verificado; secuencia `q=2,3,4,5,7,8,9: 2,3,6,7,13,16,19`. La órbita de tamaño 13 del ciclo de Singer (subplano de Baer `PG(2,3)`) se descarta a mano.
(2) **Paley `2-(47,23,11)`: test quirúrgico de `g_t`.** En `t ∈ {1,10,11,12,22,23,24}`, MILP exacto (HiGHS, óptimos probados): `τ_t = 4,22,23,27,46,47,51`; `g_t = 1,1,0,2,1,0,1`. Coincide con la ley extrapolada de Paley 43: `g=0` en `{11,23}`, `g=1` en `{1,10,22,24}`, `g_{λ+1}=2`; además `τ_24=51=τ_1+47`.
(3) **Bloques previos:** `τ_box(K_13^6)=27` exacto; `Z_q` `q=2,3,4,5,7,8`: `2,3,6,7,13,16`; lema de Paley `g_λ=g_k=0`, `g_{k-1}=1`; Paley `2-(43,21,10)` completo (`max g_t=2`, optimalidad `t=4..7`).

## Métodos (resumen)

CP-SAT (OR-Tools 9.15) con variables por punto/recta, distribución exacta `w_{L,k}` y ecuaciones locales para `Z_9`; MILP entero con `scipy.optimize.milp`/HiGHS (`mip_rel_gap=0`) para Paley 47; verificación independiente con `corte_34c_verificacion.py` (solo stdlib); manifiesto SHA-256 de 233 entradas.

## Límites

- `Z_9`: cierre exacto `s(Z_9)=19`; el resultado depende de las reducciones de distribución D/E (enumeración exacta en `corte_34c`) y de la ruptura de simetría verificada.
- Paley 47: test quirúrgico de 7 valores de `t` (todos óptimos probados), no barrido completo; la ley de `g_t` no se prueba para todo `p≡3 (mod 4)`.
- Paley 43: barrido completo `t=1..21` y optimalidad `t=4..7`; `H33b` no se falsa ni se prueba para todo `t`.
- La refutación asintótica de `H32a` es la derivación del corte §33; el `k=6` se cierra por SAT exacto.
- `Z_8 = 16` usa la cota de doble conteo `n_i`; no depende del MILP.

## Keywords

Zarankiewicz; `K_{k,k}`-free matrices; block designs; Paley designs; symmetric designs; projective planes; bicliques; SAT; MILP; CP-SAT; exact computation; combinatorics.

## Ficheros para subir

- `costura_dag-v1.2.0.tar.gz` (archivo determinista del tag `v1.2.0`)
- `SHA256SUMS_PUBLICACION.txt`
- `README.md`, `LICENSES.md`, `LICENSE`, `LICENSE-CC-BY-4.0.txt`
- `zenodo.md`, `CITATION.cff`, `.zenodo.json`

## Metadatos JSON

Bloque listo para pegar/llamar a la API en `.zenodo.json` y al final de este archivo:

```json
{
  "title": "Corte 24: cierre exacto de Z_9 (s=19), test quirúrgico Paley 47 y bloques previos",
  "upload_type": "publication",
  "publication_type": "preprint",
  "description": "<p>Corte 24 de la línea <code>costura_dag</code>, versión 1.2.0: cierre exacto de <code>Z_9</code> y test quirúrgico de Paley 47.</p><p><strong>Z_9 (s=20): cierre exacto <code>s(Z_9)=19</code>.</strong> Se fijan las 2 o 3 rectas 4-secantes de las únicas distribuciones posibles (<code>D</code>: n_4=2, [20,1,13,55,2]; <code>E</code>: n_4=3, [20,0,16,52,3]) y se parte por topología: D con el punto de intersección en S o fuera; E concurrente con el punto común en S o fuera; E triángulo con r=0..3 vértices en S. Con puntos canónicos WLOG y la identidad local <code>-r_0+r_2+2r_3+3r_4 = 10+9x_P</code>, los 8/8 subcasos son <code>INFEASIBLE</code> en CP-SAT (máximo 37.62 s). <code>K_{19,19}</code> verificado; secuencia <code>q=2,3,4,5,7,8,9: 2,3,6,7,13,16,19</code>. La órbita de tamaño 13 del ciclo de Singer (subplano de Baer <code>PG(2,3)</code>) se descarta a mano.</p><p><strong>Paley 2-(47,23,11): test quirúrgico de g_t.</strong> En <code>t ∈ {1,10,11,12,22,23,24}</code>, MILP exacto (HiGHS, óptimos probados): <code>tau_t = 4,22,23,27,46,47,51</code>; <code>g_t = 1,1,0,2,1,0,1</code>. Coincide con la ley extrapolada de Paley 43: g=0 en {11,23}, g=1 en {1,10,22,24}, g_{lambda+1}=2; además <code>tau_24 = 51 = tau_1 + 47</code>.</p><p><strong>Bloques previos:</strong> Zarankiewicz diagonal <code>K_{2k+1}^k</code> hasta k=6 con <code>tau_box(K_13^6)=27</code> exacto; bicliques máximos de <code>Z_q</code> para q=2,3,4,5,7,8 (secuencia 2,3,6,7,13,16); lema de Paley <code>g_lambda=g_k=0</code>, <code>g_{k-1}=1</code>; Paley 2-(43,21,10) completo t=1..21 con <code>max g_t=2</code> y optimalidad t=4..7.</p><p>Licencia: nota, testigos, tablas y manifiesto bajo CC BY 4.0; código, scripts SAT/MILP/CP-SAT y verificadores bajo GPLv3 (GPL-3.0-or-later).</p>",
  "language": "spa",
  "license": "cc-by-4.0",
  "access_right": "open",
  "version": "1.2.0",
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
  "notes": "Bundle de investigación de 234 archivos (233 entradas en SHA256SUMS.txt) con manifiesto SHA-256 verificado. Código bajo GPL-3.0-or-later; nota, testigos, tablas y manifiesto bajo CC BY 4.0. Repositorio: https://github.com/alexisromtz-lab/costura-dag (tag v1.2.0). DOI de concepto: 10.5281/zenodo.25538055."
}
```
