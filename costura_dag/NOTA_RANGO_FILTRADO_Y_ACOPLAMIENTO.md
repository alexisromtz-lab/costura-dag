# Nota: rango de reparación bajo proyección y acoplamiento entre hechos

Extensión de `NOTA_PROYECCION_Y_REPARACION.md` (Teoremas A y B). No modifica
recibos congelados ni abre `costura-dag/2`.

**Convención de símbolos:** en la nota madre el rango de reparación se llama
`m(S)`. Aquí se renombra `r_G(S) := m(S)` (SCC fuente no marcadas) para no
colisionar con `m_S = N − Σ(|C|−1)` de `fase-py`, que es el número **total**
de SCCs. Son invariantes distintos, aunque ambos son no crecientes al añadir
aristas o colapsar nodos.

## 1. Teorema C — monotonía del rango de reparación

Sea `G=(V,E)`, soporte `S⊆V`, fuentes `Aut_G⊆V`, y `q:V(G)→V(H)` un
homomorfismo de aristas que preserva fuentes:
`(u,v)∈E∩(S×S) ⇒ (q(u),q(v))∈E'` y `q(Aut_G∩S)⊆Aut_H`. Sea `S'=q(S)`.
Con semántica-∃ (una SCC está autorizada si contiene al menos un nodo de
`Aut`), entonces

```
r_H(S') = # SCC fuente no autorizadas de H[S']  ≤  r_G(S).
```

Prueba constructiva (5 pasos):

1. Sea `C'` una SCC fuente no autorizada de `H[S']` y elige `y∈C'`. Existe
   `x∈S` con `q(x)=y`.
2. En el DAG finito de SCC de `G[S]`, remonta desde `SCC(x)` hasta una SCC
   fuente `C` con un camino dirigido `z ↝ x` (`z∈C`).
3. Por preservación de aristas y `S'=q(S)`, el camino `q(z) ↝ q(x)=y` vive en
   `H[S']`; como `C'` es fuente, todo el camino y (por conectividad fuerte)
   todo `q(C)` caen dentro de `C'`.
4. `C` no puede estar autorizada: si `a∈C∩Aut_G`, entonces `q(a)∈C'∩Aut_H`,
   contradicción.
5. Como distintas `C'_1≠C'_2` son disjuntas y una SCC de `G` se contrae a una
   única SCC de `H`, la asignación `C'↦C` es inyectiva. Luego
   `r_H(q(S)) ≤ r_G(S)`. ∎

**Condición indispensable (semántica-∀):** si “autorizada” significara que
*todos* los nodos de la SCC están en `Aut`, el Teorema C es falso. Contraejemplo
mínimo: `G` con `a→b`, `Aut_G={a}` (`r_G=0`); `H` añade `b→a`, `q=id`,
`Aut_H={a}`. Bajo ∀, `{a,b}` es SCC fuente no autorizada y `r_H=1>0`. La
semántica-∃ es la consistente con `H_REPARACION_ACOPLADA`.

### Corolario 1 — foliación exacta del defecto

En una torre `G0→G1→…→Gr` que preserva aristas y fuentes,

```
r_0 ≥ r_1 ≥ … ≥ r_r ≥ 0,      r_0 − r_r = Σ_i (r_i − r_{i+1}).
```

Cada caída `δ_i = r_i − r_{i+1}` es un número exacto de grados de libertad de
defecto que la i-ésima proyección oculta; el colapso total es telescópico.

### Corolario 2 — mecanismos de la caída y multiplicidad

La caída `r_G(S) − r_H(q(S))` se contabiliza por tres mecanismos de pérdida
de visibilidad:

- (a) absorción en una `C'` con marca nueva `Aut_H \ q(Aut_G)`;
- (b) fusión de ≥2 SCC fuente en una misma `C'`;
- (c) enmascaramiento causal: una arista extra deja a `q(C)` aguas abajo de
  otra SCC.

No hace falta que la fibra mezcle autorizados y no autorizados: si `q` funde
dos SCC fuente no marcadas en una sola, `r` baja de 2 a 1. El resumen no solo
puede esconder un `LAVADO`; también puede subcontar **cuántos orígenes
independientes faltan declarar**. `r_G − r_H` es la magnitud exacta de esa
pérdida.

Lectura para atlas: `r` se comporta como un **rango** (no como `β₁`): monótono
bajo proyecciones y aditivo por tramos en torres. Es la ley de transporte
cuantitativa que faltaba entre Teorema A (cualitativa) y Teorema B (valor en
la carta original).

Falsador: una proyección que preserve aristas y fuentes con `r_H(q(S)) > r_G(S)`.

## 2. Hipótesis `H_REPARACION_ACOPLADA` — acoplamiento por nodo

El Teorema B cuenta reparaciones **por hecho** (`r_f` para cada `f`). En el
modelo actual la autorización es un par `(nodo, hecho)`, así que el costo es
`Σ_f r_f`. En una traza real un paso/nodo emite varios hechos a la vez: si
declarar un nodo `v` como origen autoriza todos los hechos que emite, el costo
mínimo es el **transversal mínimo ponderado** del hipergrafo de defectos

```
D_f = { SCC fuente no autorizadas de G[S_f] }  (subconjuntos de V)
R ⊆ V,  R ∩ C ≠ ∅ para todo f y todo C∈D_f
τ_c = min_{R} Σ_{v∈R} c_v.
```

Autorizar un nodo `v` solo añade `v` a las fuentes (`Aut_f`) de los hechos
que emite: **no cambia `E` ni `S_f`**, de modo que las hiperaristas son
exactamente los conjuntos de vértices de cada SCC fuente no autorizada
`C_{f,j}`. El caso no ponderado es `c_v=1`.

Se cumple `τ_c ≤ Σ_f r_f`; la diferencia es el ahorro por acoplamiento.
Ejemplo mínimo: un nodo raíz con dos hechos no autorizados tiene
`r_{f1}=r_{f2}=1` (suma 2) pero `τ_c=1` (una declaración de nodo cubre ambos).

Propiedades de cobertura:

- Es un problema de set cover / hitting set. `greedy` (elegir el paso presente
  en más SCCs) no es exacto: es aproximación en el caso general.
- La relajación lineal da el dual de empaquetamiento fraccionario y sirve como
  **cota inferior certificada** `τ_LP ≤ τ`; no es igualdad garantizada cuando
  la matriz de incidencia tiene ciclos impares. Ejemplo triángulo:
  `τ_LP = 3/2` mientras `τ = 2`.
- La matriz de incidencia es integral cuando es balanceada (sin submatriz de
  ciclo impar); en trazas reales rara vez se puede suponer.
- Es la misma geometría de cobertura mínima que `cifrado` (Sonda 3) y que los
  *strong articulation points* / *hubs* de `fase-py`.
- El producto `∏|C|` del Teorema B solo cuenta reparaciones mínimas por hecho;
  con acoplamiento hay que contar transversales mínimos del hipergrafo.
- En mercado no se debe vender `Σ_f r_f` como “número de declaraciones” si el
  cliente autoriza pasos enteros: la cifra correcta es `τ_c`; reportar ambas
  separa “faltan orígenes” de “faltan pasos”.

Falsador: un caso real donde una declaración de nodo cubra hechos de defectos
distintos sin cubrir su SCC fuente (obligaría a declarar el alcance por hecho,
no por nodo).

## 3. Conexión con `fase-py` y colisión de símbolos

La filtración de fases de `fase-py` (`import → runtime → all`) es Teorema C con
`q=id_V` y `H` un supergrafo que añade aristas (`deferred`, `type`); colapsar
módulos a paquetes (`pkg/src`) es un homomorfismo cociente. Por Teorema C (en
su semántica-∃) y por la monotonía elemental del número total de SCCs:

```
r_all ≤ r_runtime ≤ r_import        (añadir aristas, mismo S/Aut)
m_all ≤ m_runtime ≤ m_import        (total de SCCs de fase-py)
```

y colapsar nodos solo puede bajar o igualar ambos rangos. **No son el mismo
símbolo ni el mismo invariante**: `r_G(S)` es “SCC fuente no autorizadas”
(Teorema B/C de `costura-dag`), mientras `m_S` de `fase-py` es el total de
SCCs `N − Σ(|C|−1)`. Mantener la notación `r` para el primero y `m_S` para el
segundo evita mezclar notas.

## 4. Álgebra de productos: duplicar/acoplar sistemas

Para un factor `i`, sea `G_i[S_i]` con fuentes `Aut_i` y:

```
s_i = # SCC fuente de G_i[S_i]
r_i = # SCC fuente no autorizadas
m_i = s_i − r_i = # SCC fuente autorizadas
```

El producto cartesiano `G_1 □ G_2` tiene `V=V_1×V_2`, aristas que mueven una
sola coordenada, soporte `S=S_1×S_2`; sus SCC son exactamente `C_1×C_2` y sus
fuentes son los pares de SCC fuente, con `s_□ = s_1 s_2`.

Contratos de autorización bajo semántica-∃:

- **OR**: `Aut_□ = (Aut_1×S_2) ∪ (S_1×Aut_2)`. Una SCC fuente `C_1×C_2`
  queda autorizada si `C_1` o `C_2` lo está; luego
  `r_□ = r_1 r_2`, `m_□ = s_1 s_2 − r_1 r_2`.
- **AND**: `Aut_□ = Aut_1×Aut_2`. Queda autorizada solo si ambas lo están;
  luego `m_□ = m_1 m_2`, `r_□ = s_1 s_2 − m_1 m_2 = s_1 s_2 − (s_1−r_1)(s_2−r_2)`.

Las dos fórmulas son duales: OR multiplica la coordenada “no autorizada”
(`r`), AND multiplica la coordenada “autorizada” (`m`). Para `k` factores:
OR `r_□ = ∏ r_i`; AND `r_□ = ∏ s_i − ∏ m_i`.

**Corrección importante sobre proyectar a un factor:**

- Bajo **AND**, la proyección `q_i: G_1□G_2 → G_i` preserva fuentes
  (`q_i(Aut_1×Aut_2) ⊆ Aut_i`), y Teorema C da `r_i ≤ r_□`.
- Bajo **OR**, `q_i(Aut_OR) = S_i` si `Aut_{otro}∩S_{otro} ≠ ∅`; la proyección
  **no** preserva fuentes, Teorema C no aplica y `r_i ≤ r_□` puede fallar.
  Contraejemplo mínimo: `G_1` un nodo sin `Aut` (`r_1=1,s_1=1`), `G_2` un nodo
  con `Aut` (`r_2=0,s_2=1`). OR da `r_□=0 < r_1=1`; AND da `r_□=1`. Si ambos
  `r_i≥1`, OR sí cumple `r_1,r_2 ≤ r_□`.

**Ciclos: dos productos distintos de los mismos ciclos dirigidos.**

- `□` cartesiano: `C_p □ C_q` es fuertemente conexo (para `p,q≥2`) ⇒ una sola
  SCC fuente; con ambos sin marcar `r_□=1`. No multiplica defectos.
- `×` sincrónico (categórico): vértices `Z_p×Z_q`, aristas
  `(i,j)→(i+1,j+1)`. Las órbitas son `gcd(p,q)` ciclos disjuntos de longitud
  `lcm(p,q)`; con ambos ciclos sin marca, cada órbita es SCC fuente no
  autorizada: `r_× = gcd(p,q)`. Para `p=q=3`: un defecto se vuelve 3.

## 5. Nervio simplicial de `H_REPARACION_ACOPLADA` y familia proyectiva

El hipergrafo de defectos `H=(V,{C_{f,j}})` tiene nervio `N(H)`:
vértices = SCC fuente no autorizadas `C_{f,j}`; un conjunto de `k+1`
hiperaristas es un `k`-símplice si comparten al menos un paso/nodo `v∈V`.

- Tres SCCs sin paso común pero con cada par compartiendo un paso distinto dan
  un **1-ciclo hueco** (frontera de 2-símplice sin rellenar), con `τ=2` y
  `τ_LP=3/2` (matriz de incidencia no balanceada).
- Si un solo paso `v` está en las tres, se rellena la cara 2D y `τ` colapsa a 1.

**Familia de planos proyectivos `PG(2,q)`** (puntos `V`, líneas `L`):
`|V|=|L|=q²+q+1`, `|L|=q+1`, cada par de líneas se corta en 1 punto y cada
punto está en `q+1` líneas. Como hipergrafo de líneas:

```
ν = 1              (dos líneas nunca son disjuntas)
τ = q+1            (una línea corta todas)
τ_LP = ν_LP = |V|/(q+1) = (q²+q+1)/(q+1) = q + 1/(q+1)
brecha τ/τ_LP = (q+1)²/(q²+q+1)
```

- `q=2` (Fano): `τ=3`, `ν=1`, `τ_LP=ν_LP=7/3`, brecha `9/7`.
- `q=3`: `τ=4`, `ν=1`, `τ_LP=13/4`, brecha `16/13`.
- triángulo de pares (caso formal `q=1`): `τ=2`, `τ_LP=3/2`, brecha `4/3`.
- La brecha tiende a 1 al crecer `q`.

Realización abstracta: `G` completo bidireccional sobre los puntos; un hecho
`f_L` por línea, presente solo en sus puntos; `S_{f_L}=L`; `Aut=∅`. Entonces
`G[S_{f_L}]` es una SCC fuente no autorizada igual a `L`. Es un witness formal
del modelo, no una traza natural de CI.

Cruce entre pestañas (hipótesis, sin recibo en este hilo): `PG(2,2)` es
`F₂³\{0}` con puntos/rectas proyectivas; comparar con `M₃ mod 2^e` y el pool
`n=3,q=2` de `cifrado`, pendiente de los recibos de esas pestañas.

## 6. Hipótesis de síntesis (`H_PRODUCTO_NERVIO`) y decisión

Hipótesis de trabajo: `r_G` se comporta como una valoración de sistemas en
dos contratos duales (OR multiplica no-autorizados; AND multiplica
autorizados), el producto sincrónico de ciclos revela torsión periódica
(`gcd`), y el nervio del hipergrafo de cobertura controla la brecha LP
(familia `PG(2,q)`). Duplicar/proyectar separa invariantes de borde (`r,s`)
de invariantes de fibra (caída `r_G−r_H`, brecha `τ/τ_LP`, número de órbitas
sincrónicas).

Falsadores a la espera de traza real: contrato de autorización que no sea
OR/AND puro; traza de CI donde la proyección no sea homomorfismo; hipergrafo
real con mismo nervio y distinta brecha (el nervio no bastaría para predecirla).

Decisión: no correr más fuzzing ni abrir repos; congelar `costura-dag/2`
hasta traza real de CI y `RESPONDIO > 0`. No modificar `TANDA_2`,
`SHOW_HN_FASE_PY.md` ni `alexisromtz-lab` (ediciones concurrentes). El frente
comercial queda en espera del corte de `v0.4.0` o de la reescritura de
`B2B-07/08`; los 7 correos restantes se desbloquean con la línea
`--ciego --escalera` en `FROM-01/07/08/09`.

## 7. Proyecciones abiertas: de `r_G` a dimensiones superiores

Hipótesis abiertas, no teoremas; sin sondas sintéticas ni cambios en repos.

### 7.1 Control estructural y redes multicapa

A nivel de alcanzabilidad pura, `r_G(S)` es el número mínimo de entradas
externas nuevas para alcanzar todo `S` (una por SCC fuente no autorizada).
En controlabilidad estructural de dinámicas lineales el mínimo de *driver
nodes* es `n − ν(G)` (`ν` = matching máximo) y `r_G` es una cota inferior
natural por componentes fuente; no son idénticos, pero comparten la pregunta
por SCC fuente y por acoplamiento de entradas.

Al pasar a una capa por hecho `f` (`G[S_f]`, entradas `Aut_f`) acopladas por
nodos compartidos se obtiene una **red multicapa**: una actuación física `v`
cubre varias capas. Conjetura `H_CONTROL_MULTICAPA`: `τ_c` es el mínimo de
actuaciones compartidas y la dualidad LP/empaquetamiento es el análogo de
min-cut/max-flow cuando se pasa de grafo simple a hipergrafo multicapa; la
brecha `τ/τ_LP` mide la falla de un teorema min-max integral. Falsador: una
traza real donde una actuación no se corresponda con añadir `v` a `Aut_f`.

### 7.2 De Fano a códigos y geometrías proyectivas

La incidencia de Fano (7 puntos, 7 líneas de 3) es la matriz de paridad del
código Hamming `[7,4,3]` (columnas = `F₂³\{0}`); las líneas son las palabras
de peso 3 y la misma geometría aparece en el código cuántico Steane
`[[7,1,3]]`. `PG(2,q)` generaliza a geometrías de Hamming proyectivas de
longitud `q²+q+1`.

Hipótesis `H_FANO_MINOR`: la brecha LP de un hipergrafo de cobertura se
certifica localmente por un submodelo de tipo Fano / ciclo impar; buscar
Fano-menores o submatrices no balanceadas en la matriz de incidencia real
daría un certificado de no-integralidad sin resolver el `τ` NP-difícil.
Extensión natural: sistemas de Steiner `S(t,k,v)` y matroides (Fano es el
matroide no regular mínimo) como familias de obstrucciones de dimensión `t`.

### 7.3 Complejo de incidencia, nervio y pegamento local-global

Además del nervio 1D, el par (hechos, nodos) define el complejo de Dowker;
las intersecciones de `k` hiperaristas son `(k−1)`-células. El pegado de
reparaciones locales puede fallar en solapamientos triples: un 1-cociclo no
exacto sería una obstrucción de dimensión 2 que el LP escalar no ve.

Hipótesis `H_PEGAMENTO`: la brecha `τ/τ_LP` se descompone en obstrucciones de
grado 1 (ciclos huecos) y de grado ≥2 (Fano/Steiner); si la descomposición es
natural, el siguiente invariante de `costura_dag` es un par
`(τ, clase de obstrucción)` y no solo `τ`. Falsador: dos hipergrafos con el
mismo nervio y distinta brecha (el nervio no basta para predecirla).

### 7.4 Tensor de trazas: hecho × nodo × tiempo

Cuando llegue una traza real de CI, el dato no será una matriz `A`
(hechos×nodos) sino un tensor `A_{f,v,t}` (secuencia de matrices). Definir
`r_G(t)`, `τ_c(t)`, `τ_LP(t)`, `Δ_t=r_G(t+1)−r_G(t)` y
`Δτ=τ(t+1)−τ(t)`.

Conjetura `H_TRAZA`: en una traza real, `r_G(t)` y `τ_c(t)` son no crecientes
bajo autorizaciones acumuladas, y `Δ_t` se explica por los tres mecanismos
del Corolario 2; una caída de `r_G` sin caída de `τ_LP` indica enmascaramiento
(no reparación real). Es la prueba que falta para abrir `costura-dag/2`.

### 7.5 Acoplamiento por interfaz (fiber product / Mayer–Vietoris)

Si dos pipelines comparten una interfaz `B` (librería, módulo, paso), el
sistema acoplado es un pushout/fiber product `G_1 ∪_B G_2`. Conjetura
`H_MV`: existe una desigualdad de tipo Mayer–Vietoris
`r(G_1∪_B G_2) ≥ r_1 + r_2 − s(B)` (o su dual AND) que mide cuánto borra la
interfaz. Falsador: un acoplamiento por `B` que cree más fuentes
independientes que la suma sin `B` (análogo de producto sincrónico de ciclos
a nivel de interfaz).

## 8. Producto de caja de `H_REPARACION_ACOPLADA`: puente nuevo

Bajo el contrato OR, las SCC fuente no autorizadas de `G₁ □ G₂` son los
productos `C₁ × C₂` de SCC fuente no autorizadas de `G₁` y `G₂`. Luego
`H_REPARACION_ACOPLADA(G₁ □ G₂)` es el **producto de caja** `H₁ ⊠ H₂`:
vértices `V₁×V₂`, hiperaristas `A×B` con `A∈E₁, B∈E₂`.

**Proposición (multiplicatividad del LP).** Para hipergrafos finitos,
`τ_LP(H₁ ⊠ H₂) = τ_LP(H₁) τ_LP(H₂)`.

Prueba: el producto de soluciones primales `x(u,v)=x₁(u)x₂(v)` da `≤`; el
producto de duales `y(A,B)=y₁(A)y₂(B)` da `≥`, porque
`Σ_{A∋u,B∋v} y₁(A)y₂(B) = (Σ_{A∋u} y₁(A))(Σ_{B∋v} y₂(B)) ≤ 1`. []

**Corolario.** `τ(H₁ ⊠ H₂) ≤ τ₁τ₂` (producto de transversales). La brecha
`g=τ/τ_LP` cumple `g(H₁ ⊠ H₂) ≤ g₁g₂`; puede comprimirse. Ejemplo: `H` con
aristas de `K₃` tiene `τ=2`, `τ_LP=3/2`, `g=4/3`. En `H⊠H`, `τ_LP=9/4`;
la diagonal `{(i,i)}` es transversal de tamaño 3 y `ceil(9/4)=3`, así
`τ=3`, `g=4/3 < (4/3)²=16/9`: la reparación conjunta no es rectangular y
comprime la brecha aunque el LP se multiplique.

**Conexión externa.** Atravesar todos los rectángulos `A×B` es *piercing*
de rectángulos combinatorios / matrices 0-1. Si `E₁` son todos los
`k`-subconjuntos y `E₂` todos los `l`-subconjuntos, evitar un `k×l` sin
unos en `R` equivale a que los ceros formen un grafo bipartito sin `K_{k,l}`:
es el problema extremal de Zarankiewicz/Turán bipartito. También emparenta
con complejidad por rectángulos y diseños. Si `E₁,E₂` son líneas de un plano
proyectivo (dos líneas siempre se cortan), la diagonal `{(p,p)}` atraviesa
todo `A×B`; `PG(2,q)` da diseños de intersección.

**Hipótesis `H_PRODUCTO_BOX`:**
1. En acoplamientos reales con contrato OR, el LP del producto de caja es
   cota inferior exacta y multiplicativa de `τ` conjunta.
2. Cuando existe una transversal no rectangular (diagonal, permutación,
   diseño de intersección) de tamaño `< τ₁τ₂`, la reparación conjunta no se
   separa en reparaciones individuales y la brecha se comprime.
3. La igualdad `g(H₁⊠H₂)=g₁g₂` ocurre exactamente cuando
   `τ(H₁⊠H₂)=τ₁τ₂`, es decir, cuando ningún transversal no rectangular
   pequeño atraviesa todos los rectángulos.

Falsador: un producto real donde `τ(H₁⊠H₂)=τ₁τ₂` pese a existir una relación
diagonal candidata de tamaño menor, o una traza donde la reparación acoplada
no admita la lectura de producto de caja.

Pendiente (sin sondas sintéticas por la congelación): caracterizar la
igualdad del punto 3, estudiar `C₅⊠C₅` y `Fano⊠Fano` en papel, y cuando
llegue la traza real construir `H₁,H₂` y contrastar la predicción.

## 9. Producto de caja: las tres verificaciones (sonda exacta, 2026-12-18)

Sonda: `sonda_producto_caja.py` y `contrastes.py`, evidencia en
`EVIDENCIA_PRODUCTO_CAJA.json` (mismo directorio). `τ_LP` por certificado
primal/dual en `Fraction` (motor: aritmética exacta, no el solver); `τ` por
backtracking con cotas y testigo, cruzado con ILP (HiGHS). Nada toca repos.

| `H` | `τ` | `τ_LP` | `g` | `τ(H⊠H)` | `τ_LP` | `g_box` | `τ₁τ₂` | `g₁g₂` |
|---|---|---|---|---|---|---|---|---|
| `C₃` | 2 | 3/2 | 4/3 | 3 | 9/4 | 4/3 | 4 | 16/9 |
| `C₅` | 3 | 5/2 | 6/5 | **8** | 25/4 | 32/25 | 9 | 36/25 |
| `F₇` | 3 | 7/3 | 9/7 | **7** | 49/9 | 9/7 | 9 | 81/49 |
| `K₄` | 3 | 2 | 3/2 | 7 | 4 | 7/4 | 9 | 9/4 |

`τ_LP(H₁⊠H₂) = τ_LP(H₁)τ_LP(H₂)` se cumple en todos los casos, con
certificado uniforme exacto (en F₇⊠F₇: `x=1/9` sobre 49 vértices y `y=1/9`
sobre 49 rectángulos, ambos valor `49/9`; en C₅⊠C₅: `x=y=1/4`, valor `25/4`).

### 9.1 Lema de la diagonal (familias que se cortan)

**Lema.** Si `A ∩ B ≠ ∅` para todo `A∈E₁, B∈E₂`, entonces
`Δ = {(v,v) : v ∈ V₁∩V₂}` es transversal de `H₁⊠H₂`. En particular, si `H`
es intersecante, `τ(H⊠H) ≤ |V(H)|`.

Prueba: para `(A,B)` existe `v ∈ A∩B`, luego `(v,v) ∈ A×B`. []

F₇ = PG(2,2) es intersecante (dos líneas se cortan en exactamente un punto),
así que `Δ` de tamaño 7 ya da `τ(F₇⊠F₇) ≤ 7`; 9.2 muestra que es óptima.

### 9.2 F₇⊠F₇: `τ = 7`, no 6 (y los óptimos son las proyectividades)

Criterio exacto: `S ⊆ V₁×V₂` es transversal de `H₁⊠H₂` syss para cada
`A∈E₁`, la fibra `T_A(S) = {b : (a,b)∈S, a∈A}` es transversal de `H₂`
(si `M∈E₂` es disjunta de `T_A`, el rectángulo `A×M` queda sin cubrir).

En F₇, si `S` es transversal cada `T_L` es transversal de F₇, luego
`|T_L| ≥ τ(F₇) = 3`. Sumando sobre las 7 líneas y contando por punto (cada
punto está en 3 líneas, `n_a = #{b : (a,b)∈S}`):

    21 = 7·3 ≤ Σ_L |T_L| ≤ Σ_L Σ_{a∈L} n_a = Σ_a 3 n_a = 3|S|,

de donde `|S| ≥ 7`; con 9.1, **`τ(F₇⊠F₇) = 7`**. El conteo `⌈49/9⌉ = 6` no
se alcanza: no existe transversal de tamaño 6 (búsqueda exhaustiva,
`cota_6_existe = False`; ILP coincide).

Igualdad: con `|S|=7` todas las desigualdades son ajustadas, luego `n_a=1`
para todo `a` (`S` es gráfica de una permutación `π`) y cada `π(L)` es un
transversal de tamaño 3, es decir, una línea. Los óptimos son exactamente
las gráficas de `π ∈ Aut(F₇) = PGL(3,2)`, y hay **168**. Enumeración
exhaustiva: 168 transversales mínimos, 168 permutaciones, 168 que llevan
líneas a líneas, 168 con `|T_L|=3`; `|PGL(3,2)| = 168`.

Números: `τ₁τ₂ = 9`, `g_box = 9/7`, `g₁g₂ = 81/49`. La brecha del producto
es **exactamente la de un factor** (`g_box = g(F₇)`): toda la compresión
(`9 → 7`, factor `9/7`) viene del diseño de incidencia, no del LP.

### 9.3 C₅⊠C₅: `τ = 8` (no 7)

Mismo criterio. Si `S` es transversal, cada `T_A` (con `A` arista de `C₅`)
debe ser una cubierta de vértices de `C₅`, luego `|T_A| ≥ 3`. Con `n_a`
pares por vértice y cada vértice en 2 aristas:

    15 = 5·3 ≤ Σ_A |T_A| ≤ Σ_A Σ_{a∈A} n_a = 2|S|  ⇒  |S| ≥ 15/2 ⇒ |S| ≥ 8.

Testigo de tamaño 8, verificado contra los 25 rectángulos:

    {(0,0),(0,1),(1,0),(1,3),(2,2),(3,1),(3,4),(4,3)}

Así `τ(C₅⊠C₅) = 8` (el conteo `⌈25/4⌉ = 7` y la cota por grado 4 no eran
ajustados), `g = 32/25 = 1.28 < 36/25 = 1.44`. Backtracking e ILP coinciden.

### 9.4 Lado positivo: dónde sí hay igualdad `τ = τ₁τ₂`

**Teorema (emparejamiento).** Si `H₁` es un emparejamiento con `m` aristas
disjuntas, `τ(H₁⊠H₂) = m·τ(H₂) = τ₁τ₂` para todo `H₂`.

Prueba: los bloques `A_i × V₂` tienen soportes disjuntos y cada uno exige
`τ(H₂)` puntos. [] Como `τ_LP` también multiplica, `g = g₂ = g₁g₂` (aquí
`g₁=1`). Verificado: `matching2 × F₇ = 6`, `matching2 × C₃ = 4`,
`matching2 × matching3 = 6`; también `estrella4 × C₅ = 3`.

**Igualdad con ambas brechas `> 1`** (no hace falta `g₁=1`):

    H₁ = C₃                    τ=2  τ_LP=3/2  g=4/3
    H₂ = {03, 13, 23, 012}     τ=2  τ_LP=5/3  g=6/5
    τ(H₁⊠H₂) = 4 = τ₁τ₂   y   g_box = 8/5 = g₁g₂.

El óptimo **no es rectangular**: `{(0,0),(0,1),(1,2),(2,3)}` cubre los 12
rectángulos. Barrido exhaustivo sobre clases de hipergrafos con ≤4 vértices
con `g>1` en ambos factores: 1485 pares, **404 igualdades** y **0
violaciones** de `g_box ≤ g₁g₂`.

### 9.5 Qué se corrige en la hipótesis

1. El punto 3 es tautológico tal como está: como `τ_LP` multiplica exacto,
   `g_box = g₁g₂ ⇔ τ_box = τ₁τ₂`. Falta la condición combinatoria; el
   criterio por fibras `T_A` de 9.2/9.3 es el candidato natural.
2. "Transversal no rectangular `⇒` compresión" es **falso**: en 9.4 el
   óptimo es no rectangular y `τ = τ₁τ₂`. Lo que comprime es un diseño
   cruzado (diagonal/proyectividad) con tamaño *estrictamente* menor que
   `τ₁τ₂`: F₇ `7 < 9`, C₅ `8 < 9`, K₄ `7 < 9`, C₃ `3 < 4`.
3. La lectura operativa se sostiene y se afina: la reparación conjunta
   óptima es una **coordinación por fibra** (una transversal de `H₂` por
   cada `A∈E₁`), no dos reparaciones independientes. En F₇ esa coordinación
   es una proyectividad (168 opciones), no solo el emparejamiento `(i,i)`.

## 10. Cota por fibras: teorema, defecto de realizabilidad y planos proyectivos

Sondas: `sonda_cota_hibrida.py` (bases, `K₄`, `PG(2,q)`, barrido de pares),
`contrastes2.py` (agotamiento de subconjuntos y pares grandes),
`prueba_azar.py` (240 pares al azar con factores de 5 vértices),
`cruce_168.py`. Todo en este directorio, sin tocar repos.

### 10.1 Criterio exacto y teorema por fibras

Para `S ⊆ V₁×V₂` y `A ∈ E₁`, sea la fibra `T_A(S) = {b : ∃a∈A, (a,b)∈S}`.

**Lema (criterio).** `S` es transversal de `H₁⊠H₂` syss `T_A(S)` es
transversal de `H₂` para todo `A ∈ E₁`.

Prueba: `A×B` queda sin cubrir syss `T_A(S) ∩ B = ∅`. []

**Teorema.** `τ(H₁⊠H₂) ≥ max( τ_{τ₂}(H₁), τ_{τ₁}(H₂) )`, donde
`τ_t(H) = min{ Σ n_a : n ∈ Z≥0^V , Σ_{a∈A} n_a ≥ t para todo A ∈ E }`
es el **número de transversal t-múltiple** (`t`-fold covering number).

Prueba: con `n_a = #{b : (a,b) ∈ S}` se tiene `Σ n_a = |S|` y, por el lema,
`Σ_{a∈A} n_a ≥ |T_A| ≥ τ₂`; luego `n` es factible y `|S| ≥ τ_{τ₂}(H₁)`.
Simétrico. []

**Corolario 1 (cota híbrida).** La relajación LP de `τ_t` tiene dual
`max{ t Σ y_A : Σ_{A∋a} y_A ≤ 1 } = t·τ_LP(H)`, así que

    τ_box ≥ max( ⌈τ_LP₁·τ₂⌉, ⌈τ₁·τ_LP₂⌉ ) ≥ ⌈τ_LP₁·τ_LP₂⌉.

**Corolario 2 (sándwich de la brecha).**

    max(g₁, g₂) ≤ g_box ≤ g₁·g₂,   y   τ₁τ₂/τ_box = g₁g₂/g_box ≤ min(g₁,g₂).

Ambos extremos se alcanzan: `PG(2,q)` da `g_box = g₁ = g₂` (10.3) y los
emparejamientos dan `g_box = g₁g₂` (9.4). Es decir: **el producto de caja
nunca comprime la brecha por debajo del peor factor, y nunca comprime más
que el mejor**.

**Descomposición de la compresión.** Con `τ_t := max(τ_{τ₂}(H₁), τ_{τ₁}(H₂))`:

    τ₁τ₂ − τ_box = (τ₁τ₂ − τ_t) − D ,   D := τ_box − τ_t ≥ 0.

Hay compresión syss `D < τ₁τ₂ − τ_t`: el defecto `D` mide la **realizabilidad**
(que las fibras sean conjuntos transversales de `H₂` y no solo contar).
Los datos de 10.4 muestran que `D` no está acotado por 1.

**Lema de la gráfica** (generaliza 9.1): si `f: V₁→V₂` cumple que `f(A)` es
transversal de `H₂` para todo `A∈E₁`, entonces `graph(f)` es transversal de
`H₁⊠H₂` y `τ_box ≤ |V₁|`. La diagonal es el caso `f = id` con familias que
se cortan; los óptimos de `PG(2,q)⊠PG(2,q)` son exactamente estas gráficas.

### 10.2 `PG(2,q)`: teorema completo (no es hipótesis)

Sea `n = q²+q+1`. Para **todo** `q` primo potencia:

    τ(PG(2,q)⊠PG(2,q)) = n,

y los transversales mínimos son exactamente las gráficas de las colineaciones
`PΓL(3,q)`, en número `|PΓL(3,q)|`. Prueba en cuatro pasos:

1. `τ(PG) = q+1`: una línea es transversal; si `|T| ≤ q` y `p ∉ T`, cada
   punto de `T` está en una sola de las `q+1` rectas por `p`, así que a lo
   sumo `q` de ellas cortan a `T` y alguna es disjunta. Certificados exactos:
   `x = y = 1/(q+1)`, `τ_LP = n/(q+1)`.
2. `τ_{(q+1)}(PG) = n`: `n ≡ 1` es factible y `τ_t ≥ t·τ_LP = n` (10.1).
3. Por 10.1 y el lema diagonal: `n ≤ τ_box ≤ |V| = n`. (Sin búsqueda.)
4. Clasificación: la igualdad obliga a `|T_L| = q+1` para toda línea y a
   `|T_L| = Σ_{a∈L} n_a`. Como `A·Aᵀ = qI + J` es definida positiva, la
   matriz de incidencia es invertible y `n ≡ 1`: `S` es gráfica de una
   permutación `π`. Un conjunto de `q+1` puntos que corta todas las líneas es
   una línea (si fuera un arco: `C(q+1,2)` secantes y `q+1` tangentes, o sea
   `(q+1)(q+2)/2 < q²+q+1` líneas cortadas; si contiene una línea, ya es
   ella). Luego `π(L)` es línea para toda `L`: `π` es colineación. []

Conteos: `q=2`: `168` (verificado por agotamiento en 9.2, coincide con
`|PGL(3,2)|`); `q=3`: `|PΓL(3,3)| = 5616`; `q=4`: `40320`. Compresión:
`(q+1)² − n = q` (F₇: `9−7 = 2`); brecha: `g_box = (q+1)²/n = g₁ = g₂`.
La familia interpola `C₃` (`q=1` degenerado) → `F₇` → `PG(2,3)` → …

**Consecuencia:** el punto 2 de `H_COTA_HIBRIDA` no es falsable: `τ = 13` en
`q=3` está probado, y **no** puede aparecer un transversal no proyectivo de
tamaño 13. Lo único que quedaba abierto (cuántos óptimos hay) también queda
cerrado: `5616`.

### 10.3 `K₄⊠K₄ = 7 > 6`: la obstrucción exacta

`τ₁ = 3`, `τ_LP₁ = 2`, `τ₃(K₄) = 7`, híbrida `= 6`. Con `n_a` filas usadas y
cada fibra `T_{aa'}` transversal de `K₄` (`|T| ≥ 3`):

    n_a + n_{a'} ≥ 3 para los 6 pares;  si Σ n_a = 6, sumando los 6 pares
    queda 3Σ n_a = 18 = 6·3, luego todas las sumas valen exactamente 3,
    es decir n_a = 3/2 ∉ Z. Contradicción.

Agotamiento: `C(16,6) = 8008` subconjuntos, **0** transversales; `C(16,7)`
da el testigo `{(0,0),(0,1),(1,0),(1,2),(2,1),(2,2),(3,3)}` (perfil
`(2,2,2,1)`, todas las sumas por par `= 3`). El `+1` es puramente
integralidad: la solución racional `n ≡ 3/2` existe, la entera no.

### 10.4 Barrido completo y saltos mínimos

- **16110 pares** (todas las clases canónicas con ≤4 vértices, con repetición):
  la cadena `⌈τ_LP₁τ_LP₂⌉ ≤ híbrida ≤ τ_t ≤ τ_box ≤ τ₁τ₂` **sin violaciones**;
  `max(g₁,g₂) ≤ g_box ≤ g₁g₂` **sin violaciones**.
  Híbrida exacta en 15975 (99.16%); `τ_t` exacta en 16030 (99.50%);
  todas las holguras valen exactamente 1.
- **Salto mínimo** (primero por `|V|` y luego por `|E|`), con `|V| = 16`:
  `K₄ ⊠ {03,13,23,012}` (`|E| = 24`, no `K₄⊠K₄` con 36): `τ_t = 5`, `τ_box = 6
  = τ₁τ₂` (`D = 1`, compresión 0). Prueba por palomar: con 5 puntos, las
  fibras `{0,3},{1,3},{2,3}` exigen `c₃ ≥ 2` y `{0,1,2}` exige `c₀+c₁+c₂ ≥ 3`,
  luego `c₃ = 2` y `c₀ = c₁ = c₂ = 1`; las columnas `0,1,2` necesitan 3 filas
  distintas y la columna `3` (2 filas distintas), pero solo hay 4 →
  imposible. Agotamiento: `C(16,5) = 4368`, **0** transversales.
- **Pares grandes** (ILP HiGHS, cruzado con DFS donde fue viable):

| `H₁⊠H₂` | `|V|` | `|E|` | `τ_t` | `τ₁τ₂` | `τ_box` | `D` | compresión |
|---|---|---|---|---|---|---|---|
| `K₄⊠{03,13,23,012}` | 16 | 24 | 5 | 6 | 6 | 1 | 0 |
| `K₄⊠K₄` | 16 | 36 | 7 | 9 | 7 | 0 | 2 |
| `K₄⊠C₅` | 20 | 30 | 8 | 9 | 8 | 0 | 1 |
| `K₄⊠K₅` | 20 | 60 | 9 | 12 | 10 | 1 | 2 |
| `K₄⊠F₇` | 28 | 42 | 7 | 9 | **9** | **2** | 0 |
| `C₅⊠F₇` | 35 | 35 | 8 | 9 | 9 | 1 | 0 |
| `K₅⊠F₇` | 35 | 70 | 10 | 12 | 12 | 2 | 0 |

  `K₄⊠F₇ = 9` está confirmado por DFS exhaustivo (`k ≤ 8`) y por ILP: **`D` no
  está acotado por 1**. Cuando `D` se come todo el margen `τ₁τ₂ − τ_t`, no hay
  compresión aunque la relajación por fibras prometa una.
- **240 pares al azar** con factores de 5 vértices: `D ∈ {0: 226, 1: 14}`,
  máximo `1`, sin violaciones. La conjetura `D ≤ min(τ₁,τ₂) − 1` sigue viva.

### 10.5 El 168 es el mismo grupo que en la pestaña 1

`|GL(3,F₂)| = (8−1)(8−2)(8−4) = 168 = |PGL(3,F₂)|` (escalares triviales)
`= |Aut(PG(2,2))|`, y `GL(3,F₂) ≅ PSL(2,7)` es simple de orden `168`. En la
pestaña 1, ese mismo grupo actúa **por conjugación** en `gl(3,F₂)` (512
matrices): `cruce_168.py` confirma **14 órbitas** de tamaños
`84,84,56,56,42,42,28,28,24,24,21,21,1,1` (suma 512), que es de donde sale
`H₀ = log₂ 14`. Son dos acciones distintas del mismo grupo: la natural sobre
7 puntos (168 colineaciones = 168 transversales mínimos) y la adjunta (14
clases de similitud = formas canónicas racionales). El número `168` de las
dos pestañas es literalmente el mismo.

### 10.6 Hipótesis revisada `H_COTA_HIBRIDA_v2`

Probado: (i) `τ_box ≥ max(τ_{τ₂}(H₁), τ_{τ₁}(H₂))` y sus corolarios de
brecha; (ii) `PG(2,q)⊠PG(2,q) = n` con óptimos = colineaciones.

Abierto y falsable:
1. Caracterizar `D(H₁,H₂) = 0` (la relajación por fibras es exacta).
   Datos: `D = 0` en todo producto con ≤3 vértices, en `C₃`, `C₅`, `F₇`, `K₄`,
   `K₄⊠C₅` y `PG(2,q)⊠PG(2,q)`; `D = 1` en 80/16110 del barrido; `D = 2` en
   `K₄⊠F₇` y `K₅⊠F₇`.
2. **Refutado para todo `n ≥ 7` vía Reiman** (ver §11): el primer falsador es
   `K₇⊠K₇` con `D = 7 > 5`, y en general
   `D(K_n⊠K_n) = n² − ex(K_{n,n},C₄) − τ_{n−1}(K_n)`; para planos proyectivos
   `D = n q(q−1)/2`. El barrido chico y los 240 pares al azar solo reflejan
   `n ≤ 6`.
3. Para `costura_dag`: el criterio 10.1 es la prueba operativa de no
   separabilidad — cada carril `A` debe repararse con una transversal real
   del otro subsistema. Si `D = 0`, el coste conjunto se predice con un ILP
   de `|V₁|` variables sobre los factores (`τ_t`), sin construir el producto.

---

## 11. Cierre de la rama `K_n`: defecto de Zarankiewicz (teorema)

Para `H = K_n` (grafo completo de `n` vértices, aristas de tamaño 2), el
producto `K_n ⊠ K_n` tiene vértices `[n]×[n]`. Un conjunto `S` es transversal
syss su complemento `Z = ([n]×[n]) \ S` no contiene ningún rectángulo `2×2`,
es decir, `Z` es una matriz binaria libre de `C₄` en `K_{n,n}`. Por tanto:

    τ(K_n ⊠ K_n) = n² − ex(K_{n,n}, C₄).

Además, `t = τ(K_n) = n − 1` y el número de transversal `t`-múltiple cerrado es

    τ_{n−1}(K_n) = ⌊(n−1)/2⌋ + (n−1)⌈(n−1)/2⌉.

Valores exactos (ILP HiGHS, cruzados con búsqueda cuando fue viable):

| `n` | `τ_t = τ_{n−1}(K_n)` | `ex(K_{n,n},C₄)` | `τ_box = n²−ex` | `D` | tope `min−1` |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 6 | 3 | 0 | 1 |
| 4 | 7 | 9 | 7 | 0 | 2 |
| 5 | 10 | 12 | 13 | 3 | 3 |
| 6 | 17 | 16 | 20 | 3 | 4 |
| **7** | **21** | **21** | **28** | **7** | **5** ❌ |

### 11.1 Reiman y el doble papel de Fano

La cota de Reiman para grafos bipartitos sin `C₄` es

    ex(K_{n,n}, C₄) ≤ n/2 · (1 + √(4n−3)).

Para `n = 7` da `ex ≤ 21`. La igualdad la alcanza la matriz de incidencia
`7×7` de `PG(2,2)` (líneas vs. puntos; también un `STS(7)`), que es libre de
`C₄` porque dos rectas se cortan en un único punto. Luego

    ex(K_{7,7}, C₄) = 21,  τ_box = 49−21 = 28,  τ_t = 21,  D = 7 > 5.

La misma matriz de Fano que como factor en `F₇⊠F₇` da `τ_box = 7`, `D = 0` y los
168 óptimos (colineaciones), como complemento extremal en `K₇⊠K₇` fuerza el
primer fallo de la cota. Sus submatrices realizan además `ex = 6, 9, 12, 16, 21`
para `n = 3,…,7`.

Para `n = q²+q+1` (orden de plano proyectivo primo-potencia), `4n−3 = (2q+1)²`
y Reiman da `ex ≤ n(q+1)`; la incidencia de `PG(2,q)` da igualdad:

    ex = n(q+1),   τ_box = n q²,   τ_t = n(n−1)/2,
    D = n q(q−1)/2,   compresión τ₁τ₂ − τ_box = q³.

Fano `q=2` (`n=7`): `D=7`; `PG(2,3)` `q=3` (`n=13`): `τ_box=117`, `τ_t=78`,
`D=39 > 11`. Además la propia cota de Reiman implica `D > n−2` para todo
`n ≥ 7` (para `n=7` con igualdad exacta; para `n≥8` la desigualdad ya es
estricta), así que la cota `D ≤ min(τ₁,τ₂)−1` queda **refutada para todo
`n ≥ 7`**, no solo en `n=7`.

### 11.2 Consecuencia operativa para `costura_dag`

Cuando `D > 0` (por ejemplo `K₇⊠K₇`: `τ_t=21`, `τ_box=28`, compresión `8`
frente a margen `15`), el ILP de factores `τ_t` solo da una **cota inferior**
débil; no se puede predecir el coste conjunto sin un certificado constructivo
de fibras. La igualdad `D=0` es la excepción que luego se puede explotar con
`|V₁|` variables.

---

## 12. Hipergrafos intersecantes: `D(H,H)` y falsador mínimo en `n=7`

### 12.1 Teorema para `τ(H) ≤ 2`

Si `H` tiene `τ(H)=1`, trivialmente `D(H,H)=0`. Si `τ(H)=2`, sea `{a,b}` un
transversal mínimo. Todo borde contiene `a` o `b`, luego las cuatro esquinas
`{a,b}×{a,b}` forman un transversal de `H⊠H` y `τ_box ≤ 4`. Por otro lado
`τ₂(H) ∈ {3,4}`: pesos `n_a=n_b=2` dan la cota `≤4`, y un vector de suma 2
solo puede ser `(2)` o `(1,1)`, ambos forzando un transversal de tamaño 1,
contradicción. Si `τ₂=4`, entonces `τ_box=4=τ_t`. Si `τ₂=3`, un vector óptimo
es `1` sobre un trío `T` con `|E∩T|≥2` para todo `E`. Según `|T∩{a,b}|`:

- `=2`: `T={a,b,w}`; todo par de `T` es transversal, y la diagonal sobre `T`
  es transversal de `H⊠H`.
- `=1`: `T={a,x,y}`; todo borde sin `a` contiene `b,x,y`, y todo par de `T`
  es transversal; diagonal sobre `T`.
- `=0`: todo par de `T` corta todo borde (dos 2-subsets de un trío se cortan);
  diagonal sobre `T`.

En todos los casos `τ_box = τ_t` y `D(H,H)=0`. (No se usa que `H` sea
intersecante, solo `τ(H)=2`.) En particular, **cualquier hipergrafo con una
arista de tamaño 2 y τ≤2** queda cerrado, lo que cubre por teorema el barrido
mixto 2/3 con `τ≥2`.

### 12.2 Barridos agotados (todo `D=0`)

- **Subfamilias de F₇**: las 127 (quitando 1, 2, 3 o más líneas) son
  intersecantes; todas cumplen `D=0` (`τ_box=τ_t` en los 127 casos).
- **3-uniformes en `n≤6`**: 193 clases canónicas bajo `S₆` (el espacio
  etiquetado en `n=6` es `3¹⁰=59 049` familias intersecantes). Todas `D=0`:
  `τ=1`: 33 clases; `τ=2`: 141 clases (`τ_t=τ_box ∈ {3,4}`); `τ=3`: 19 clases
  (`τ_t=τ_box=5` o `6`).
- **3-uniformes en `n=7`, `τ=2`**: `τ₂=4` da `D=0` por las esquinas; para
  `τ₂=3` se clasificaron los casos `|T∩{a,b}|=2` (530 clases bajo `S₄`),
  `|T∩{a,b}|=1` (89 clases), `|T∩{a,b}|=0` (reduce a `n≤5`); todos con
  `τ_box=τ_t=3` (o `τ=1` trivial).
- **3-uniformes en `n=7`, `τ=3`**: 3 390 familias etiquetadas con los 7
  vértices activos (las de `≤6` ya están cubiertas); en todas `τ₃=7=|V|`, luego
  `D=0` por la diagonal. **Conclusión: toda familia 3-uniforme intersecante
  en `n≤7` cumple `D=0`.**
- **Completas `k`-uniformes** probadas (`K₅³`, `K₆⁴`, `K₇⁴`, `K₇⁵`, `K₈⁵`):
  todas `D=0`; las 155 clases de subfamilias de `K₆⁴` también.
- `n=6` alrededor de `K₆⁴` (extensiones con aristas 3/5): 230 familias
  evaluadas, todas `(τ,τ_t,τ_box,D)=(3,5,5,0)`. No se agotó todo el espacio
  general de tamaños 3–5 en `n=6`, pero no apareció falsador.

### 12.3 Falsador general en `n=7` (fuera de 3-uniforme y 2/3)

Búsqueda aleatoria general + minimización por eliminación de aristas produjo
este hipergrafo intersecante de 9 aristas (tamaños 3, 4 y 5), activo en los 7
vértices:

    E = {0123, 0156, 0235, 046, 12356, 134, 245, 246, 3456}

- `τ(H) = 3` (`{0,2,4}` es transversal; ningún par lo es).
- `τ₃(H) = 6`: cota LP exacta `=6` y vector entero factible
  `n = (1,1,1,0,2,1,0)`, con sumas por arista `(3,3,3,3,3,3,4,3,3)`.
- `τ_box = 7`: la diagonal (intersección) da `≤7`; ILP y backtracking
  exhaustivo (`k=6`) dan **0** transversales de tamaño 6.
- Luego `D = 7−6 = 1 > 0`. Es minimal por aristas dentro de este testigo (ninguna
  arista se puede quitar manteniendo `D>0`).

Esto **refuta** la conjetura general “todo hipergrafo intersecante cumple
`D(H,H)=0`”. El falsador requiere `τ≥3` y aristas de tamaño `≥4`; en
3-uniformes `n≤7` y en mixtas con arista de tamaño 2 no puede aparecer.
Queda abierto si existe uno en `n=6` con tamaños 3–5 fuera de las clases
probadas, o cuál es el mínimo absoluto por número de aristas/vértices.

### 12.4 Estado de `H_ZARANKIEWICZ_DUAL`

1. `D(K_n⊠K_n)` cerrado por Reiman/Fano: refutado `D ≤ min(τ₁,τ₂)−1` para
   todo `n≥7`; `D = n q(q−1)/2` en `n=q²+q+1`.
2. `τ(H)≤2 ⇒ D(H,H)=0` probado; todo 3-uniforme intersecante `n≤7` da `D=0`.
3. La conjetura general intersecante es **falsa** en `n=7` con `D=1` (testigo
   de 9 aristas arriba); el mecanismo de obstrucción ya no es solo
   Zarankiewicz de `K_n` sino realizabilidad de un 6-cubrimiento concreto.

Sondas nuevas de este corte (en este directorio): `barrido_f7_subfamilias.py`,
`barrido_3uniforme_n6_clases.py`, `clasificacion_tau2_tau3_n7.py`,
`barrido_3uniforme_n7_tau3.py`, `minimiza_falsador_n7.py`,
`verifica_falsador_y_n6.py`, `barrido_K6_4.py`,
`busca_n6_K6_4_mas_aristas.py`, `random_intersecante_n7_general.py`.
Salidas JSON: `barrido_f7_subfamilias.json`, `barrido_3uniforme_n6_clases.json`,
`clasificacion_tau2_tau3_n7.json`, `barrido_3uniforme_n7_tau3_k7.json`,
`falsador_intersecante_n7.json`, `certificado_falsador_n7.json`,
`barrido_subfamilias_K6_4.json`, `busca_n6_alrededor_K6_4.json`.

---

## 13. Corte corto de diciembre 18: mecanismo, testigo mínimo 8 aristas, cierre 3-uniforme y crecimiento de `D`

Este corte disecciona el mecanismo del falsador (§12) y abre tres frentes
nuevos: (a) el mecanismo exacto es realizabilidad de matrices, no simetría ni
multiplicidad; (b) aparece un falsador **más pequeño** de **8 aristas en n=7**
con cubrimiento óptimo **puramente 0/1**; (c) el 3-uniforme queda cerrado por
completo y `D` con `τ=3` puede subir hasta 3 (con cota universal finita).

### 13.1 Mecanismo del testigo de 9 aristas (`corte_1_mecanismo.py`)

Para `E` del §12.3 (`n=7`, 9 aristas):

- El vector óptimo de `τ₃` es **único**:
  `n* = (1,1,1,0,2,1,0)`, `sum=6`, ceros en `{3,6}`, multiplicidad 2 en `4`.
  No existe ningún vector `0/1` de suma 6 que cubra `E` a nivel 3.
- Todo transversal `T` de tamaño 6 en `H⊠H` induce marginales de fila y
  columna `r,c` que son 3-cubrimientos de suma 6. Como `n*` es único, se
  fuerza `r=c=n*`: **no hay pares con `r≠c` que explorar** (la unicidad del
  cubrimiento elimina la asimetría de entrada).
- Hay exactamente **168 matrices 0/1** con filas y columnas `n*`. Ninguna
  corta los 81 rectángulos `e×f`: `τ_box = 7`.
- De esas 168, 96 fallan exactamente **2** rectángulos y 72 fallan exactamente
  **4**: la obstrucción es minimalísima, pero **ningún rectángulo individual
  queda siempre sin cubrir** (cada uno es cortado por alguna matriz).
- Conclusión de mecanismo: `D=1` no es obstrucción de simetría ni de
  existencia de marginales (168 matrices realizan los márgenes); es una
  obstrucción pura de realizabilidad combinada con los rectángulos `e×f`.

### 13.2 Pregunta de multiplicidad: hay falsador con τ₃ óptimo 0/1

Sí. El testigo mínimo de 8 aristas de §13.3 tiene **cubrimiento óptimo único
y puramente 0/1**: `v=(1,1,1,1,0,1,1)` (suma 6, ceros en `{4}`). Por tanto la
multiplicidad `≥2` de `n_4=2` en el testigo de 9 aristas **no es esencial**
para `D>0`; es un rasgo de ese testigo, no del mecanismo.

### 13.3 Falsador mínimo mixto en `n=7`: 8 aristas (`corte_2b_minimo_n7.py`)

Solo tres patrones de pesos tienen `τ(A(v))≥3` con `sum≤6`:
`(1^5)`, `(2,1^4)` y `(1^6)`.

- Patrón `(1^5)`: el mínimo de aristas para `τ=3` en `A(v)` es **10** (MILP);
  descartado para `≤8`. Además, si `τ₃=5` entonces todo queda en el patrón
  `(1^5)` y `τ_box≤5=τ₃`, luego `D=0`. **Todo `τ(H)=3` con `τ₃=5` cumple
  `D=0`.**
- Patrón `(2,1^4,0²)`: barrido exhaustivo de **202 788** familias
  intersecantes `τ=3` con `≤8` aristas (2 310 de 7 y 200 478 de 8). Ninguna
  tiene `D>0` (98 919 fallan las 168 matrices de margen `v`; 98 367 tienen
  transversal de 6 por greedy y 552 restantes por DFS exacto).
- Patrón `(1^6,0)`: barrido exhaustivo de **262 170** familias únicas con `≤7`
  aristas: 1 080 de 6 y 200 457 de 7 generadas por la enumeración canónica,
  más 70 200 extensiones de las de 6 (unión, con solapamiento). Todas admiten
  transversal de 6 (0 fallos de permutación); ninguna con `D>0`.

Luego **no hay falsador mixto con ≤7 aristas en n=7**. En cambio, hay uno de
**8 aristas** (representante canónico; 90 etiquetados, una única órbita `S₇`):

    E8 = {012, 013, 0145, 0146, 056, 156, 2345, 2346}

- `τ(E8) = 3`.
- Cubrimiento óptimo **único** `(1,1,1,1,0,1,1)` (0/1, suma 6), luego
  `τ₃ = 6`.
- `τ_box = 7` (no existe transversal de tamaño 6 en `H⊠H`), luego
  **`D = 1`**.
- Estructura: soporte `S={0,1,2,3,5,6}` con seis pesos 1 y un cero `z=4`;
  las aristas con `z` son exactamente las parejas complementarias de triples
  pegadas por `z`. Este es el mecanismo de "parejas complementarias de
  triples + vértice cero" que reaparece en §13.5.

**Minimalidad en n=7:** 8 aristas es exacto (no hay de 6–7). El testigo de 9
aristas del §12.3 queda subsumido: no es mínimo.

### 13.4 Cierre completo de 3-uniformes (`corte_2_uniforme_n8.py`)

Enumeración exacta (independientes en `KG(n,3)` con poda por los 28 pares):

| n | familias intersecantes con `τ≥3`, activas en ≤7 | activas en n | `τ` en activas 7 |
|---:|---|---|---|
| 7 | 21 (k=5), 29 204 (k=6), **3 390 (k=7)** | 3 390 | todas `τ=3` (3 390) |
| 8 | 56 (k=5), 116 816 (k=6), 27 120 (k=7) | **0** | todas `τ=3` (27 120) |
| 9 | 126 (k=5), 350 448 (k=6), 122 040 (k=7) | **0** | todas `τ=3` (122 040) |

**Teorema (cota de vértices):** si `H` es 3-uniforme intersecante con
`τ(H)=3`, entonces `|V|≤7`. Prueba: sea `T={a,b,c}` transversal mínimo. Para
cada `x∈T` existe una arista `e_x` con `e_x∩T={x}`. Las tres aristas `e_x`
se cortan dos a dos; sus intersecciones están fuera de `T`, y las tres
partes de tamaño 2 fuera de `T` son tres 2-subconjuntos que se cortan dos a
dos, cuya unión tiene a lo sumo 4 vértices. Luego `|V|≤3+4=7`.

Como todo 3-uniforme intersecante en `≤7` vértices con `τ=3` tenía `D=0`
(§12.2; de hecho `τ₃=|V|`), **no existe falsador 3-uniforme en n=8 ni en
ningún n≥8**. El frente 3-uniforme queda cerrado por completo.

### 13.5 Uniformización a 4-uniforme y otros tamaños (`corte_2a_4uniforme_n7.py`)

Para `v=(2,1,1,1,1,0,0)`, el conjunto `A(v)` de todos los 4-subconjuntos con
peso `≥3` tiene 29 aristas, es automáticamente intersecante (`4+4>7`), y

    τ = 3,  τ₃ = 6,  τ_box = 7,  D = 1.

Es un falsador **4-uniforme en n=7**. Minimizado por borrado de aristas (chequeo
exacto por marginales) baja a **19 aristas**; certificado en
`corte_2a_4uniforme_n7.json`. Esto responde afirmativamente a la pregunta de
uniformización 4-uniforme en n=7.

### 13.6 Crecimiento de `D` con `τ=3` (`corte_3_limite_D.py`)

Construcciones certificadas con ILP exacto:

| construcción | n | m | τ | τ₃ | τ_box | D |
|---|---:|---:|---:|---:|---:|---:|
| testigo mínimo 0/1 | 7 | 8 | 3 | 6 | 7 | **1** |
| soporte `(1^6)` + 6 ceros (16 aristas) | 12 | 16 | 3 | 6 | 8 | **2** |
| `K_6^3` menos un triple (19 aristas) + 9 ceros | 15 | 19 | 3 | 6 | 9 | **3** |
| extra: patrón `τ₃=7` (cero por `w`) | 11 | 15 | 3 | 7 | 9 | **2** |

- Para `D=3`: se toman los 19 triples de un 6-soporte (todos menos uno) y se
  añade un cero distinto a cada pareja complementaria de triples (9 ceros).
  El núcleo sobre los 6 vértices tiene `τ_box = 9`.
- Con 20 triples (núcleo `τ_box=10`) y un cero compartido para mantener un
  transversal de tamaño 3, el `τ_box` realizado baja a 9 (`D=3`): no se
  alcanzó `D=4`.
- **Cota universal finita:** `τ=3` implica `τ₃≤9` (peso 3 en un transversal de
  tamaño 3). Un cubrimiento óptimo de suma `s` tiene soporte `k≤s≤9`; sus
  aristas contienen partes ponderadas de peso `≥3`, y el núcleo de esas partes
  sobre `k` vértices tiene aristas minimales de tamaño `≤3`. Las `k²` celdas
  `(i,j)` del soporte cortan todos los productos, luego `τ_box(H)≤k²≤81`.
  Por tanto `D` está **acotado uniformemente** (cota bruta `D≤78`; con
  `τ₃≥5` para `τ=3`, `D≤76`). El máximo exacto queda abierto entre 3 y esa
  cota.

### 13.7 Invariantes y caminos nuevos

1. **Ley del núcleo ponderado:** fijado un cubrimiento óptimo `v` de suma
   `s`, cada arista contiene una parte ponderada `e∩supp(v)` de peso `≥3`;
   reemplazar aristas por esos núcleos solo hace más difícil de golpear el
   producto. Por tanto `τ_box(H) ≤ τ_box(core(v))`, y `core(v)` vive en
   `≤s≤9` vértices. Esto da: (i) cotas finitas por patrón; (ii) el núcleo
   `(1^6)` explica todo `D` alcanzado (núcleo `τ_box=10`; con `τ≤3` se llega
   a 9).
2. **Capa `τ₃=5` cerrada:** implica `D=0`; **capa `τ₃=6` es la primera con
   `D>0`** y ya alcanza `D=3`.
3. **Criterio de permutación 0/1:** en el patrón `(1^6,0)`, un transversal de
   margen `v` es una permutación de los 6 vértices de soporte; la condición
   `π(A₃)∩A₃^c=∅` solo depende de la máscara `A₃` (3-subconjuntos de soporte).
   En el barrido de las familias de 8 aristas generadas (no exhaustivo para
   ese patrón), 270 fallan permutaciones, 180 admiten otro transversal de 6 y
   solo 90 (una órbita `S₇`) son falsadores genuinos de 8 aristas. La
   obstrucción de permutación es, por tanto, una sombra muy fina de la
   obstrucción real.
4. **Corolario operativo:** el umbral mínimo en `n=7` baja de 9 a **8 aristas** y el
   cubrimiento óptimo puede ser 0/1; la multiplicidad no es la causa.
5. **Frontera abierta:** ¿cuál es el máximo exacto de `D` para `τ=3`
   (¿3? ¿4? ¿hasta dónde con patrones `s=7,8,9`)? y ¿hay un testigo de
   `8` aristas en `n=8` mixto o 4-uniforme más corto en `n=7`?

Sondas y salidas nuevas de este corte:
`corte_1_mecanismo.py` → `corte_1_mecanismo.json`;
`corte_2_uniforme_n8.py` → `corte_2_uniforme_n8.json`;
`corte_2b_minimo_n7.py` → `corte_2b_minimo_n7.json` (más
`corte_2b_perm_fails_n7.json`, barrido exploratorio de fallos de permutación);
`corte_2a_4uniforme_n7.py` → `corte_2a_4uniforme_n7.json`;
`corte_3_limite_D.py` → `corte_3_limite_D.json`.

---

## 14. Corte 4: cota exacta `D ≤ 3` y clasificación de extremales

Aparece una cota elemental que cierra el frente abierto en §13.6.

### 14.1 Teorema: `D ≤ 3` para todo `H` intersecante con `τ(H)=3`

Si `T` es un transversal de `H` de tamaño `τ(H)=3`, entonces el conjunto de
9 celdas `T × T` corta todo producto `e × f`: basta tomar `x∈e∩T` e
`y∈f∩T`. Luego

    τ_box(H) ≤ τ(H)^2 = 9.

Además, ya se probó en §13.3 que `τ_3=5 ⇒ D=0` (único patrón `(1^5)`, con
`τ_box ≤ 5`). Para `D>0` debe ser `τ_3 ≥ 6` y por tanto

    D = τ_box − τ_3 ≤ 9 − 6 = 3.

El máximo es **exacto**: las construcciones de §13.6 y §14.3 alcanzan
`τ_box=9` con `τ_3=6`, así que `D=3`.

**Cotas por capa de `τ_3`:**

| `τ_3` | cota exacta de `D` | realización |
|---:|---:|---|
| 5 | `D = 0` | — |
| 6 | `D ≤ 3` | `D=3` alcanzado (18 aristas, `n=14`) |
| 7 | `D ≤ 2` | `D=2` alcanzado (§13.6) |
| 8 | `D ≤ 1` | abierta (existencia de `τ_3=8`) |
| 9 | `D ≤ 0` | — |

### 14.2 Qué patrones pueden alcanzar `D=3`

Por §13.7, `τ_box(H) ≤ τ_box(core(v))`, donde `v` es un cubrimiento óptimo
de suma `s`. Para `D=3` se necesita `s=6` y `τ_box(core(v)) ≥ 9`. El barrido
exacto de los núcleos de particiones de 6 (`corte_4_cota_exacta_D.py`) da:

- `(1^6)`: núcleo `K₆³` (20 triples), `τ_box(core) = 10`  → `D_ub = 4`.
- `(2,1^4)`: núcleo de 8 aristas, `τ_box(core) = 8`  → `D_ub = 2`.
- Todas las demás particiones de 6 tienen `τ_box(core) < 6` (o son
  patológicas con `τ≤2`); ninguna alcanza 9.

Luego **todo extremal `D=3` debe tener cubrimiento óptimo de patrón `(1^6)`**
(y `τ_3=6`, `τ_box=9`). El problema se reduce a subconjuntos `A₃ ⊆ K₆³` de
triples sobre 6 vértices de soporte, con `τ_box(A₃) ≥ 9`, realizados como
familia intersecante pegando vértices cero a las parejas complementarias.

### 14.3 Extremales realizados de 18 aristas (`corte_4_cota_exacta_D.json`)

- **18 aristas, `n=14`:** `A₃ = K₆³ \ {012, 013}` (borrar dos triples con
  intersección 2). Parejas complementarias completas: 8, que reciben 8 ceros
  distintos; los dos triples restantes sin pareja no llevan cero. Resultado:
  `τ=3`, `τ₃=6`, `τ_box=9`, **`D=3`**.
- **18 aristas, `n=15`:** `A₃ = K₆³ \ {012, 345}` (borrar una pareja
  complementaria completa). 9 parejas complementarias, 9 ceros. También
  `τ=3`, `τ₃=6`, `τ_box=9`, **`D=3`**.
- **Core de 17 triples:** conserva `τ_box=9`, pero su realización natural con
  7 ceros (`n=13`) baja a `τ_box=8`, `D=2`. No toda reducción del núcleo
  sobrevive a la realización con ceros.

Esto mejora las construcciones de §13.6 (19 y 20 aristas) a **18 aristas**.

### 14.4 Invariantes y conexiones nuevas

1. **Cota universal `τ_box ≤ τ²`:** inmediata de `T × T`; para `τ=3` da el
   techo 9. Combinada con la ley del núcleo ponderado, convierte la frontera
   de `D` en un problema finito sobre particiones de `≤9`.
2. **Extremales `D=3` viven solo en el patrón `(1^6)`:** el núcleo `K₆³`
   menos aristas es el objeto reducido; los ceros solo realizan la
   intersección de parejas complementarias.
3. **Capa `τ_3=7`:** la cota `τ_box≤9` fija `D≤2`, y la construcción de §13.6
   la satura (óptimo de capa).
4. **Fronteras abiertas:** (i) ¿17 aristas pueden realizar `D=3` con otro
   core/pegado? (ii) ¿existe `τ_3=8` con `τ=3`, y satura `D=1`? (iii) mínimo
   exacto 4-uniforme en `n=7` (tenemos 19 aristas) y clasificación completa
   de órbitas de falsadores de 8 aristas en `n=7`.

---

## 15. Corte 5: saturación de la ventana, 17 aristas y órbita única

### 15.1 Deleciones de 17 aristas (`corte_5a_17aristas.py/json`)

Se evaluaron las 35 familias únicas de 17 aristas obtenidas al eliminar un
triple de las dos realizaciones extremales de 18 aristas (`n=14` y `n=15`),
re-pegando ceros mínimos en cada caso. **Las 35 caen exactamente a**
`τ=3`, `τ_3=6`, `τ_box=8`, `D=2`: ninguna conserva `D=3`. Dentro de estos dos
extremos, cada deleción de un triple pierde un punto de `τ_box`.

### 15.2 Existencia de `τ_3=8` con `D=1` (`corte_5b_tau3_8.json`)

El testigo `τ_3=7` de §13.6 (15 aristas, `n=11`) tiene un **único**
cubrimiento 3-fold de suma 7, `w=(2,1,1,1,1,1,0,0,0,0,0)`, y 5 transversales
de tamaño 3. Actuando sobre él:

- Hay **37 aristas nuevas** simples que (i) intersectan todas las aristas y
  un transversal `T_0`, conservando `τ=3`, y (ii) tienen `w(S)≤2`, matando
  el único 7-cover.
- Añadiendo `S*=(0,6,7,8,9)` se obtiene un hipergrafo de **16 aristas en
  `n=11`** con:

      τ(H)=3,  τ_3(H)=8,  τ_box(H)=9,  D=1.

  Tiene 5 cubrimientos óptimos de suma 8. La capa `τ_3=8` **no está vacía** y
  satura su cota `D≤1`.

Con esto las capas `τ_3=6,7,8` saturan todas sus cotas `D_max(τ_3)=9−τ_3`
(`D=3,2,1`); `τ_3=5` es la anomalía `D=0` y `τ_3=9` tiene cota `D≤0`.

### 15.3 4-uniforme en `n=7`: umbral observado 17 (`corte_5d_4uniforme_n7.json`)

Minimización greedy aleatoria desde `A(v)` (29 aristas, `v=(2,1^4,0,0)`)
bajó el testigo 4-uniforme de 19 a 18 y luego a **17 aristas**:

    E17 = {0124,0125,0134,0136,0156,0236,0245,0256,0346,0356,
           0456,1235,1245,1246,1345,1346,2346}

Certificado exacto: `τ=3`, `τ_3=6`, `τ_box=7`, `D=1`. El umbral observado
baja de 19 a 17 aristas; **no se afirma mínimo absoluto**.

### 15.4 Clasificación completa de órbitas de 8 aristas (`corte_5c_orbitas8.json`)

Toda familia de 8 aristas con `τ=3` contiene un subconjunto de 7 aristas con
`τ=3`. Extendiendo las **261 090** familias de 7 aristas del patrón `(1^6,0)`:

- 17 282 160 intentos de extensión; 270 sobreviven al filtro de permutaciones.
- 180 tienen otro transversal de 6; 90 no tienen transversal de 6.
- Los 90 falsadores etiquetados forman **una única órbita `S_7` de tamaño 90**,
  con invariantes `(τ,τ_3,τ_box,D)=(3,6,7,1)`.
- Representante canónico en el JSON:
  `{012,013,234,235,0236,1236,0456,1456}`.

### 15.5 Lectura e invariantes de Fase 5

1. **Ventana de saturación:** `D_max(τ_3)=9−τ_3` se alcanza en todas las capas
   no triviales `τ_3=6,7,8`; la capa `5` se apaga por estructura del núcleo y
   la `9` por la cota `T×T`.
2. **Fragilidad de `D=3`:** todas las deleciones de un triple desde los
   extremales de 18 aristas pierden `τ_box=9→8`; la realización con ceros es
   un cuello de compatibilidad.
3. **Rigidez de la capa mínima:** el falsador mínimo de 8 aristas en `n=7` es
   único salvo `S_7` (órbita de 90), lo que convierte a `E₈` en el modelo
   canónico de la obstrucción 0/1.
4. **Frentes siguientes:** (i) ¿existe mínimo 4-uniforme en `n=7` con 16 o
   menos aristas? (ii) ¿hay algún extremal `D=3` de 17 aristas fuera de las
   deleciones directas de §14.3? (iii) ¿existe `τ_3=9` con `τ=3` (cota `D=0`)?

---

## 16. Corte 6: anatomía de las asesinas, muro de 17 y búsqueda 4-uniforme

### 16.1 Anatomía de las 37 aristas asesinas (`corte_6a_37_asesinas.py/json`)

Añadiendo cada una de las 37 aristas asesinas al testigo `τ_3=7` (15 aristas,
`n=11`, `τ=3`, `τ_box=9`, `D=2`), las 37 conservan `τ=3` y se parten en solo
dos estratos:

- **26 aristas:** `(τ_3, τ_box, D)=(8,9,1)`; deltas
  `(Δτ_3, Δτ_box, ΔD)=(+1,0,-1)`. Bajo el único 7-cover base, su parte soporte
  tiene peso 2 (6 con parte soporte `{0}` y 20 con una pareja de `{1,...,5}`).
- **11 aristas:** `(τ_3, τ_box, D)=(9,9,0)`; deltas `(+2,0,-2)`. Su parte
  soporte tiene peso `≤1` (10 con un solo vértice de `{1,...,5}` y una arista
  formada solo por ceros `{6,7,8,9,10}`).

**Por qué `S*=(0,6,7,8,9)` preserva `τ_box=9`:** no es un accidente de `S*`.
La familia base ya tiene `τ_box=9`; añadir aristas solo puede subir `τ_box`
(monotonía), y como se conserva un transversal de tamaño 3 (`T_0`), se
mantiene la cota universal `τ_box≤τ²=9`. Por tanto **las 37 aristas tienen
forzosamente `τ_box=9`**; toda la caída de `D` proviene del salto de `τ_3`.
Como bonus, las 11 aristas del segundo grupo realizan **`τ_3=9` con `τ=3`** y
`D=0`, cerrando la existencia de esa capa.

### 16.2 Todos los soportes de 17 triples en `K_6^3` (`corte_6b_17_d3.py/json`)

En el modelo canónico de patrón `(1^6)` con 17 aristas, un soporte es
`A_3 = K_6^3 \ {3 triples}`; hay `C(20,3)=1140` subconjuntos, que bajo `S_6`
forman solo **7 órbitas** (tamaños `60, 60, 360, 180, 180, 120, 180`). Al
realizar cada representante con el pegado mínimo de ceros:

- Las 7 órbitas dan `τ=3`, `τ_3=6`, `τ_box=8`, **`D=2`**.
- **`D=3` alcanzados: 0.** No existe soporte de 17 triples con `τ_box=9`.
- Seis órbitas tienen `n=13` (7 ceros); la séptima (la órbita 180 que contiene
  el par complementario) tiene `n=14` (8 ceros).

Esto incluye las 35 deleciones directas de §15.1 y todos los 2-switches sobre
los extremales: el muro de 17 aristas no es solo de deleción, es estructural
dentro del patrón `(1^6)`.

### 16.3 4-uniformes en `n=7`: búsqueda acotada de 16 (`corte_6c_4uniforme_n7.py/json`)

32 semillas de minimización greedy aleatoria desde `A(v)` (29 aristas) en 4
procesos dieron la distribución de mínimos:

    m=17: 11 semillas    m=18: 14    m=19: 6    m=20: 1

**Ninguna semilla alcanzó `≤16` aristas.** El mejor testigo sigue en 17
aristas, certificado exacto con `τ=3`, `τ_3=6`, `τ_box=7`, `D=1` (otro
representante distinto de `E17` queda en el JSON). Es un resultado acotado,
no una prueba de mínimo absoluto.

### 16.4 Invariantes y conexiones nuevas

1. **Bloqueo por techo y monotonicidad:** cuando `τ=3` y `τ_box=9`, cualquier
   arista nueva que preserve `τ=3` mantiene `τ_box=9` automáticamente. En esa
   zona, `D=9-τ_3` es una función pura de `τ_3`; el reparto 26/11 de las
   asesinas es la frontera entre `τ_3=8` y `τ_3=9`.
2. **Espectro completo de capas:** ya hay testigos para `τ_3=5,6,7,8,9` con
   sus `D` respectivos (`0,3,2,1,0`); las cotas `D_max(τ_3)=9-τ_3` se
   alcanzan en `6,7,8` y el techo de capa se cierra en ambos extremos.
3. **Doble muro de 17:** en el patrón `(1^6)` todas las 7 órbitas de 17
   triples tienen `D=2`; el salto a `D=3` exige 18 aristas (dos extremales
   conocidos). La obstrucción es de soporte y no solo de pegado.
4. **Embudo 4-uniforme:** 32 semillas no bajan de 17; el siguiente paso sería
   certificar si 16 es imposible o buscar fuera del patrón `(2,1^4)`.

## 17. Corte 7: frontera 17 → 18 en `K_6^3`, separador `26/11` y clases 4-uniformes

### 17.1 Frontera exacta `17 → 18` en `K_6^3` (`corte_7a_18_k6.py/json`)

Un soporte de 18 triples es `A_3 = K_6^3 \ {2 triples}`. Los `C(20,2)=190`
pares omitidos forman exactamente **3 órbitas `S_6`**, clasificadas por la
intersección del par (`0, 1, 2` vértices), verificadas por tamaño de órbita
(`10, 90, 90`). Realizando cada representante con el pegado mínimo de ceros:

| intersección del par omitido | órbita | N | ceros | (τ, τ₃, τ_box, D) |
|---|---|---|---|---|
| `0` (par complementario) | 10 | 15 | 9 | **(3, 6, 9, 3)** |
| `1` | 90 | 14 | 8 | **(3, 6, 8, 2)** |
| `2` | 90 | 14 | 8 | **(3, 6, 9, 3)** |

**El salto `τ_box: 8 → 9` (`D: 2 → 3`) no ocurre en las 3 órbitas: ocurre en
2 de 3.** La órbita con par omitido de intersección `1` queda clavada en
`τ_box=8`, mientras las intersecciones `0` y `2` alcanzan el techo `9`.
Junto con §16.2, esto localiza la frontera: el muro de 17 se rompe al pasar a
18 salvo cuando los dos triples omitidos comparten **exactamente un** vértice.
`τ₃=6` permanece constante en las tres órbitas, luego el salto es puramente
de `τ_box`. (La órbita `0` además es la única con `9` ceros y `N=15`: el par
complementario completo produce una pareja complementaria extra.)

### 17.2 Separador exacto `26 vs 11` (`corte_7b_separador.py/json`)

Base: testigo `τ₃=7` (`n=11, m=15, τ=3, τ_box=9, D=2`), con único 7-cover
`w=(2,1,1,1,1,1,0,0,0,0,0)`, soporte `{0,…,5}`, ceros `{6,…,10}` y 5
transversales `T_j={0,j,6+j}` (`j=1..5`).

**Las 37 aristas asesinas comparten toda la incidencia gruesa:** todas
intersecan las 15 aristas base, todas los 5 transversales `T_j`, y ambas
tienen `|S| ∈ {5,6}`. Ninguna de esas propiedades separa. **El separador
exacto es el peso del 7-cover sobre `S`:**

- **`τ₃=8, D=1` (26 aristas) ⟺ `w(S)=2`.** El soporte de `S` en el 7-cover
  tiene peso 2: o contiene el vértice `0` (peso 2; 6 aristas), o contiene una
  pareja de `{1,…,5}` (peso 1+1; 20 aristas).
- **`τ₃=9, D=0` (11 aristas) ⟺ `w(S) ≤ 1`.** El soporte pesa a lo sumo 1:
  un solo vértice de `{1,…,5}` (10 aristas) o ninguno (1 arista, toda de
  ceros).

Equivalencia en términos de transversales: sea
`c(S) = #{j : S ∩ T_j ∩ {0,…,5} ≠ ∅}` (número de transversales que `S` golpea
por un vértice de soporte; vale `5` si `0∈S`, y `|S∩{1,…,5}|` si `0∉S`).
Entonces `τ₃=8 ⟺ c(S) ≥ 2` y `τ₃=9 ⟺ c(S) ≤ 1` (verificado sobre las 37).
La regla estructural: **`τ₃=8` sii `S` contiene `0` o al menos dos vértices
de `{1,…,5}`**.

**Excepción `w=0`.** La arista de ceros `S=(6,7,8,9,10)` sube `τ₃` solo en
`+2` (`7→9`), no en `+3`, porque existe un cover de suma `9` redistribuido en
`{0,5,10}` con pesos `(3,3,3)` que cubre las 15 aristas base y también `S`.
Así, para `w(S)∈{1,2}` se tiene `τ₃ = 7 + (3 - w(S))`, pero `w=0` cae en
`9` por redistribución global.

### 17.3 Clases de isomorfismo `S_7` de los 11 testigos 4-uniformes (`corte_7c_4uniforme_clases.py/json`)

Canonicalizando las familias 4-uniformes sobre `n=7` como máscaras de 35 bits
sobre `C(7,4)` y tomando el mínimo sobre las `5040` permutaciones de `S_7`
(verificado invariante a permutación), los **11 testigos de tamaño 17 no
colapsan en una órbita**: se reparten en **10 clases `S_7`** de tamaños
`[2, 1, 1, 1, 1, 1, 1, 1, 1, 1]` (solo la clase con semillas `29, 30` aparece
dos veces; las otras 9, una vez).

**`E17` coincide exactamente con una de esas clases** (la de la semilla `10`),
de modo que `E17` no aporta una clase nueva. Secuencias de grados presentes:
`[9,9,9,10,10,10,11]` (7 clases, incluidas `E17` y la doble),
`[9,9,10,10,10,10,10]` (2 clases) y `[8,10,10,10,10,10,10]` (1 clase); el
grado no separa las 7 clases de igual secuencia — la distinción es de
incidencia fina, por lo que se usa la forma canónica completa.

### 17.4 Lectura transversal e invariantes nuevas

1. **El muro de 17 en `K_6^3` es geométrico y selectivo.** Al pasar a 18
   triples, 2 de las 3 órbitas rompen a `D=3` y la de intersección `1` no:
   la obstrucción no es "faltan aristas" sino "el par omitido comparte un
   vértice". Es un fenómeno opuesto al de §16.2 (donde las 7 órbitas de 17
   eran indistinguibles): la geometría del hueco empieza a separar el
   invariante exactamente en `18`.
2. **Separador unidimensional confirmado.** Ya que `τ_box=9` está bloqueado
   por monotonía + cota (`τ=3`), toda la partición `26/11` se lee en el
   único dato `w(S)` (o `c(S)`): `τ₃ = 8 + 1_{w(S)≤1}` salvo el caso `w=0`.
   Coherente con `D = 9 - τ₃` como función pura de `τ₃` (§16.4).
3. **Rigidez invertida en 4-uniformes `n=7`.** En 8 aristas la órbita era
   única (90 familias); en 17 aristas el umbral es combinatoriamente
   heterogéneo (10 clases entre 11 testigos, `E17` entre ellas). El "núcleo
   rígido" no está en el tamaño 17: la búsqueda greedy toca un borde amplio,
   no un único representante canónico.

## 18. Corte 8: ley de saturación del cubrimiento, escalera completa de `K_6^3`, simetría `S_5` y familias 4-uniformes

### 18.1 Escalera completa de `K_6^3` (`m=15..20`, `corte_8a_escalera_k6.py/json`)

Se clasifican **todas** las órbitas `S_6` de soportes `A_3 ⊆ K_6^3` para
`m=15..20` (76 órbitas, 21 700 subfamilias) y se realiza cada representante
con el pegado mínimo de ceros:

| m triples | órbitas | (τ, τ₃, τ_box, D) por órbita (subfamilias) |
|---:|---:|---|
| 15 | 43 | `(2,6,4,-2)` ×2 (240); `(3,6,7,1)` ×9 (2 400); `(3,6,8,2)` ×32 (12 864) |
| 16 | 21 | `(2,6,4,-2)` ×1 (15); `(3,6,7,1)` ×3 (135); `(3,6,8,2)` ×17 (4 695) |
| 17 | 7 | `(3,6,8,2)` ×7 (1 140) |
| 18 | 3 | `(3,6,8,2)` ×1 (90); `(3,6,9,3)` ×2 (100) |
| 19 | 1 | `(3,6,9,3)` ×1 (20) |
| 20 | 1 | `(4,6,10,4)` ×1 (1) |

**Invariantes de familia en la escalera:**
- **`τ₃ = 6` es constante en toda la escalera** (las 76 órbitas, 21 700
  subfamilias): `τ_box ∈ {4,7,8,9,10}` es la única coordenada que se mueve.
- El **estrato `τ = 3`** vive en `m = 15..19`; muere exactamente en `m=20`
  (`K_6^3` completo tiene `τ=4`, `τ_box=10` = su `τ_box` de núcleo).
- **`D = τ_box − τ_3` no es siempre ≥ 0:** las 2 órbitas `τ=2` de `m=15`
  (240 subfamilias) y la de `m=16` (15 subfamilias) tienen `τ_box = 4 = τ²`
  (cota `T×T` con transversal de tamaño 2) y `τ_3=6`, luego `D = −2`. La
  desigualdad `D ≥ 0` observada es específica del estrato `τ=3`.
- La meseta `τ_box = 9` (`D=3`) arranca en `m=18` y **solo** en las dos
  órbitas de par omitido con intersección `0` y `2` (100 subfamilias); la
  órbita de intersección `1` (90 subfamilias) queda en `τ_box=8`, coherente
  con Fase 7a.

### 18.2 Simetría del testigo `τ₃=7`: `Aut(E) ≅ S_5` (`corte_8b_aut_asesinas.py/json`)

`Aut(E)` exacto tiene orden **120 (`≅ S_5`)**: permuta el índice `i∈{1,…,5}`
y arrastra `6+i`. Sus **6 órbitas** sobre las 37 aristas asesinas son

| órbita | tamaño | ejemplo | \|S\| | w(S) | τ₃ |
|---|---:|---|---:|---:|---:|
| 0 | 1 | `(0,6,7,8,9,10)` | 6 | 2 | 8 |
| 1 | 1 | `(6,7,8,9,10)` | 5 | 0 | 9 |
| 2 | 5 | `(0,6,7,8,9)` | 5 | 2 | 8 |
| 3 | 5 | `(1,6,7,8,9,10)` | 6 | 1 | 9 |
| 4 | 5 | `(1,7,8,9,10)` | 5 | 1 | 9 |
| 5 | 20 | `(1,2,6,8,9,10)` | 6 | 2 | 8 |

**Todas las órbitas son homogéneas en `(w(S), τ₃)`**; la partición `26/11`
es entera bajo `S_5`: `26 = 1 + 5 + 20` (órbitas 0,2,5) y
`11 = 1 + 5 + 5` (órbitas 1,3,4). No hay colapso ni mezcla entre estratos:
la geometría de `S_5` refina exactamente el separador `w(S)=2` vs `≤1`.

### 18.3 Ley de saturación del cubrimiento 3-fold (`corte_8c_ley_saturacion.py/json`)

**Teorema empírico (verificado exhaustivamente, 0 violaciones en 53 244
subconjuntos y 4 testigos):** sea `W*(E)` el conjunto de cubrimientos 3-fold
óptimos (suma `τ_3(E)`) y `m(S) = max_{w∈W*(E)} w(S)`. Para **todo**
`∅ ≠ S ⊆ V`:

    τ₃(E ∪ {S}) = min( 9,  τ₃(E) + max(0, 3 − m(S)) ).

El tope `9` es la cota universal `T×T` con `τ=3`. Verificación exhaustiva:

| testigo | n | m | τ₃ | \#cubrimientos óptimos | S probados | violaciones |
|---|---:|---:|---:|---:|---:|---:|
| `E7` único | 11 | 15 | 7 | 1 | 2 047 | **0** |
| `E8` múltiple | 11 | 16 | 8 | 5 | 2 047 | **0** |
| `D3` n14, único | 14 | 18 | 6 | 1 | 16 383 | **0** |
| `D3` n15, único | 15 | 18 | 6 | 1 | 32 767 | **0** |

Lo que antes era el "separador `26/11`" y la "excepción `w=0`" de §17.2 es
solo la rebanada `w∈{0,1,2}` de esta ley: `w=2→+1`, `w≤1→+2`, cortada por
el tope `9`. Las capas definidas por `m(S)=0,1,2,≥3` dan la escalera
`τ₃ = 9, 8, 7, 6` (para `s=6`), `9, 9, 8, 7` (`s=7`) y `9, 9, 9, 8` (`s=8`).

### 18.4 La ley en `t` general: falla en `t=2` (`corte_8e_ley_general_t.py/json`)

Sobre la órbita `τ=2` de 8a (`m=15, n=12, τ_box=4=τ²`) se prueba la versión
con tope dependiente del transversal actual:

    τ_t(E ∪ {S}) = min( t·τ_h(E ∪ {S}),  τ_t(E) + max(0, t − m(S)) ).

- **`t=3`: exacta (0/4 095 violaciones).** Aun con `τ(E)=2`, el tope
  efectivo es `9` cuando `τ_h(E∪S)` sube a `3`; `τ_3` recorre `6..9`.
- **`t=2`: falla 704/4 095**, todas en la celda `(τ_h=3, m=0)`, que se parten
  en `τ_2=5` (704) y `τ_2=6` (319). La escisión no es de tamaño ni de
  "golpea todas las aristas" (solo 128 de 704); es un fenómeno de
  estructura fina que queda como camino abierto.

Conclusión: la ley de saturación con tope `9` es específica de la capa
3-fold (`t=3`), no un teorema automático para todo `t`.

### 18.5 Firmas de familia de las 10 clases `S_7` 4-uniformes (`corte_8d_firmas_4uniforme.py/json`)

Para cada clase canónica de 7c (`n=7, m=17`) se calcula `Aut(E)`, invariantes
base y el espectro de deleción de `τ` y `τ_3`:

- **Las 10 clases comparten base `(τ,τ_3,τ_box,D) = (3,6,7,1)`** y **el
  borrado de cualquier arista conserva `τ_3=6`** (17/17 por clase).
- El borrado de una arista puede bajar `τ` a `2`: ocurre en `2`, `3` o `4`
  aristas según la clase; `Aut(E)` toma valores `1, 2, 4`.
- Las 10 clases `S_7` colapsan a **7 familias de firma**
  (`Aut`, grados, espectro de deleción): `[0,2,7]`, `[6,8]` y cinco
  singleton — **`E17` (clase 2) vive en la familia triple `[0,2,7]`** con
  `Aut=1`, grados `[9,9,9,10,10,10,11]`, 3 aristas críticas para `τ`.
- La heterogeneidad de §17.3 se ordena: no hay órbita única, pero sí una
  familia dominante (3 de 10 clases) con los mismos invariantes de borrado
  que `E17`.

### 18.6 Lectura y caminos abiertos

1. **La ley de saturación es el invariante central de Fase 8:** un solo
   enunciado (`τ₃ = min(9, τ₃ + (3−m(S))₊)`) unifica el separador `26/11`,
   la excepción `w=0`, la multiplicidad de cubrimientos (`m(S)` = máximo
   sobre `W*`) y las capas `τ₃=6,7,8`, con verificación exhaustiva.
2. **Dos cotas `T×T` visibles en la escalera:** `τ_box=4=2²` para las
   órbitas `τ=2` y `τ_box=9=3²` para `τ=3`; la cota `τ_box≤τ²` explicita
   por qué `D=τ_box−τ_3` puede ser negativa fuera del estrato `τ=3`.
3. **Simetría `S_5` = 6 órbitas homogéneas** bajo el separador; la
   subdivisión `26/11` es una propiedad de grupo, no solo de peso.
4. **Fronteras abiertas nuevas:** (i) ¿existe un análogo de la ley de
   saturación para `τ ≥ 4` (la escalera llega a `τ=4, τ_box=10` en `m=20`)?
   (ii) explicar la escisión `τ_2=5` vs `6` en `(τ_h=3,m=0)`; (iii) buscar si
   alguna de las 7 familias 4-uniformes de firma admite un testigo de 16
   aristas (la familia `[0,2,7]` de `E17` es el candidato natural).

## 19. Corte 9: ley min-plus exacta, capa `τ=4` y muro de 16 aristas 4-uniformes

### 19.1 Teorema min-plus del cubrimiento (`corte_9a_minplus.py/json`)

Para todo hipergrafo `E`, umbral `t ≥ 1` y `∅ ≠ S ⊆ V`:

    τ_t(E ∪ {S}) = min_{v ∈ Cov_t(E)} [ sum(v) + max(0, t − v(S)) ],

donde `Cov_t(E) = {v ∈ {0..t}^V : v(e) ≥ t ∀e∈E}`.

Prueba (dos líneas): (≤) dado `v`, subir `v` dentro de `S` hasta `v(S)≥t`
(promediando `t|S|−v(S) ≥ t−v(S)` unidades con tope `t` por coordenada) da un
cubrimiento de `E∪{S}` de suma `sum(v)+max(0,t−v(S))`; (≥) todo cubrimiento de
`E∪{S}` es cubrimiento de `E` con `v(S)≥t`, luego su suma es ≥ RHS.

**La "ley de saturación" de §18.3 es la evaluación de este mínimo sobre el
espectro de cubrimientos de `E`.** Verificación exhaustiva en la órbita
`τ=2` (`n=12`, `t=2`, 4 095 `S`): usando **solo** los 88 cubrimientos de suma
4, 5, 6 (`1 + 12 + 75`), el RHS reproduce exactamente `τ_2(E∪{S})` con
**0 violaciones**.

**Resolución de la escisión `τ_2 = 5` vs `6`:** los **12 cubrimientos de suma
5** son los que la gobiernan:

    τ_2(E ∪ {S}) = 5  ⟺  ∃ v ∈ Cov_5(E) con v(S) ≥ 2;   si no, 6 (vía w_2↑S).

Predice 704/319 y coincide con el valor exacto en los 1 023 `S` (`0`
discrepancias). La escisión del §18.4 no era un misterio estructural: era el
espectro de cubrimientos de suma 5.

**Espectro de cubrimientos `t=3` (conteo por suma):**

| testigo | sumas contadas |
|---|---|
| `E7` (`τ₃=7`) | `7:1, 8:7, 9:47` |
| `E8` (`τ₃=8`) | `8:5, 9:45` |
| `E20` (`τ=4`, `τ₃=6`) | `6:1` (único, `w₆=1^6`) |

El espectro es un invariante nuevo de familia: `E7` y `E8` difieren ya en el
número de cubrimientos óptimos y en los de suma siguiente (`7` vs `5` y
`47` vs `45`).

### 19.2 Capa `τ=4`: el techo 9 sobrevive, pero ya no es `T×T` (`corte_9b_tau4_techo.py/json`)

Sobre `E20` (`m=20`, `n=16`, `τ=4`, `τ_3=6`, `τ_box=10`):

- El cubrimiento 3-fold óptimo es **único**: `w₆ = 1` en `{0..5}`, `0` en los
  10 ceros (suma 6); exhaustivo sobre patrones de suma 6.
- **Los 1 023 subconjuntos no vacíos de los 10 ceros** (`w₆(S)=0`) dan todos
  `(τ_3, τ_h) = (9, 4)`.
- **1 200 subconjuntos aleatorios** de los 16 vértices: `0` violaciones de
  `τ_3(E∪S) = min(9, 6 + max(0, 3 − w₆(S)))`; máximo `τ_3 = 9`, `τ_h = 4`.

**Lectura:** el techo `9` es **`τ_3(E) + t = 6 + 3`**, no `3·τ = 12` (que es
lo que daría `T×T` con `τ=4`). De hecho vale siempre

    τ_t(E ∪ {S}) ≤ τ_t(E) + t

(elevar un cubrimiento óptimo dentro de `S`). Para `E8` (`τ₃=8`) el techo `9`
tampoco sale de `τ_3+t=11`: sale de los 45 cubrimientos de suma 9 del
espectro. El techo efectivo es, por tanto, un invariante del espectro.

### 19.3 Buscador de falsador 16-aristas y dualidad por complemento (`corte_9c_16aristas.py/json`, `corte_9c2_taubox_borrados.py/json`)

Se examinan los **170 borrados** (10 clases `S₇` × 17 aristas):

- **140 borrados** conservan `τ=3` (y `τ_3=6`): en los 140 existe transversal
  de caja de tamaño `≤ 6`; exactamente **`τ_box = 6` en los 140** → `D = 0`.
  Ninguno es falsador.
- **30 borrados** bajan a `τ=2` (con `τ_3=6`; `τ_box ≤ 4`): `D<0`, no
  falsadores.
- **0 falsadores de 16 aristas y 0 indeterminados** en todo el vecindario de
  borrado de las 10 clases. Un falsador de 16, si existe, cae **fuera** de
  las 10 clases `S₇` de 17 aristas. Además el borde es nítido: quitar una
  arista no crítica lleva `D: 1 → 0` exacto, nunca a `D<0`.

**Dualidad por complemento (`4-uniforme ↔ 3-uniforme` en n=7):** el
complemento de cada clase son 17 triples en 7 vértices con:

- **`τ_3 = 7` constante en las 10 clases** (igual a `|V|`),
- **ninguna es intersecante** (18–21 pares de triples disjuntos): por §12.2
  el teorema cerrado 3-uniforme `n≤7` no aplica,
- `τ(E^c) = 3` en las clases `1,5,7,8,9` y `τ(E^c) = 4` en `0,2,3,4,6`
  (no coincide con las 7 familias de firma de §18.5: es un invariante
  independiente que refina).

### 19.4 Lectura y caminos abiertos

1. **Un solo teorema (min-plus) explica todas las leyes numéricas** de
   Fases 7–8: el separador `26/11`, la ley de saturación y la escisión
   `τ_2 = 5/6` (doce cubrimientos de suma 5). El "espectro de cubrimientos"
   (conteo por suma) aparece como el invariante de familia que decide cuál
   es el techo efectivo.
2. **El techo del cubrimiento es `min` sobre espectro**, no una fórmula
   cerrada universal: `9 = τ₃+3` en `E20` (τ=4), `9` vía cubrimientos de
   suma 9 en `E8` (τ₃=8); la cota universal segura es `τ_t(E)+t`.
3. **Muro de 16 aristas refinado:** el vecindario de borrado de las 10
   clases queda en `D=0` exacto; buscar un falsador de 16 exige salir de esas
   clases o un argumento global de imposibilidad.
4. **Preguntas abiertas nuevas:** (i) ¿existe falsador 4-uniforme de 16
   aristas fuera de las 10 clases `S₇` (o se puede descartar globalmente)?
   (ii) ¿qué caracteriza el espectro de cubrimientos (p. ej. `τ_3(E)=6` en
   toda la escalera `K_6^3` con cubrimiento `1^6` único)? (iii) en la
   dualidad por complemento, ¿`τ_3(E)+τ_3(E^c)` obedece una ley en `n=7`
   (`6+7=13=2n−1` en las 10 clases)?

## 20. Corte 10: espectro óptimo en la escalera, capa `τ₃=5` y dualidad por complemento

### 20.1 Espectro de óptimos en las 76 órbitas de la escalera (`corte_10a_espectro_escalera.py/json`)

Se enumeraron todos los cubrimientos 3-fold de suma 6 (`τ₃=6` constante en la
escalera, §18.2) en las 76 órbitas `S₆`:

- `w₆ = (1⁶, 0^z)` está en `W*` en **las 76**; ningún óptimo usa ceros.
- **73 órbitas tienen óptimo único** (todas las de `m=17..20`, 7 de 21 en
  `m=16`, 41 de 43 en `m=15`).
- **Exactamente 3 órbitas tienen `|W*|=2`**, y son **las 3 órbitas con `τ=2`**
  (`m=15`: tamaños `60` y `180`; `m=16`: tamaño `15`). Su segundo óptimo es
  `(3,3)` sobre el par transversal del realizado, `0` en el resto.

En la escalera: `|W*| = 2 ⟺ τ = 2` y `|W*| = 1 ⟺ τ = 3`. El espectro de
óptimos separa exactamente la capa `τ=2` de la capa `τ=3`.

### 20.2 La suma de dualidad en familias aleatorias (`corte_10b2_complemento_ley.py/json`)

225 familias 4-uniformes aleatorias en `n=7` (`m ∈ {12..24}`):

- **130/130 con `τ=3`** dan `(τ₃(E), τ₃(E^c)) = (6, 7)`, suma `13 = 2n−1`.
- Las **7 excepciones** a la suma 13 (6 con suma 11, 1 con 12) tienen todas
  `τ=2` y `τ₃=5` (con `τ₃(E^c) ∈ {6,7}`).

Así, la ley 13 no es universal, pero restringida a `τ=3` se sostenía en toda
la muestra.

### 20.3 Teorema por patrones y la capa `τ₃=5` (`corte_10b3_teorema_patrones.py/json`)

Dos implicaciones ingenuas son **falsas** y su fallo abre una capa nueva:

- **Falla A:** `sum(v)≤5` cubriendo un 4-uniforme **no** fuerza `τ≤2`.
  Fallan **21 patrones**, todos permutaciones de `(0,0,1,1,1,1,1)`. Para cada
  uno, la familia maximal `A_v` = todos los 4-conjuntos con `≥3` elementos en
  un 5-conjunto `S` tiene **`m=25`, `τ=3`, `τ₃=5`, `τ_box=5`, `D=0`**
  (con complemento `τ₃=6`). No hay fallas con suma `≤4`, luego:

    **Capa `τ₃=5`:** `τ(E)=3` y `τ₃(E)=5 ⟺ E ⊆ A_v` para algún 5-conjunto.
    Existen representantes con **11 aristas** (minimización voraz) y el
    complemento da `τ₃=6` (observado en 64 subfamilias: 56 aleatorias +
    8 minimales; conjetura abierta).

- **Falla B y teorema refinado:** `sum(v)≤6` cubriendo `E^c` no fuerza
  `τ≤2`: fallan **567 patrones**, pero para **todos** la familia maximal
  permitida `E_allowed = {e : V\e ∈ A_v}` tiene `(τ, τ₃) = (3, 5)` (nunca
  `τ₃=6`). De ahí:

    **TEOREMA.** Si `E` es 4-uniforme en `n=7` con `τ(E)=3` y `τ₃(E)=6`,
    entonces `τ₃(E^c)=7`. Luego `τ₃(E)+τ₃(E^c)=13 = 2n−1`.

    Prueba: `τ₃(E^c)≤7` por `1⁷`. Si `τ₃(E^c)≤6` hay `v` de suma `≤6`
    cubriendo `C=E^c`. Si `v` no es falla-B, un par `{a,b}` fuera de todo
    triple de `A_v` da `τ(E)≤2`; si es falla-B, `E ⊆ E_allowed(v)` con
    `τ₃=5` da `τ₃(E)≤5`. Contradicción. ∎

- **Estratos de la dualidad (n=7, 4-uniforme, τ=3):**
  `τ₃(E)=6 ⇒ τ₃(Eᶜ)=7` (suma 13, teorema) y `τ₃(E)=5 ⇒ τ₃(Eᶜ)=6`
  (suma 11, conjetura; `E ⊆ A_v`).

### 20.4 `τ_box` del lado complemento (`corte_10b1_complemento_taubox.py/json`)

Para los 10 complementos 3-uniformes (17 triples, **no intersecantes**,
`τ₃=7`):

| `τ(Eᶜ)` | clases | `τ_box(Eᶜ)` | `Dᶜ` |
|---|---|---|---|
| 3 | 1,5,7,8,9 | 9 | 2 |
| 4 | 0,2,3,4,6 | 11 | 4 |

Todos tienen **`Dᶜ > 0`** (2 o 4), aunque son **no intersecantes**: el
fenómeno `D>0` abunda fuera de la clase intersecante (el teorema cerrado
§12.2 solo cubría intersecantes). El ajuste observado es
`τ_box(Eᶜ) = 2 τ(Eᶜ) + 3` (`9` o `11`), con `Dᶜ = 2(τ(Eᶜ)−2)`.

### 20.5 Caminos abiertos

1. **Probar la conjetura de la capa `τ₃=5`:** si `E ⊆ A_v` tiene `τ=3`,
   ¿siempre `τ₃(Eᶜ)=6`? (64/64 observado; falta argumento global.)
2. **Clasificar la capa `τ₃=5`** (subfamilias de `A_v` con `τ=3`):
   mínimo de aristas 11, `τ_box=5` o puede subir; ¿hay `τ_box>5` con
   `τ₃=5` (falsador de `D=1` en otra capa)?
3. **Explicar `τ_box(C)=2τ(C)+3`** en la dualidad por complemento, y
   explorar `D>0` en 3-uniformes no intersecantes (fuera del alcance de
   §12.2).
4. **Falsador 4-uniforme de 16 aristas:** sigue abierto; el vecindario de
   borrado de las 10 clases quedó en `D=0` exacto (§19.3).

## 21. Corte 11: cierre de `τ₃=5`, falsación de `2τ+3` y búsqueda dirigida de 16 aristas

### 21.1 La capa `τ₃=5` queda cerrada (`corte_11a_capa_Av.py/json`)

- **Lema del ancla.** Si `|S|=5` y todo `e ∈ E` cumple `|e∩S|≥3`, entonces
  `|e∩f∩S| ≥ 3+3−5 = 1` para todo `e,f ∈ E`. La diagonal
  `Δ_S = {(s,s): s∈S}` (5 pares) corta todo `e×f`, luego
  **`τ_box(E) ≤ 5 = τ₃(E)` y `D ≤ 0` en toda la capa `τ₃=5`**. Verificado
  sobre los `25×25` pares de aristas de `A_v`: 0 pares sin intersección en `S`.
  No hay falsadores (`D>0`) en esta capa.

- **Conjetura 10b cerrada por certificado MILP.** Para toda `E ⊆ A_v` con
  `τ(E)=3`, `τ₃(Eᶜ)=6`:
  - cota inferior: `E ⊆ A_v ⇒ Eᶜ ⊇ A_vᶜ`, y `τ₃(A_vᶜ)=6` (10b3);
  - cota superior: el MILP de 25 variables binarias (21 restricciones de
    pares + 1464 patrones `v` de suma `≤6`) es **INFACTIBLE** → no existe
    `E ⊆ A_v` con `τ(E)=3` y `τ₃(Eᶜ) ≥ 7`.
  Control: 41/41 subfamilias aleatorias con `τ(E)=3` dan `τ₃(Eᶜ)=6`.
  Luego en la capa: **`τ₃(E)+τ₃(Eᶜ) = 5+6 = 11 = 2n−3`** exacto (caída de 2
  unidades respecto a la suma `2n−1`).

### 21.2 Anatomía de `τ_box` y falsación de `2τ+3` (`corte_11b_anatomia_taubox.py/json`)

En los 10 complementos 3-uniformes de 10b1 se cumplía `τ_box=9` (τ=3, cota
trivial `τ²` ajustada) y `τ_box=11` (τ=4, gana 5 sobre `τ²=16`), lo que
sugería `τ_box = 2τ+3`. Dos casos extremos en `n=7` (MILP exacto, `status=0`):

| caso | `m` | `τ` | `τ₃` | `τ_box` | `2τ+3` | `τ²` | `D=τ_box−τ₃` |
|---|---|---|---|---|---|---|---|
| `K₇³` (35 triples, no intersecante) | 35 | 5 | 7 | **16** | 13 (falla) | 25 | 9 |
| `K₇⁴` (35 4-conjuntos, complemento) | 35 | 4 | 6 | **7** | 11 (falla) | 16 | **1** |

- **`2τ+3` queda falsada** en `τ=5`: `τ_box(K₇³)=16 ≠ 13` (32 s, óptimo
  exacto). La “ley” era coincidencia en los dos únicos puntos `{3,4}`.
- **`K₇⁴` es un falsador nuevo con `τ=4`**: `τ₃=6`, `τ_box=7`, `D=1`,
  cota trivial `τ_box≤7` por la diagonal completa (dos 4-conjuntos en 7
  siempre se cortan). Fuera de las 10 clases de `S₇` y con 35 aristas.
- **Lectura reforzada de la dualidad:** en la prueba de 10b3 la hipótesis
  usada es `τ(E)≥3`, no `τ(E)=3`: si `τ₃(Eᶜ)≤6` y `v` no es falla-B entonces
  `τ(E)≤2`, contradicción; si es falla-B, `τ₃(E)≤5`. Luego
  **`τ(E)≥3` y `τ₃(E)=6 ⇒ τ₃(Eᶜ)=7`**. `K₇⁴` lo instancia (`τ=4`,
  `τ₃(E)=6`, `τ₃(Eᶜ)=τ₃(K₇³)=7`, suma 13).
- El par complementario `K₇⁴ / K₇³` da `τ_box=7` frente a `16`: la brecha
  de caja no es simétrica bajo complemento (7 vs 16), y `D` tampoco
  (1 vs 9).

### 21.3 Búsqueda dirigida de falsador de 16 aristas (`corte_11c_busqueda_16.py/json`)

Candidatos: 4 trabajadores; `(R)` 16 aristas aleatorias con rechazo hasta
`τ=3`, y `(S)` vecindario de las 10 clases: `1-swap` de arista (17 aristas)
y borrado (16). Total 52 candidatos:

- 6 descartados (`τ≠3`),
- **46 con `τ=3`, `τ₃=6`** (capa `τ₃=6`, fuera de `A_v`),
- **46/46 con `τ_box ≤ 6` factible** (MILP de factibilidad, 0 timeouts).

**0 falsadores, 0 indeterminados.** La obstrucción registrada: toda la
muestra de 16 aristas con `τ=3, τ₃=6` (aleatorias + swap-borrado de clases)
tiene `τ_box ≤ 6`. El falsador `K₇⁴` (35 aristas) muestra que `D=1` existe
en `τ=4`; la pregunta de si un `m=16` puede tener `D≥1` sigue abierta.

### 21.4 Proyección: dimensiones operativas y conexiones transversales

- **Suma dual como ley de conservación con dos regímenes:** `τ₃(E)+τ₃(Eᶜ)`
  vale `2n−1=13` cuando `τ₃(E)=6` (`τ(E)≥3`, teorema de patrones) y
  `2n−3=11` cuando `E ⊆ A_v` (ancla de 5 vértices, 11a). Pasos de
  conservación → útil como lectura de *resource allocation* (cobertura de
  red vs. complemento) y de códigos/verificación (ancla/hub vs. malla).
- **`D` como indicador de no-intersección genérica:** `τ_box−τ_3` es `≤0`
  en capas ancladas (`A_v`, `D=0`) y `>0` en mallas distribuidas; los 10
  complementos no intersecantes dan `Dᶜ=2,4`; `K₇³` da `D=9`; `K₇⁴` da
  `D=1`. Candidato a invariante de “distribución vs. concentración”.
- **Salto de complemento no simétrico:** `K₇⁴ ↦ 7`, `K₇³ ↦ 16` muestra que
  `τ_box` no es una función del complemento; el par dual `(τ_box, τ₃)`
  diferencia lados.
- **Siguientes dimensiones a explorar (propuestas, no ejecutadas):**
  `n=8` con `τ₃=6`/`7` para ver si la suma dual sigue en `2n−1` o aparece
  otro régimen; falsador `τ=4` con `m` menor que 35; caracterización de
  `K₇³` (`τ_box=16`) como construcción óptima de caja no intersecante.

---

## 22. Corte 12: rigidez de `K₇⁴`, anatomía Zarankiewicz de `K₇³` y sonda de suma dual en `n=8`

### 22.1 Rigidez de `τ=4` en 4-uniformes `n=7` (`corte_12a_ablacion_K74.py/json`)

- **Lema de rigidez (demostrado y verificado).** Si `E` es 4-uniforme en `[7]`
  con `τ(E)=4`, entonces `E = K₇⁴` (`m=35`). Prueba: `τ(E)≥4` exige que
  ningún 3-conjunto `T` corte `E`; el único 4-conjunto disjunto de `T` es
  `[7]\T`, y los 35 triples dan biyectivamente los 35 4-conjuntos.
  Verificado: `35/35` deleciones simples tienen `τ=3` (testigo `T=[7]\e`),
  y `min m con τ=4` es `35`. **No existe `m<35` con `τ=4`**: el punto 1 de
  Fase 12 se cierra por la negativa (el estrato `τ=4` es un punto aislado).

- **Ablación con `τ₃=6` y `D=1`.** El borrado de una arista de `K₇⁴` baja
  `τ` a `3` pero conserva `(τ₃, τ_box, D) = (6, 7, 1)` (las 35 deleciones
  son `S₇`-isomorfas). La cadena de 18 borrados `K₇⁴ → … → E17` (§15.3)
  mantiene `(τ₃, τ_box, D) = (6, 7, 1)` por monotonía (`E17 ⊆ E ⊆ K₇⁴`,
  techos `τ₃≤τ₃(K₇⁴)=6`, `τ_box≤7` por la diagonal) hasta `m=17`.

  | nivel | `m` | `τ` | `τ₃` | `τ_box` | `D` |
  |---|---|---|---|---|---|
  | `K₇⁴` | 35 | 4 | 6 | 7 | 1 |
  | borrado simple (rep.) | 34 | 3 | 6 | 7 | 1 |
  | `E17` (§15.3) | 17 | 3 | 6 | 7 | 1 |
  | deleciones de `E17` | 16 | 3 (14) / 2 (3) | 6 | 6 / 4 | 0 / −2 |

- **Colapso en `17 → 16`.** Las 17 deleciones simples de `E17` se resuelven
  exactas: `14` dan `(τ, τ₃, τ_box, D) = (3, 6, 6, 0)` y `3` dan
  `(2, 6, 4, −2)`; **`0/17` conservan `D>0`**. El borde `D=1 → D≤0` es
  nítido en este testigo y coincide con el muro muestral de §21.3.

### 22.2 Anatomía de `K₇³`: identidad Zarankiewicz y perfil forzado (`corte_12b_anatomia_K73.py/json`)

- **Reformulación exacta.** `B ⊆ [7]×[7]` corta todo `e×f` (`e,f` triples)
  sii el dígrafo de arcos `B` cumple `|N⁺(e)| ≥ 5` para toda terna `e`
  (pues `f` recorre todas las ternas y `[7]\N⁺(e)` no puede contener una).
  Con `A_i = [7]\N⁺(i)` (ceros de la fila `i`), equivale a que **toda terna
  `T ⊆ [7]` esté contenida en a lo sumo `2` de los `A_i`**; en la matriz
  `Z = 1 − B`, `Z` no tiene ningún submatriz `3×3` todo-uno. Por tanto

  $$\tau_{\text{box}}(K_7^3) = 49 - z(7,7;3,3), \qquad z(7,7;3,3)=33.$$

  (MILP exacto: `τ_box=16`, `status=0`; `49−16=33`.) Es el número de
  Zarankiewicz bipartito `z(7,7;3,3)`, misma familia que el defecto de
  Zarankiewicz de §11.

- **Perfil de grados forzado (certificado por cota + MILP).** De
  `Σ|A_i| = 33` y la cota de cubos
  `Σ_i C(|A_i|,3) = Σ_T #{i: T⊆A_i} ≤ 2·C(7,3) = 70` se desprenden
  exactamente **7 perfiles** de grado de salida. El MILP de factibilidad
  por perfil da: **solo `(1,2,2,2,3,3,3)` es factible** (`status=0`); los
  otros 6 son `INFACTIBLE` (`status=2`):

  | perfil de salida | cubos `ΣC(|A_i|,3)` | MILP |
  |---|---|---|
  | `(2,2,2,2,2,3,3)` | 58 | infactible |
  | `(2,2,2,2,2,2,4)` | 61 | infactible |
  | `(1,2,2,2,3,3,3)` | 62 | **factible** |
  | `(1,2,2,2,2,3,4)` | 65 | infactible |
  | `(1,1,2,3,3,3,3)` | 66 | infactible |
  | `(1,1,2,2,3,3,4)` | 69 | infactible |
  | `(1,2,2,2,2,2,5)` | 70 | infactible |

  Todos los óptimos tienen `(out_profile, in_profile) = (1,2,2,2,3,3,3)`
  (el de entrada por simetría de trasposición). El vértice de grado `1`
  puede tener su único arco en la diagonal (`7/48` muestras) o fuera de
  ella (`41/48`); no es un invariante.

- **La diagonal no es invariante.** El espectro de `diag = #{i:(i,i)∈B}`
  entre los óptimos es **todo `0..7`** (8 MILP de factibilidad, todos
  `status=0`): ni la diagonal completa (7 pares) ni la ausencia total de
  pares diagonales están prohibidas.

- **Fragmentación `S₇` de los óptimos.** `48/48` muestras (objetivos
  aleatorios con `Σx=16`, 3 trabajadores × 16) son óptimos exactos y caen
  en **48 órbitas `S₇` distintas**, todas con `|Aut|=1` (órbitas de tamaño
  `5040`); el óptimo determinista que devuelve el MILP en esta fase tiene
  `|Aut|=2` (`diag=5`). No hay órbita única ni tipo reducido de óptimo.

- **Los tres niveles `τ_c = 3 → 4 → 5`.** Complementos 3-uniformes de 17
  triples de las clases 1 y 0 de §20.4, recalculados frescos:

  | nivel | `τ` | `τ₃` | `τ_box` | `D` | perfil de salida | estructura óptima |
  |---|---|---|---|---|---|---|
  | clase 1 (comp.) | 3 | 7 | **9** | 2 | `(0⁴,3³)` | cuadrado `T×T`, `|T|=3` (`diag=3`) |
  | clase 0 (comp.) | 4 | 7 | **11** | 4 | `(1¹,1¹,1¹,2⁴)` | dígrafo irregular (`diag=3`) |
  | `K₇³` | 5 | 7 | **16** | 9 | `(1,2,2,2,3,3,3)` | extremal Zarankiewicz (`z=33`) |

  El salto `9 → 11 → 16` no es lineal (`2τ+3` falla en `τ=5`): `9=τ²` es
  el cuadrado transversal×transversal; `11` es una construcción irregular
  que gana 5 sobre `τ²=16`; `16 = 49 − z(7,7;3,3)` es el techo bipartito
  cuando la condición pasa de "evitar 17 ternas" a "toda terna en ≤2
  filas de `Z`".

### 22.3 Sonda acotada en `n=8`: la suma dual cambia de techo (`corte_12c_sonda_n8.py/json`)

- **Cota exacta.** `τ₃(K₈⁴)=7` (MILP; testigo `v=(0,1,1,1,1,1,1,1)`, suma
  7, todo 4-conjunto pesa 3 o 4). Por monotonía `τ₃(E) ≤ 7` para toda
  familia 4-uniforme en `[8]`, y como el complemento de un 4-conjunto en
  `[8]` vuelve a ser 4-conjunto, `Eᶜ` también es 4-uniforme. Luego

  $$\tau_3(E)+\tau_3(E^c) \le 14 < 15 = 2n-1.$$

  **El régimen `2n−1=15` de `n=7` es imposible en `n=8` 4-uniforme**
  (en `n=7` el complemento cambiaba la uniformidad `4↔3` y permitía
  `6+7=13`; en `n=8` ambos lados quedan topados a `n−1=7`).

- **Muestra aleatoria (`1510` familias: barrido `m=6..68`, frontera
  `m=8..30` con 50 por `m`, y `60` extra en `m=35`)**:

  | suma | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
  |---|---|---|---|---|---|---|---|---|---|
  | frec. | 1 | 5 | 2 | 32 | 25 | 436 | 14 | **995** | **0** |

- **Condicionado a `τ(E)≥3` (`1104/1510`)**: sumas `{12:95, 13:14, 14:995}`;
  pares `(τ₃,τ₃ᶜ)` ∈ `{(6,6):95, (6,7):10, (7,6):4, (7,7):995}`. En
  particular `τ≥3, τ₃=6` (`105` casos) da `τ₃ᶜ ∈ {6:95, 7:10}`: **no hay
  teorema análogo a §20.3** (`τ₃ᶜ=7` no es forzado). Los `14` casos de suma
  `13` son todos la frontera mixta `(τ,τ_c)=(3,3)` con
  `(τ₃,τ₃ᶜ) ∈ {(6,7):10, (7,6):4}`; los `25` casos de suma `11` son
  `τ=τ_c=2` con `(τ₃,τ₃ᶜ) ∈ {(5,6):15, (6,5):10}`; todo `τ=4` de la
  muestra cae en `(7,7)=14`.

- **Estructuradas** (`estrella:9`, `Av(S4):8`, `Av(S5):10`, `Av(S6):12`,
  `K6⁴:8`, `K7⁴:9`, `trozo 3/3:14`) y `168` subfamilias aleatorias de
  ellas (`sumas 6..12`, sin `13/14`). **Veredicto:** en `n=8` los dos
  regímenes de `n=7` no se reproducen; el techo es `14=2n−2` (dominante,
  ambos `τ₃=7`), `13=2n−3` sobrevive solo como frontera mixta `(6,7)`,
  `11` aparece únicamente en la capa `τ=2`, y `15` queda excluido por cota.

### 22.4 Lectura transversal y conexiones nuevas

- **Zarankiewicz bipartito como motor de la capa no intersecante:** la
  identidad `τ_box(K_n^k) = n² − z(n,n;k,k)` (verificada aquí para
  `(7,3)`) conecta la caja de `costura_dag` con Kővári–Sós–Turán y con el
  defecto de Zarankiewicz de §11 (`K_n`). La cota de cubos y el perfil
  forzado de `K₇³` son el análogo bipartito de la "ley de espectro" de §19.
- **Conservación dual con techo por uniformidad:** cambiar `n=7 → 8` en
  4-uniformes cambia el techo `2n−1 → 2n−2` porque el complemento deja de
  cambiar la uniformidad (`4→3` vs `4→4`). Es la misma lección de "cuando
  cambia la variable correcta, el techo se fija" que `H_CASCADA_TECHO` y
  la ley `p_±*` de `Puente 1o`.
- **Fronteras abiertas (propuestas):** (i) certificar
  `z(7,7;3,3)=33` y calcular `z(8,8;4,4)` para predecir si existe un
  análogo `τ_box(K₈⁴)=64−z(8,8;4,4)` (candidato a salto no lineal
  `16 → ?`); (ii) sub-familias `K₈⁴` con `τ=4` (análogo de 12a) para ver
  si reaparece rigidez tipo `K₇⁴`; (iii) ¿hay `τ₃(E)+τ₃(Eᶜ)=13` con
  `τ(E)=4` en `n=8` o el máximo con `τ≥4` es siempre `14`? (iv) prueba
  estructural del perfil forzado `(1,2,2,2,3,3,3)` en `K₇³` sin MILP
  (cuenta de cubos + saturación de ternas).

---

## 23. Corte 13: órbita bipartita única de `z(7,7;3,3)`, `z(8,8;4,4)=51` (`τ_box(K₈⁴)=13`) y teorema de la suma mixta en `n=8`

### 23.1 Reclasificación bajo `S₇ × S₇` (`corte_13a_reclasifica_bipartita.py/json`)

- **Simetría real del problema bipartito.** El grafo bipartito `Z = 1 − B`
  sin `K_{3,3}` es invariante bajo `S₇ × S₇` (filas y columnas por
  separado); la diagonal solo es invariante bajo la diagonal
  `S₇ ⊂ S₇ × S₇`.
- **Colapso total.** Los `49` objetos de §22.2 (`48` muestras + óptimo
  determinista), que eran `49` órbitas `S₇` distintas, son **una sola
  órbita `S₇ × S₇`**:

  | propiedad | valor |
  |---|---|
  | órbita `S₇ × S₇` | **1** |
  | `|Aut_{S₇×S₇}|` | **6** (`≅ S₃`, no diagonal) |
  | tamaño de órbita | `5040² / 6 = 4.233.600` |
  | representante canónico (columnas) | `(1, 6, 24, 42, 52, 76, 96)` |
  | estructura | arco aislado `(0,0)` + bloque `6×6` de `15` unos, perfiles `(2,2,2,3,3,3)` en filas y columnas |
  | diagonal del representante | `5` |
  | espectro diagonal de la órbita | `0..7` (todos realizables) |
  | órbitas `S₇` dentro de la órbita bipartita | **870** (Burnside: `(1/|Aut|)·Σ_λ z_λ·K(λ)`) |

  `12b` veía `49` de las `870` órbitas `S₇` de la misma configuración
  extremal; la diagonal no es invariante porque permutar filas y columnas
  por separado barre `0..7` dentro de la órbita única. Es la
  **configuración extremal única** de `z(7,7;3,3)=33` salvo isomorfismo
  bipartito.

### 23.2 `z(8,8;4,4) = 51` y `τ_box(K₈⁴) = 13` (`corte_13b_zarankiewicz_K84.py/json`)

- **Cota KST sola → 52 (dos perfiles):** `Σ_i C(d_i,4) ≤ 3·C(8,4) = 210`
  admite como máximo suma `52` con `(7,7,7,7,7,6,6,5)` o
  `(7,7,7,7,6,6,6,6)`; ambos tienen top-4 `= 28`.
- **Cota top-4 → 51:** para cuatro filas, `|∩| ≥ Σd_i − 24`, así que no
  `K_{4,4}` exige `d₁+d₂+d₃+d₄ ≤ 27`. Ambos perfiles de 52 violan
  top-4 (`4` filas de grado `7` en `8` columnas comparten `≥4` columnas).
  El máximo permitido baja a **51**, con perfiles `(8,7,6⁶)` y
  `(7,7,7,6⁵)`.
- **MILP exacto:**
  - `(7^4, 6^4)` en `Z`: **INFACTIBLE** (`status=2`, `6.6 s`).
  - `(7,7,7,6,6,6,6,6)`: **FACTIBLE** (`status=0`, `0.9 s`), `Z` de `51`
    unos, `0` submatrices `4×4` todo-uno; `B = 1 − Z` tiene `13` pares,
    perfil de filas `(1,1,1,2,2,2,2,2)`, y corta `4900/4900` pares `e×f`.
  - `τ(K₈⁴)=5`, `τ₃(K₈⁴)=7` (testigo `(0,1,1,1,1,1,1,1)`).

  $$\boxed{z(8,8;4,4)=51,\qquad \tau_{\text{box}}(K_8^4)=64-51=13.}$$

  El salto desde `K₇³` (`τ_box=16`) es `16 → 13`; la cota KST sola daba
  `τ_box ≥ 12` y queda apretada a `13` por la obstrucción top-4.

### 23.3 Rigidez `τ=4` con `m=14` (SQS(8)) y teorema de la suma mixta (`corte_13c_rigidez_mixta_n8.py/json`)

- **Ley general de la rigidez.** Para `E ⊆ C([n],k)`, `τ(E)=n−k+1` ⇔
  `E=K_n^k` (cada `(n−k)`-conjunto `T` exige su único `k`-conjunto
  disjunto `[n]\T`). En `n=8, k=4` la rigidez se desplaza a **`τ=5`**
  (`E=K₈⁴`; las `70` deleciones simples dan `τ=4`), y `τ=4` tiene
  colchón.
- **Mínimo `m` con `τ=4`:** `τ(E)≥4 ⇔ comp(E)` cubre las `56` ternas. El
  MILP de cobertura mínima da **`C(8,4,3)=14`**, con cubierta exacta (cada
  terna una vez) = **SQS(8)** complemento-cerrado (planos afines de
  `AG(3,2)`). `E14` (complementos de los 14 bloques, que coinciden con los
  bloques):

  | familia | `m` | `τ` | `τ₃` | `τ_box` | `D` | suma dual `τ₃+τ₃ᶜ` |
  |---|---|---|---|---|---|---|
  | `E14` (SQS(8)) | 14 | 4 | 7 | **8** | 1 | 14 |
  | `E14^c` | 14 | 4 | 7 | 8 | 1 | 14 |
  | `K₈⁴` | 70 | 5 | 7 | **13** | 6 | — |

  Las `14` deleciones simples de `E14` dan todas `τ=3` ⇒ colapso abrupto
  en `m_min − 1 = 13`.
- **Cadena de ablación `K₈⁴ (70) → E14 (14)`:** toda `E` con
  `E14 ⊆ E ⊊ K₈⁴` tiene `τ=4` (monotonía + rigidez `τ=5`). A lo largo de
  la cadena `τ₃=7` es constante (extremos `7,7`), pero **`τ_box` no es
  estable: `8 → 13` y `D: 1 → 6`** (contraste con la cadena de `12a`,
  donde `τ_box=7` era constante).
- **`H_MIXTA_13_N8` → teorema (certificado finito + monotonía).**
  Clasificación exhaustiva de los `1428` vectores de peso `w ∈ {0..3}⁸`
  con `Σw=6` (`Σw<6` se extiende a `Σw=6`), con
  `E_w = {e: w(e)≥3}`:

  | clase | patrones `w` | nº vectores | `|E_w|` | `τ₃(E_w)` | `τ₃(comp(E_w))` |
  |---|---|---|---|---|---|
  | `S6a`: `comp(E_w)` cobertor | `(1⁶,0²)` | 28 | 55 | 6 | 6 |
  | `S6b`: `E_w` cobertor | `(3,3,0⁶)` | 28 | 55 | 6 | 6 |
  |  | `(3,2,1,0⁵)` | 336 | 45 | 6 | 6 |
  |  | `(3,1,1,1,0⁴)` | 280 | 39 | 6 | 6 |

  Si `τ(E)=4` y `τ₃(E)≤6`, entonces `E ⊆ E_w` y `comp(E)` cobertor ⇒
  `w ∈ S6a` ⇒ `comp(E) ⊆ comp(E_w)` con `τ₃≤6`. Si `τ₃(Eᶜ)≤6`, con
  `F=Eᶜ` cobertor, `F ⊆ E_w` ⇒ `w ∈ S6b` ⇒ `E=comp(F) ⊆ comp(E_w)` con
  `τ₃≤6`. Por tanto, con `τ(E)=4`:

  $$\tau_3(E)+\tau_3(E^c)\in\{14\}\ \text{(ambos 7)}\quad\text{o}\quad \le 12\ \text{(ambos}\le 6\text{)};\qquad \textbf{nunca }13.$$

  Muestreo dirigido de `169` familias `τ=4` (`64` supersets de `E14`,
  `24` rechazo, `20` subfamilias de `Av6`, `1` `Av6`, `60` `comp` de
  coberturas en `F0`): `{14:148, 12:21, 13:0}`. La suma dual `13` queda
  confinada a la capa `τ≤3` (`12c`: todos con `(τ,τ_c)=(3,3)`).

### 23.4 Lectura transversal y aperturas

- **Simetría vs. etiquetado:** separar el grupo real (`S₇×S₇`) de la
  diagonal explica a la vez la no-invarianza de la diagonal y el colapso
  `49 → 1` (una sola configuración extremal bipartita con `870` órbitas
  `S₇`). El mismo gesto conviene en `K₈⁴` (`S₈×S₈`).
- **Frontera par/impar:** `n=2k−1` es rígido en `τ=k` (único `K_n^k`),
  `n=2k` es rígido en `τ=k+1` y libera `τ=k` con
  `m_min = C(8,4,3)=14` (SQS(8)); los dos lectores (`τ` y `τ₃`) ganan
  holgura al cruzar a par y el techo dual baja `2n−1 → 2n−2`,
  desapareciendo la frontera `13` de la capa `τ=4`.
- **Conexiones:** Zarankiewicz bipartito / KST; sistemas de Steiner
  `SQS(8)` = planos de `AG(3,2)`; arrays de cobertura; certificados finitos
  de pesos (`τ₃` como cubrimiento entero de peso 3). La cota top-4 es una
  versión de unión de KST que sí aprieta.
- **Frentes abiertos (propuesta Fase 14):** (i) clasificar todos los
  óptimos de `τ_box(K₈⁴)=13` bajo `S₈×S₈` (órbitas, `Aut`, espectro
  diagonal `0..8`, ¿órbita única?); (ii) `z(8,8;3,3)` / `z(9,9;4,4)` y la
  familia `τ_box(K_n^k)=n²−z(n,n;k,k)` para umbrales pares/impares;
  (iii) `n=9`, complemento `4↔5` (uniformidad mixta) y techo de suma dual;
  (iv) prueba sin MILP del perfil forzado `(1,2,2,2,3,3,3)` en `K₇³` y de
  la clasificación `S6a/S6b` (por bloques `6×6`).

---

## 24. Corte 14: órbita única `S₈×S₈` de `z(8,8;4,4)=51` y prueba combinatoria de `S6a/S6b`

### 24.1 Teorema de estructura y unicidad (`corte_14a_orbitas_K84.py/json`)

**Enunciado.** Toda matriz binaria `Z` de `8×8` con `51` unos y sin
`4×4` todo-uno es equivalente bajo `S₈ × S₈` a la forma en bloques

| bloque | tamano | contenido |
|---|---|---|
| `Z[A,S]` | `3×5` | todo unos |
| `Z[A,T]` | `3×3` | `J_3 − P` (`P` permutación) |
| `Z[B,T]` | `5×3` | todo unos |
| `Z[B,S]` | `5×5` | `J_5 − N(C_5)`: los ceros son las `5` aristas de un 5-ciclo en `S` |

donde `A` son las `3` filas de grado `7`, `B` las `5` de grado `6`, `S`
las `5` columnas de grado `6` y `T` las `3` de grado `7`. En consecuencia:

- `z(8,8;4,4)=51` tiene **una única órbita `S₈ × S₈`**;
- `|Aut_{S₈×S₈}| = |S₃|·|D₁₀| = 6·10 = 60` y la órbita tiene
  `(8!)² / 60 = 27.095.040` matrices;
- el representante canónico (columnas ordenadas) es
  `(63, 95, 175, 215, 231, 251, 253, 254)`; en él los ceros de `Z[A,T]`
  son `(0,7),(1,6),(2,5)` y el `C_5` de `Z[B,S]` tiene aristas
  `{3,4},{2,4},{1,3},{0,2},{0,1}` (ciclo `0–2–4–3–1–0`).

**Prueba estructural (sin MILP).**

1. *Perfiles.* Las cotas KST + top-4 de `13b` dejan solo dos perfiles de
   fila para suma `51`: `(7,7,7,6,6,6,6,6)` y `(8,7,6,6,6,6,6,6)`. El
   segundo es infactible: si `r₀` es la fila todo-unos y `r₁` la de grado
   `7` que falta a la columna `a`, entonces para cualesquiera dos de las
   seis filas de grado `6`, con pares faltantes `Q_i,Q_j`, las cuatro
   filas `r₀,r₁,r_i,r_j` tienen intersección
   `[8] \ ({a} ∪ Q_i ∪ Q_j)`; no ser `K_{4,4}` exige
   `|{a}∪Q_i∪Q_j| ≥ 5`, de modo que `Q_i,Q_j` son disjuntos y evitan `a`.
   Cuatro de esos pares ya exigirían `8` columnas distintas entre las `7`
   restantes. Por transposición, filas y columnas tienen perfil
   `(7³,6⁵)`.
2. *Bloques forzados.* Sea `S` la intersección de las `3` filas de grado
   `7` (`A`). Como cada una falla en una columna, `|S| ≥ 5`. Toda fila de
   grado `6` (`r ∈ B`) cumple `|supp(r) ∩ S| ≤ 3` (si no, junto a `A`
   daría un `4×4` todo-uno). Como `|supp(r)| = 6` y `|[8]\S| ≤ 3`, debe
   cumplirse `|S|=5`, `|supp(r)∩S|=3` y `T=[8]\S ⊆ supp(r)` para toda
   `r∈B`. Luego `T` son las `3` columnas de grado `7`, `Z[A,S]=J`,
   `Z[A,T]=J_3−P`, `Z[B,T]=J`, y cada columna de `S` recibe `3` unos de
   `B` (pues su grado total es `6` y ya tiene los `3` de `A`).
3. *Cierre `C_5`.* Los `3`-subconjuntos `B_i ⊂ S` de las `5` filas bajas
   son cinco bloques distintos con cada punto de `S` en exactamente `3`
   de ellos. Sus complementos en `S` son cinco pares que forman un grafo
   simple `2`-regular de `5` vértices y `5` aristas: necesariamente un
   `5`-ciclo `C_5`, único salvo isomorfismo. (Las condiciones de no
   `K_{4,4}` entre filas bajas — intersección de `4` bloques vacía y de
   `3` bloques a lo sumo `1` — se satisfacen automáticamente para los
   complementos de `C_5`.)
4. *Aut y órbita.* El acoplamiento `A↔T` viene dado por `P` (`S₃`, orden
   `6`) y el bloque `Z[B,S]=J−N(C_5)` tiene exactamente los `10`
   automorfismos bipartitos de la incidencia de `C_5` (`D₁₀`); de ahí
   `|Aut|=60`, `|S₈×S₈|/60 = 27.095.040` y unicidad de la órbita.

**Muestreo corroborante.** `corte_14a` ejecuta `12` semillas MILP con
objetivos lineales aleatorios (perfil de filas fijo, `sum z=51`, `4900`
restricciones `4×4`) más la matriz `Z51` de `13b`: las `13` dan el mismo
canon, `|Aut|=60` y la estructura en bloques anterior. En el barrido
exploratorio previo se sumaron `8 + 46` muestras MILP exitosas (con `2`
timeouts de `48`); todas caen en la misma órbita. El falsador de
`H_ORBITA_K84` (más de `5` órbitas `S₈×S₈` en ~50 muestras) no se activa;
además queda descartado estructuralmente por la prueba anterior.

**Espectro diagonal.** En la órbita `S₈×S₈` única de `Z`, la diagonal
`#{i: Z_{i,π(i)}=1}` recorre `0..8` (conteos sobre `8! = 40.320`
permutaciones: `0:2, 1:15, 2:101, 3:539, 4:2.085, 5:5.933, 6:11.375,
7:13.209, 8:7.061`). De nuevo la diagonal no es invariante, como en `13a`.

### 24.2 Prueba corta sin MILP de `S6a/S6b` (`corte_14b_prueba_S6.py/json`)

Se reemplaza la enumeración de los `1428` pesos `w ∈ {0..3}⁸`, `Σw=6`,
por el siguiente argumento de patrones. Los `7` patrones de peso posibles
y sus tamaños son:

| patrón de `w` | nº vectores | `S6a` | `S6b` |
|---|---:|---|---|
| `(3,3,0⁶)` | 28 | no | sí |
| `(3,2,1,0⁵)` | 336 | no | sí |
| `(3,1,1,1,0⁴)` | 280 | no | sí |
| `(2,2,2,0⁵)` | 56 | no | no |
| `(2,2,1,1,0⁴)` | 420 | no | no |
| `(2,1,1,1,1,0³)` | 280 | no | no |
| `(1⁶,0²)` | 28 | **sí** | no |
| **total** | **1428** | **28** | **644** |

**Caracterización.** Con `E_w = {e ∈ C([8],4) : w(e) ≥ 3}`:

- `comp(E_w)` cubre las `56` ternas `⇔` para toda terna `T`,
  `w(T) + min_{x∉T} w(x) ≤ 3`. Si `w` tiene un `3` o un `2` (patrones
  `(2,2,2)`, `(2,2,1,1)`, `(2,1,1,1,1)`), se elige una terna `T` con suma
  `≥4` que deje un cero fuera; solo `(1⁶,0²)` cumple. Luego
  **`S6a ⇔ (1⁶,0²)`** (`28` vectores).
- `E_w` cubre las `56` ternas `⇔` para toda terna `T`,
  `w(T) + max_{x∉T} w(x) ≥ 3`. Si `max w = 3`, toda terna o contiene el
  vértice de peso `3` o lo deja fuera; si `max w ≤ 2`, con `≥3` ceros se
  toma `T` de tres ceros, y si hay exactamente `2` ceros el único caso es
  `(1⁶,0²)`, donde `T` = dos ceros + un `1` da `1+1=2<3`. Luego
  **`S6b ⇔ max w = 3`** (`644 = 28+336+280` vectores).

**Lema `τ₃(comp(E_w))=6` para todo `w ∈ S6a ∪ S6b`.**

- *Cotas superiores (testigos explícitos):*

  | patrón de `w` | testigo `u` (en el mismo orden) |
  |---|---|
  | `(0,0,1,1,1,1,1,1)` (`S6a`) | `(3,3,0,0,0,0,0,0)` |
  | `(3,3,0,0,0,0,0,0)` | `(0,0,1,1,1,1,1,1)` |
  | `(3,2,1,0,0,0,0,0)` | `(0,0,1,1,1,1,1,1)` |
  | `(3,1,1,1,0,0,0,0)` | `(0,1,1,0,1,1,1,1)` |

  En todos los casos `Σu = 6` y `u(f) ≥ 3` para toda `f ∈ comp(E_w)`
  (comprobado bloque a bloque en `corte_14b`).
- *Cotas inferiores por conteo:*
  - `S6a`: si `a,b` son los ceros de `w`, `comp(E_w)` contiene
    `{a}∪T` y `{b}∪T` para toda terna `T` en `S6 = [8]\{a,b}`. Si `u`
    cubre, `u(a)+m₃ ≥ 3`, `u(b)+m₃ ≥ 3` con `m₃` la suma de los tres
    pesos menores en `S6`; como `m₃ ≤ ½ Σ_{S6} u` (los tres menores no
    superan a los tres mayores), sumando se obtiene
    `u(a)+u(b)+Σ_{S6}u ≥ 6`, es decir `Σu ≥ 6`.
  - `S6b`: si `a` es el vértice de peso `3`, `E_w` contiene todas las
    aristas que pasan por `a`, de modo que `comp(E_w)` contiene todos
    los `4`-conjuntos de `[8]\{a}` (un `K_7^4`). Contando los `35`
    bloques (`3·35=105`) y las `20 = C(6,3)` apariciones por vértice:
    `20 Σ_{v≠a} u(v) ≥ 105`, luego `Σ_{v≠a}u(v) ≥ 6`.
  - *(Verificación mecánica sin MILP: `corte_14b` prueba además por fuerza
    bruta los `1.215` vectores `u ∈ {0..3}⁸` con `Σu ≤ 5`, y ninguno
    cubre `comp(E_w)` para los cuatro patrones relevantes.)*
- *Cierre del teorema de la frontera mixta (`13c`):* si `τ(E)=4` y
  `τ₃(E)≤6`, el testigo `w` de `E` cae en `S6a`, luego `comp(E) ⊆
  comp(E_w)` y `τ₃(Eᶜ) ≤ 6`; si `τ₃(Eᶜ)≤6`, cae en `S6b` y `τ₃(E) ≤ 6`.
  Por tanto con `τ(E)=4` la suma dual es `14` (ambos `7`) o `≤ 12`
  (ambos `≤ 6`), **nunca `13`**.

### 24.3 Estado de cierre

`costura_dag` queda con dos objetos extremales únicos (`z(7,7;3,3)=33` y
`z(8,8;4,4)=51`), el mínimo de rigidez `m_min=14` dado por `SQS(8)`, y el
teorema de la frontera mixta con prueba combinatoria autocontenida
(`S6a/S6b` + lema `τ₃=6` + cotas por conteo). Listo para congelar el
repositorio y someter a Zenodo/ORCID; las extensiones naturales
(`z(8,8;3,3)`, `z(9,9;4,4)`, uniformidad mixta `4↔5` en `n=9`) quedan
fuera de este congelamiento.

---

## 25. Corte 15: tabla de fases Zarankiewicz, techo dual `n+6` y familia de rigidez `n=2k`

### 25.1 Nuevos valores exactos y tabla de fases (`corte_15a_zarankiewicz_fases.py/json`)

Se consolida la identidad exacta `τ_box(K_n^k) = n² − z(n,n;k,k)` y se
calculan valores nuevos por MILP exacto, por cota KST/testigo o tomando
los certificados anteriores de 13a/13b:

| `k` | `n` | `z(n,n;k,k)` | `τ_box(K_n^k)` | fuente |
|---:|---:|---:|---:|---|
| 2 | 3 | 6 | 3 | MILP |
| 2 | 4 | 9 | 7 | MILP |
| 2 | 5 | 12 | 13 | MILP |
| 2 | 6 | 16 | 20 | MILP |
| 2 | 7 | 21 | 28 | MILP |
| 3 | 4 | 13 | 3 | MILP |
| 3 | 5 | 20 | 5 | MILP |
| 3 | 6 | 26 | 10 | MILP |
| 3 | 7 | 33 | 16 | 13a (`Z=1−B`) |
| 3 | 8 | **42** | **22** | cota de conteo + testigo 42 |
| 4 | 4 | 15 | 1 | MILP |
| 4 | 5 | 22 | 3 | MILP |
| 4 | 6 | 31 | 5 | MILP |
| 4 | 7 | 42 | 7 | KST + testigo `J−I` |
| 4 | 8 | 51 | 13 | 13b |

**Teorema `z(8,8;3,3)=42` (prueba nueva sin MILP).** La cota KST
`Σ_i C(d_i,3) ≤ 2·C(8,3) = 112` deja, para suma `≥43`, un único perfil:
`(6,6,6,5,5,5,5,5)` en suma `43` (y ninguno en `≥44`). Ese perfil es
infactible. En `B = 1 − Z` los grados pasan a `(2³,3⁵)` en filas y
columnas. Toda terna de filas de `B` debe cubrir al menos `6` columnas
(si cubriera `≤5`, quedarían `3` columnas con `B=0` en esas `3` filas, es
decir un `3×3` todo-uno en `Z`). Sean `P₁,P₂,P₃` las tres filas de
`B`-grado `2`; su unión `U` tiene tamaño exactamente `6` y las `P_i` son
disjuntas. Toda fila `B`-grado `3` (`Q`) cumple
`|Q ∩ (P_i ∪ P_j)| ≤ 1` para todo par, luego toca a lo sumo una `P_i` en
un elemento: `|Q ∩ U| ≤ 1`. Las cinco `Q` dan a lo sumo `5` incidencias
en `U`. Por columnas, cada columna de `U` ya recibe una incidencia de las
`P`; como el perfil de columnas de `B` es `(2³,3⁵)`, en `U` (6 columnas)
hay a lo sumo `3` de grado `2`, y la suma de grados en `U` es
`≥ 3·2 + 3·3 = 15`, dando al menos `15−6 = 9` incidencias de las `Q` en
`U`. Contradicción `9 > 5`. El testigo de `42` unos (perfiles de fila y
columna `(7,5⁷)`) está en el JSON y no contiene `3×3` todo-uno. Luego

$$\boxed{z(8,8;3,3)=42,\qquad \tau_{\text{box}}(K_8^3)=64-42=22.}$$

**Teorema `z(7,7;4,4)=42`.** `Σ C(d_i,4) ≤ 3·C(7,4)=105` no admite
ningún perfil de suma `≥43`; `J−I` (42 unos) no tiene `4×4` todo-uno
pues `4+4>7`. De ahí `τ_box(K_7^4)=7`.

**Lecturas de fase.**
- La diagonal **no** es óptima para `k=4` en `n≤7`:
  `τ_box(K_5^4)=3 < 5`, `τ_box(K_6^4)=5 < 6`, `τ_box(K_7^4)=7`; en
  `n=4..7` vale `2n−7`, y en `n=8` salta a `13`.
- `τ_box(K_n^3)` crece `5, 10, 16, 22` en `n=5..8`; el nuevo es `22`.
- `z(7,7;4,4)=42 = z(8,8;3,3)`: dos uniformidades distintas coinciden en
  el mismo valor, con estructuras extremales muy diferentes (`J−I` frente
  a un testigo asimétrico con perfil `(7,5⁷)`).

### 25.2 `τ₃(K_n^k)`, espectro `W*` y techo dual `n+6` (`corte_15b_techo_dual_deficit.py/json`)

**Teorema 25.2.1 (lector `τ₃` de `K_n^k`).** Para pesos `w ∈ {0..3}ⁿ` con
umbral `3` (toda `k`-arista pesa `≥3`, equivalente a que la suma de los
`k` pesos menores sea `≥3`):

| régimen | `τ₃(K_n^k)` | `W*(K_n^k)` (cubrimientos óptimos) |
|---|---:|---|
| `k=1` | `3n` | `1` (`3ⁿ`) |
| `k=2, n≥2` | `2n−1` | `n` (`1,2^{n−1}`) |
| `3≤k<n` | `n−k+3` | `C(n,k−3)` (`0^{k−3}1^{n−k+3}`) |
| `k=n` | `3` | `C(n+2,3)` (composiciones de `3`) |

Prueba (ordenando `w₁≤…≤wₙ`): si `w₁≥1`, suma `≥n≥n−k+3`; si hay cero y
`w_k=1`, los `k` menores pesan `≥3` con entradas `≤1` y los `n−k`
restantes pesan `≥1`, dando `≥3+(n−k)` con igualdad solo en el patrón
`0^{k−3}1^{n−k+3}`; si `w_k≥2`, total `≥3+2(n−k)≥n−k+3`. Verificado por
MILP en `n=2..9, k=1..n` (`44` casos) y `W*` en `15` casos.

**Teorema 25.2.2 (techo dual universal).** Para toda familia `E`
`k`-uniforme en `[n]` con `E^c` su complemento `(n−k)`-uniforme:

$$\tau_3(E)+\tau_3(E^c)\le B(n,k):=\tau_3(K_n^k)+\tau_3(K_n^{n-k}).$$

En el rango estable `3 ≤ k ≤ n−3`, `B(n,k)=n+6`, **independiente de
`k`**; la cota es exacta con `E=K_n^k` (`E^c=K_n^{n-k}`). La tabla
`n=8` vale `28,20,14,14,14,20,28` (`k=1..7`) y la de `n=9` vale
`31,22,15,15,15,15,22,31`.

**Corrección de lectura.** El «salto `2n−1 → 2n−2`» observado en
`n=7 → n=8` era una coincidencia local: `n+6=13` en `n=7` y `14` en
`n=8`. Para `n=9` el techo correcto es **`15`**, no `16`; para `n=10` es
`16`. En el rango estable el techo dual depende solo de `n`, no de la
uniformidad `k`.

**Déficit dual y muestras.** Se define
`δ(E):=B(n,k)−(τ₃(E)+τ₃(E^c))≥0`.

- `n=8, k=4`: `B=14`. En la capa `τ=4`, `δ=0` (suma `14`) o `δ≥2`
  (suma `≤12`); `δ=1` está prohibido por el teorema `S6a/S6b`
  (13c/14b).
- `n=8, k=3` (185 familias, `m=4..56`):
  `suma: {6:1,7:1,8:1,9:14,10:7,11:14,12:4,13:54,14:89}`;
  `δ: {0:89,1:54,2:4,3:14,4:7,5:14,6:1,7:1,8:1}`; `0` exceden `14`.
  `K_8^3` da `(8,6)`, suma `14`, `δ=0`.
- `n=9, k=4` (167 familias, `m=5..126`):
  `suma: {8:4,9:3,10:6,11:27,12:11,13:24,14:20,15:72}`;
  `δ: {0:72,1:20,2:24,3:11,4:27,5:6,6:3,7:4}`; `0` exceden `15`.
  `K_9^4` da `(8,7)`, suma `15`, `δ=0`. Ninguna familia alcanza `16`.

**Invariante de espectro.** `W*(K_n^k)` tiene fórmula cerrada; además
`W*(K_8^4)` y `W*(E14)` coinciden (`8` patrones `(0,1⁷)`), pero `D=6`
frente a `1` (`τ_box=13` vs `8`): el espectro de cubrimientos y la caja
transversal son invariantes complementarios, no redundantes.

### 25.3 Familia de rigidez mínima `n=2k` (`corte_15c_rigidez_par_invariantes.py/json`)

Para `E` `k`-uniforme en `[2k]`, `τ(E)≥k ⇔ comp(E)` cubre todos los
`(k−1)`-subconjuntos por bloques de tamaño `k`. La cota ingenua es
`C(2k,k−1)/k`; la cota de Schönheim es `C(2k,k,k−1)`. La familia
`k=2,3,4` da:

| `k,n` | cota ingenua | Schönheim | `m_min` | exceso | objeto | `Aut` | `τ` | `τ₃` | `τ₃ᶜ` | suma | `B=n+6` | `δ` | `τ_box` | `D` | `|W*|` |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2,4` | 2 | 2 | 2 | 0 | matching perfecto, 1 órbita | 8 | 2 | 6 | 6 | 12 | 14* | 2 | 4 | −2 | 16 |
| `3,6` | 5 | 6 | 6 | 1 | 30 etiquetados, 1 órbita | 24 | 3 | 6 | 6 | 12 | 12 | 0 | 6 | 0 | 1 |
| `4,8` | 14 | 14 | 14 | 0 | `SQS(8)=AG(3,2)` | 1344 | 4 | 7 | 7 | 14 | 14 | 0 | 8 | 1 | 8 |

`*` En `k=2` el umbral `3>k=2` hace degenerar la fórmula de `B` (`B=14`,
no `n+6=10`); el caso es informativo pero queda fuera del rango estable.

- **`k=3, n=6` (objeto nuevo).** No hay cubrimientos de pares con `5`
  triples (la condición de divisibilidad de `S(2,3,6)` falla:
  `r=5/2`), y Schönheim sube la cota a `6`. Hay **30** cubrimientos
  etiquetados de 6 triples, **una sola órbita `S₆`**; el representante es
  `{012,013,045,145,234,235}`. Estructura: tres pares repetidos
  `{01},{23},{45}` (un matching) y cada triple es un par repetido más uno
  de los dos vértices del par siguiente en un `3`-ciclo. `|Aut|=24` con
  distribución de órdenes `1:1, 2:7, 3:8, 6:8`, i.e. `C₂×A₄` (no `S₄`).
  `E=comp(cubrimiento)` es `S₆`-isomorfa al cubrimiento. Métricas:
  `(τ,τ₃,τ₃ᶜ)=(3,6,6)`, suma `12=n+6`, `δ=0`, `τ_box=6`, `D=0`,
  `W*={(1⁶)}`.
- **`k=4, n=8`.** `SQS(8)=AG(3,2)` es la cubierta exacta, complemento
  cerrada, con `Aut=AGL(3,2)` de orden `1344`; métricas ya conocidas
  `(4,7,7)`, suma `14=δ=0`, `τ_box=8`, `D=1`, `W*=8` patrones `(0,1⁷)`.

**Lectura de familia.** El techo individual `τ₃=n−k+3` se satura en los
mínimos (`6` en `k=3`, `7` en `k=4`) y la suma dual satura `n+6`
(`12` y `14`, `δ=0`). La obstrucción de Steiner aparece en `k=3`
(exceso 1, objeto único con `C₂×A₄`) y desaparece en `k=4` (`SQS(8)`).
`D` crece con `k` (`−2, 0, 1`) y el espectro `W*` separa familias que
comparten `τ₃` (`K₈⁴` vs `E14`).

### 25.4 Conexiones nuevas y proyección

1. **Zarankiewicz bipartito como núcleo de `τ_box(K_n^k)`:** la tabla
   exacta `(n,k)=(4..8, 3..4)` muestra la transición de fase: para `k=4`
   y `n≤7` la diagonal no es óptima (`τ_box=2n−7`), y en `n=8` el salto
   es a `13 = 64−51`. La prueba de `z(8,8;3,3)=42` usa un doble conteo
   de incidencias en `B` que es el análogo bipartito de la cota top-k.
2. **Techo dual `n+6`:** unifica `n=7` (`13`) y `n=8` (`14`) y proyecta
   `n=9 → 15`, `n=10 → 16` en el rango `3≤k≤n−3`, independientemente de
   `k`. El déficit `δ` reemplaza a la diferencia cruda `2n−2 − suma` y
   hace visible la frontera fina (`δ=1` ausente en `τ=4`, `n=8,k=4`;
   presente en otras capas).
3. **Steiner/cubrimientos:** la familia de rigidez `n=2k` conecta
   `costura_dag` con números de cubrimiento `C(2k,k,k−1)`, la cota de
   Schönheim y los sistemas de Steiner (`SQS(8)`); el mínimo `k=3` es un
   objeto `C₂×A₄` que no existía en el inventario previo.
4. **Invariantes emparejados de familia:** `(τ, τ₃, τ₃ᶜ, B, δ, τ_box, D,
   |W*|, Aut, órbitas)` forman firmas que separan objetos con el mismo
   `τ₃` o el mismo `W*`. Quedan como proyecciones abiertas:
   - clasificar órbitas y estructura de los óptimos de `z(8,8;3,3)=42`;
   - `z(9,9;4,4)` y `τ_box(K_9^4)=81−z`, y la capa `τ=5` con `SQS(10)`/cubrimientos `C(10,5,4)`;
   - `n=9, k=4` capa dual `δ=1/2` y uniformidad mixta `4↔5`.

---

## 26. Corte 16: lector umbral general, bloque Fano en `z(8,8;3,3)=42` y perfil umbral de familias

### 26.1 Lector `τ_t` general y techo dual `n+2t` (`corte_16a_lector_t_general.py/json`)

**Teorema 26.1.1 (`τ_t(K_n^k)`).** Para `1≤k≤n` y umbral `t≥1`
(pesos `w∈{0..t}ⁿ`, toda `k`-arista pesa `≥t`):

$$\tau_t(K_n^k) = t + (n-k)\,\lceil t/k\rceil .$$

Prueba: ordenando `w₁≤…≤wₙ`, `k w_k ≥ Σ_{i≤k}w_i ≥ t` da
`w_k ≥ s:=⌈t/k⌉`; luego `Σw ≥ t+(n−k)s`. Se alcanza distribuyendo `t`
unidades entre las `k` primeras coordenadas (cada una `≤s`, posible
porque `t≤ks`) y poniendo `s` en las `n−k` restantes.

**Teorema 26.1.2 (espectro `W_t(K_n^k)`).** Con `s=⌈t/k⌉` y
`D:=ks−t` (`0≤D<k`):

- si `k=n`: `|W_t(K_n^n)| = C(n+t−1,t)` (composiciones de `t`);
- si `k<n`: `|W_t(K_n^k)| = [x^D](1+x+…+x^s)ⁿ`.

Los óptimos son exactamente los vectores de déficit total `D` desde
`sⁿ` (en el caso `k<n`, `D<k` fuerza que las `n−k` mayores coordenadas
valgan `s`). Verificado por MILP en los **140** casos
`n=2..8, k=1..n, t=1..4` y por enumeración en **15** casos de `W_t`.

**Teorema 26.1.3 (techo dual general).** Para toda `E` `k`-uniforme en
`[n]` y su complemento `(n−k)`-uniforme:

$$\tau_t(E)+\tau_t(E^c)\le B_t(n,k)
 :=2t+(n-k)\lceil t/k\rceil+k\lceil t/(n-k)\rceil .$$

En el rango estable `k≥t` y `n−k≥t`:

$$\boxed{B_t(n,k)=n+2t}\qquad\text{(independiente de }k\text{),}$$

y se alcanza con `E=K_n^k`. Para `t=3` recupera `n+6` de 15b. Se define
el déficit umbral `δ_t(E):=B_t(n,k)−(τ_t(E)+τ_t(E^c))≥0`.

Proyecciones directas: para `n=8,k=4`, `t=1..5` da techos
`10,12,14,16,18`; para `n=9,k=4`, `t=1..5` da `11,13,15,17,24` (el
último ya fuera del rango estable porque `t=5>k=4`). Muestras:
`t=2, n=6,k=3` (`B=10`, 90 familias): sumas `{5:5,6:4,8:45,10:46}`,
`δ {0:46,2:45,4:4,5:5}`, sin exceder `10`; `t=4, n=8,k=4` (`B=16`, 48
familias): sumas `{12:1,13:1,14:2,15:1,16:43}`, `δ
{0:43,1:1,2:2,3:1,4:1}`, sin exceder `16`. `K_6^3` y `K_8^4` saturan
los techos.

### 26.2 Estructura y órbita única de `z(8,8;3,3)=42`: bloque Fano (`corte_16b_fano_z833.py/json`)

**Teorema 26.2.1.** Toda matriz binaria `Z` de `8×8` con `42` unos y sin
`3×3` todo-uno es equivalente bajo `S₈×S₈` a:

| bloque | tamaño | contenido |
|---|---|---|
| fila `r₀` | `1×8` | grado `7`; único cero en `c₀` |
| columna `c₀` | `8×1` | grado `7`; único cero en `r₀` |
| bloque `7×7` | `7×7` | `Z' = J₇ − N(Fano)` |

donde `N(Fano)` es la matriz de incidencia del plano de Fano
`2-(7,3,1)` (3-regular, 21 unos, cada par de filas se corta en exactamente
1 punto). En consecuencia:

- **una sola órbita** `S₈×S₈` para `z(8,8;3,3)=42`;
- `|Aut_{S₈×S₈}(Z)| = |Aut(Fano)| = |PGL(3,2)| = 168` (distribución de
  órdenes `1:1, 2:21, 3:56, 4:42, 7:48`);
- tamaño de órbita `(8!)²/168 = 64·(7!)²/168 = 9.676.800`;
- los **21 ceros** de `Z'` forman la incidencia de Fano, que es el
  extremal único `C₄`-free de `z(7,7;2,2)=21` (grafo de Heawood);
- espectro diagonal sobre `8!=40.320` permutaciones:
  `0:24, 1:168, 2:924, 3:3192, 4:7308, 5:10584, 6:10500, 7:6024,
  8:1596` (recorre `0..8`; la diagonal no es invariante).

**Prueba de perfiles (sin MILP).** Para suma `42`, KST + top-3 deja `7`
perfiles de fila. En `B=1−Z` (`22` unos) los perfiles de fila/columna
son complementos `8−d`:

| perfil `B` | prueba de exclusión |
|---|---|
| `(2⁴,…)` (tres perfiles con `≥4` grados `2`) | tres filas de grado `2` cualesquiera deben ser disjuntas (unión `6`); cuatro disjuntas cubren todo y ninguna fila de grado `≥3` puede coexistir con ellas |
| `D=(1,2,3⁵,4)` | fila de grado `1` y de grado `2` disjuntas; toda fila de grado `3` evita su unión (3 columnas) y vive en las 5 restantes: tres cubrirían `≤5<6` |
| `C=(2³,3⁴,4)` | las tres filas de grado `2` son disjuntas con unión `U` de `6` columnas; las cuatro filas de grado `3` tocan `U` en `≤1` (≤4 incidencias) y la de grado `4` aporta `≤4`; con las de grado `2` (6) total `≤14`, pero toda elección de 6 columnas en `A/B/C/D` tiene suma de grados `≥15` |
| `A=(2²,3⁶)` | las dos filas de grado `2` son disjuntas (`U` de 4 columnas); hay `28` ternas candidatas `Q` con `|Q∩U|≤1` y el grafo de compatibilidad con ambas filas tiene clique máxima **4<6** (verificado) |
| `B=(1,3⁷)` | único perfil posible |

Con `B` de perfil `(1,3⁷)` en filas y columnas: sea `P` la fila de grado
`1` con único `1` en `c`. Si la columna `c` tuviera grado `3`, habría dos
filas `Q₁,Q₂` de grado `3` conteniéndola y la terna `P,Q₁,Q₂` tendría
unión `≤5<6`, imposible. Luego `c` es la columna de grado `1` y el
bloque `7×7` restante `B'` es `3`-regular con intersecciones de filas
`≤1`; como `7·C(3,2)=21=C(7,2)`, cada par de columnas aparece una vez:
`B'` es un `S(2,3,7)=` Fano. `Z'=J−B'` no tiene `3×3` todo-uno (tres
rectas de Fano cubren `≥6` puntos) y el `1` aislado de `P` completa la
cobertura de cajas. ∎

**Conexión nueva.** El bloque de ceros de `z(8,8;3,3)=42` es la
incidencia de Fano/Heawood de `z(7,7;2,2)=21`; reaparece el grupo `168`
de `PG(2,2)` y se completa el trío de extremales únicos
`z(7,7;2,2)=21` (Fano), `z(7,7;3,3)=33` (arco aislado + bloque `6×6`),
`z(8,8;3,3)=42` (cruz + Fano), `z(8,8;4,4)=51` (bloques con `C₅`).

### 26.3 Perfil umbral de familias (`corte_16c_perfil_umbral_familias.py/json`)

Para una familia `E` se define el **perfil umbral**
`t ↦ (τ_t(E), τ_t(E^c), B_t, δ_t(E))`. Para los tres mínimos autoduales
`n=2k` de 15c:

| `k` | `E_k` | `m` | `τ_t(E_k)` respecto a `τ_t(K_{2k}^k)` | `δ_t(E_k)` |
|---:|---|---:|---|---|
| 2 | matching perfecto | 2 | `−1` si `t≡1 (mod 2)`, igual si no | `2` si `t≡1 (mod 2)`, `0` si no |
| 3 | mínimo `C(6,3,2)=6` (`C₂×A₄`) | 6 | `−1` si `t≡1 (mod 3)`, igual si no | `2` si `t≡1 (mod 3)`, `0` si no |
| 4 | `SQS(8)=AG(3,2)` | 14 | `−1` si `t≡1 (mod 4)`, igual si no | `2` si `t≡1 (mod 4)`, `0` si no |

Verificado por MILP exacto en `t=1..8` para los tres casos (y
`τ_t(E_k)=τ_t(E_kᶜ)` en todos). Ejemplos `t=1..5`:

- `k=2`: `τ_t(E)=(2,4,6,8,10)` frente a `K=(3,4,7,8,11)`; `δ=(2,0,2,0,2)`.
- `k=3`: `τ_t(E)=(3,5,6,9,11)` frente a `K=(4,5,6,10,11)`; `δ=(2,0,0,2,0)`.
- `k=4`: `τ_t(E)=(4,6,7,8,12)` frente a `K=(5,6,7,8,13)`; `δ=(2,0,0,0,2)`.

`K_n^k` satura siempre (`δ_t(K_n^k)=0`). El patrón de residuos `t mod k`
es un invariante nuevo con **periodo `k`**: recupera la tabla de 15c en
`t=3` (`k=2` da `δ=2` porque `3≡1 mod2`; `k=3,4` dan `δ=0`) y separa
`E14` de `K₈⁴` aunque ambos tengan `τ₃=7` y el mismo `W₃`: en `t=1` dan
`4` vs `5`, y en `t=5` dan `12` vs `13`. Conjetura abierta: la ley
`τ_t(E_k)=τ_t(K_{2k}^k)−[t≡1 mod k]` para `k≥5` (`E₅` en `n=10`).

### 26.4 Conexiones nuevas y proyección

1. **Fano como hilo conductor:** el mismo `PG(2,2)` (orden `168`) aparece
   como incidencia extremal de `z(7,7;2,2)=21` (Heawood), como bloque de
   ceros de `z(8,8;3,3)=42`, y en la simetría de `F₇⊠F₇` (§10.5). El
   extremal `(8,3)` es una “cruz + complemento de Fano”, análogo al
   `(8,4)` “bloques con `C₅`”; ambos son órbitas únicas.
2. **Techo dual como función de dos parámetros:** `B_t(n,k)` cierra la
   familia de lectores de umbral; en el rango estable `B_t=n+2t` borra la
   dependencia de `k` y convierte cada `t` en una recta paralela. Las
   proyecciones a `n=9,k=4` (`11,13,15,17,24`) y `n=8,k=4`
   (`10,12,14,16,18`) quedan tabuladas para futuros cortes.
3. **Perfil umbral como invariante periódico:** la ley de residuos
   `t≡1 mod k` da una firma aritmética de los extremales mínimos;
   distingue objetos con el mismo lector `t=3` y abre la pregunta de una
   prueba estructural general vía `AG(m,2)`/SQS o vía `τ(E)=k`.
4. **Proyecciones abiertas:** `z(8,8;3,3)` ya está cerrado
   estructuralmente; la cota KST+top-4 para `z(9,9;4,4)` deja suma `≤64`
   con solo dos perfiles `(8,7⁸)` y `(8,8,7⁶,6)` (factibilidad no
   resuelta en 25 s; sigue abierta), junto con `C(10,5,4)`, la ley de
   perfil umbral para `k≥5` y las capas `δ=1/2` en `n=9,k=4`.

---

## 27. Corte 17: frontera `z(9,9;4,4)`, contraste de perfiles umbral y Fano/biplano

### 27.1 Frontera de `z(9,9;4,4)` y `τ_box(K_9^4)` (`corte_17a_z994_frontera63.py/json`)

**Teorema 27.1.1.** `z(9,9;4,4) ≤ 63`.

Prueba. KST + top-4 para `n=9,k=4` deja **solo dos** perfiles de fila de
suma 64 (y ninguno de suma ≥65):

| perfil de `Z` | perfil de `B=1−Z` |
|---|---|
| `P₁=(8,7⁸)` | `B=(1,2⁸)` |
| `P₂=(8,8,7⁶,6)` | `B=(1,1,2⁶,3)` |

En `B` (17 ceros), la condición “sin `4×4` todo-uno en `Z`” equivale a que
**toda terna de 4 filas de `B` cubra ≥6 columnas**.

- **`P₂`**: las dos filas de grado 1 y dos cualesquiera de las seis filas
  de grado 2 tienen tamaños que suman `1+1+2+2=6`; para cubrir ≥6 deben
  ser disjuntas. Luego las seis filas de grado 2 son disjuntas entre sí y
  evitan las de grado 1: harían falta al menos `1+6·2=13` columnas (o
  `2+12=14` si las de grado 1 son distintas), imposible en 9 columnas.
- **`P₁`**: hay una fila `P` de grado 1 y ocho pares `Q_i` (distintos,
  pues `P,Q,Q,R` cubriría ≤5). En el grafo de los `Q_i`, si una columna
  tuviera grado ≥3, tres aristas en estrella cubren ≤4 vértices; toda otra
  arista que toque esos 4 vértices daría unión ≤5, y las cinco restantes
  deberían evitar los 4 vértices (viviendo en 5 columnas, donde cuatro
  aristas cubren ≤5), imposible. Luego `Δ(Q)≤2`. Con 8 aristas, `Δ≤2` y
  ≤9 vértices, el grafo es unión de caminos y ciclos con `p≤1` caminos
  (`V=E+p=8+p≤9`). En toda descomposición de 8 aristas con `V≤9` hay 4
  aristas que cubren ≤5 vértices: si un componente tiene ≥4 aristas se
  toman 4 consecutivas; si todos tienen ≤3, los ciclos son triángulos y
  las descomposiciones posibles con `V≤9` son `(camino 8)`,
  `(camino 2 + 2 triángulos)` (y no hay solo triángulos porque 3∤8), y en
  `(camino 2 + 2 triángulos)` se toman 3 aristas de un triángulo + 1 del
  camino → `3+2=5` vértices. Verificado enumerando las **24**
  descomposiciones posibles (unión mínima de 4 aristas `≤5`). ∎

**Cota inferior y testigo.** Búsqueda local sobre `B` produce un testigo
explícito con **20 ceros** (`Z` con **61 unos**), perfil de filas y
columnas `(3,3,3,2,2,2,2,2,1)`, que corta todas las cajas `4×4` (mínimo
de ceros por caja `=1`). Por tanto:

$$\boxed{61 \le z(9,9;4,4) \le 63},\qquad
\boxed{18 \le \tau_{\text{box}}(K_9^4)=81-z(9,9;4,4) \le 20}.$$

Los perfiles de suma 63 (6) y 62 (9) quedan tabulados en el JSON. La
búsqueda local para 19 ceros (suma 62) se queda en violación 2; decidir
`61/62/63` queda abierto (el MILP exacto es lento por simetría). La suma
64 ya queda descartada por la prueba anterior.

### 27.2 El perfil umbral refina `τ` (`corte_17b_perfil_umbral_contrastes.py/json`)

El perfil orientado `t↦(τ_t(E),τ_t(Eᶜ))` **no** queda determinado por
`(n,k,τ₁(E),τ₁(Eᶜ))`. Se verifican por MILP (`t=1..9`) fórmulas cerradas
en dos pares de contraste:

| familia | `n,k` | `τ_t(E)` | `τ_t(Eᶜ)` |
|---|---|---|---|
| matching `M` | 4,2 | `2t` (autodual) | `2t` |
| triángulo `K₃` | 4,2 | `⌈3t/2⌉` | `t` (estrella `K_{1,3}`) |
| `K₄²` | 4,2 | `t+2⌈t/2⌉` | igual |
| `E₆=C(6,3,2)` | 6,3 | `τ_t(K₆³)−[t≡1 mod3]` (autodual) | igual |
| `K₅³` embebido en 6 | 6,3 | `t+2⌈t/3⌉` | `t` (todas las ternas contienen el vértice 5) |
| `K₆³` | 6,3 | `t+3⌈t/3⌉` | igual |

Contrastes: `matching` y `triángulo` tienen `τ₁=2`, pero en `t=2` dan
`4` vs `3`; `E₆` y `K₅³` embebido tienen `τ₁=3`, pero en `t=2` dan `5`
vs `4` y en `t=3` dan `6` vs `5`. La simetría de complemento conserva la
suma `τ_t(E)+τ_t(Eᶜ)` (triángulo y estrella son duales), pero no el
perfil orientado. `E₆` y matching son autoduales (`τ_t(E)=τ_t(Eᶜ)`).

### 27.3 Perfil umbral de Fano y del biplano complementario (`corte_17c_fano_biplano_umbral.py/json`)

El bloque de ceros de `z(8,8;3,3)=42` es el plano de Fano `F=2-(7,3,1)`
(7 rectas de 3 puntos, 21 pares una vez); sus 28 complementos forman el
**biplano de orden 2** `B=2-(7,4,2)` (7 bloques de 4, cada par dos veces).
Ambos tienen `Aut=PGL(3,2)` de orden `168` y son únicos salvo isomorfismo.
Sus leyes de perfil umbral, verificadas por MILP exacto en `t=1..24`:

$$\tau_t(F)=\tau_t(K_7^3)-2\,[t\equiv1\pmod3],\qquad
\tau_t(B)=\tau_t(K_7^4)-[t\bmod4\in\{1,2\}],$$

es decir `τ_t(F)=t+4⌈t/3⌉−2·[t≡1 mod3]` y
`τ_t(B)=t+3⌈t/4⌉−[t mod4∈{1,2}]`. El déficit dual de 16a es la suma de
dos relojes modulares:

$$\delta_t=B_t(7,3)-(\tau_t(F)+\tau_t(B))
 =2\,[t\equiv1\pmod3]+[t\bmod4\in\{1,2\}]\in\{0,1,2,3\},$$

con periodo `lcm(3,4)=12`. Primer ciclo `t=1..12`:

| `t` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `τ_t(F)` | 3 | 6 | 7 | 10 | 13 | 14 | 17 | 20 | 21 | 24 | 27 | 28 |
| `τ_t(B)` | 3 | 4 | 6 | 7 | 10 | 11 | 13 | 14 | 17 | 18 | 20 | 21 |
| suma | 6 | 10 | 13 | 17 | 23 | 25 | 30 | 34 | 38 | 42 | 47 | 49 |
| `B_t` | 9 | 11 | 13 | 19 | 24 | 26 | 32 | 34 | 39 | 45 | 47 | 49 |
| `δ_t` | 3 | 1 | 0 | 2 | 1 | 1 | 2 | 0 | 1 | 3 | 0 | 0 |

En `t=3` ambos lados saturan el techo dual (`δ₃=0`), mientras que en
`t=1` el déficit es `3`. Fano/biplano es así un ejemplo no trivial de
diseño donde el perfil umbral se desvía de `K_n^k` por `1` o `2` en
residuos específicos.

### 27.4 Conexiones nuevas y proyección

1. **Fano con dos firmas:** el `PG(2,2)` del bloque de `z(8,8;3,3)=42`
   queda descrito a la vez por su grupo `PGL(3,2)` (orden `168`) y por su
   perfil umbral modular; el biplano complementario `2-(7,4,2)` añade una
   segunda ley (`mod4`). El mismo objeto conecta la frontera de
   Zarankiewicz, la rigidez `n=2k` y el lector umbral general.
2. **Frontera `n=9,k=4`:** se pasa de la cota débil `z≤64` a la prueba
   combinatoria `z≤63` (perfiles + grafos de grado ≤2) y a un testigo
   explícito `z≥61`; `τ_box(K_9^4)∈[18,20]`. Es la primera vez que se
   ataca `z(9,9;4,4)` con estructura y no solo MILP.
3. **Perfil umbral como invariante fino:** los contrastes `matching` vs
   `triángulo` y `E₆` vs `K₅³` muestran que el perfil orientado separa
   objetos que comparten `(n,k,τ₁,τ₁ᶜ)`; la suma dual detecta el
   apareamiento por complemento.
4. **Proyecciones abiertas:** decidir `z(9,9;4,4)∈{61,62,63}` y
   `τ_box(K_9^4)`; probar las leyes de Fano/biplano y conjeturar el patrón
   modular para `PG(2,q)` (`v=q²+q+1`, periodo `k=q+1` en líneas y
   `v−k` en el complemento); extender la ley de perfil umbral de mínimos a
   `k≥5`; y continuar las capas `δ=1/2` en `n=9,k=4`.

---

## 28. Corte 18: deriva afín en diseños simétricos, auditoría de `PG(2,q)` y cierre exacto de `z(9,9;4,4)`

### 28.1 Deriva afín `τ_{t+k}=τ_t+v`: biplano `2-(11,5,2)` y controles (`corte_18a_biplano_1152_deriva.py/json`)

Se probó el candidato a falsador de Fase 17, `2-(11,5,2)` (`v=b=11`,
`k=r=5`, `λ=2`, diferencia `Q={1,3,4,5,9}⊂ℤ_11`), por MILP entero exacto.
**No aparece contraejemplo**: la deriva `τ_{t+5}=τ_t+11` se cumple en
`t=1..20` y el perfil umbral `τ_t` en `t=1..15` es

| `t` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `τ_t(B₁₁)` | 4 | 5 | 8 | 10 | 11 | 15 | 16 | 19 | 21 | 22 | 26 | 27 | 30 | 32 | 33 |
| `g_t=τ_t−⌈11t/5⌉` | 1 | 0 | 1 | 1 | 0 | 1 | 0 | 1 | 1 | 0 | 1 | 0 | 1 | 1 | 0 |

El gap de integralidad `g_t` es **periódico de periodo `k=5`**:
`[1,0,1,1,0]` repetido (`t=1..25`). Controles de la misma familia
(diseños simétricos `2-(v,k,λ)`, todos con deriva exacta `+v` en el rango
medido):

| diseño | `(v,k,λ)` | `τ_t` (`t=1..`) | gap `g_t` (periodo `k`) | rango deriva |
|---|---|---|---|---:|
| Fano / líneas `PG(2,2)` | `(7,3,1)` | `3,6,7,10,13,14,17,20,21,24,27,28` | `[0,1,0]` mod 3 | `t=1..9` |
| biplano `2-(7,4,2)` | `(7,4,2)` | `3,4,6,7,10,11,13,14,17,18,20,21` | `[1,0,0,0]` mod 4 | `t=1..8` |
| líneas `PG(2,3)` | `(13,4,1)` | `4,8,12,13,17,21,25,26,30,34` | `[0,1,2,0]` mod 4 | `t=1..6` |
| biplano `2-(11,5,2)` | `(11,5,2)` | ver arriba | `[1,0,1,1,0]` mod 5 | `t=1..20` |

**Corrección de la prueba LP de Fase 17.** La cota fraccionaria
`τ_t(E)≥⌈v t/k⌉` (sumando `r·Σw ≥ m t` sobre los `m` bloques de un diseño
`r`-regular, `m/r=v/k`) solo fija el residuo fraccionario módulo 1; **no
demuestra la igualdad entera**. La equivalencia exacta es

$$\tau_{t+k}(E)=\tau_t(E)+v\iff \exists\,w\text{ óptimo para }t+k
\text{ con }w_i\ge1\ \forall i,$$

y por tanto la deriva equivale a que el gap de integralidad `g_t` sea
periódico de periodo `k`. En el biplano: `τ_1=4` (4 puntos = bloque menos
uno cubren los 11 bloques, pues todo par de bloques se corta en `λ=2`);
`τ_6=15` se alcanza con `w=1+1_S`, `S=[3,4,5,9]` bloqueante de tamaño 4.
No existe ningún 4-arco (`0` de `C(11,4)=330`); 3 puntos cubren a lo sumo
10 bloques. Así, el candidato de Fase 17 **no** es falsador.

### 28.2 Auditoría de `PG(2,q)`: umbral correcto y cotas de Zarankiewicz (`corte_18b_pg2q_complemento_auditoria.py/json`)

Se construyó la incidencia de `PG(2,q)` y `Z_q=1−H_q` para `q=2,3,4,5,7`
(`v=q²+q+1`, `s=q+1`, `d=q²`, `q²v` unos). La cota de conteo para
ausencia de `K_{q+1,q+1}` en `Z_q` es correcta en su inicio:
si `q+1` puntos evitan `q+1` rectas, la unión de esas rectas tiene
`|∪L_i| ≥ (q+1)² − C(q+1,2) = (q+1)(q+2)/2`, dejando a lo sumo
`v−(q+1)(q+2)/2 = q(q−1)/2` puntos libres. Hacen falta `≥q+1`:

$$\frac{q(q-1)}2\ge q+1 \iff q^2-3q-2\ge0
\iff q\ge4\qquad\bigl((3+\sqrt{17})/2\approx3.5615\bigr).$$

**Correcciones a Fase 17:**

1. El álgebra de Fase 17 decía `q²−5q−2≥0`, umbral `q≥6`; el correcto es
   `q²−3q−2≥0`, umbral `q≥4`.
2. `PG(2,6)` **no existe** (`6` no es potencia de primo); la «pregunta
   limpia en `q=6`» no aplica. Los primeros `q≥4` válidos son
   `4,5,7,8,9`.
3. El conteo solo prueba ausencia para `q=2,3`:

| `q` | `v` | `s=q+1` | unos `Z_q` | libres máx. `q(q−1)/2` | ¿prohibe `K_{s,s}`? | máx. rectas disjuntas (exhaustivo) | exteriores de la cónica |
|---:|---:|---:|---:|---:|---|---:|---:|
| 2 | 7 | 3 | 28 | 1 | sí (`1<3`) | 1 | — |
| 3 | 13 | 4 | 117 | 3 | sí (`3<4`) | 3 | — |
| 4 | 21 | 5 | 336 | 6 | no (`6≥5`) | — | 6 (`≥5`) |
| 5 | 31 | 6 | 775 | 10 | no (`10≥6`) | — | 10 (`≥6`) |
| 7 | 57 | 8 | 2793 | 21 | no (`21≥8`) | — | 21 (`≥8`) |

4. Para todo `q≥4` (potencia de primo), la cónica
   `C={(1,t,t²):t∈𝔽_q}∪{(0,0,1)}` es un `(q+1)`-arco sin 3 colineales
   con `C(q+1,2)` secantes, `q+1` tangentes y `q(q−1)/2≥q+1` rectas
   exteriores. Esas `q+1` rectas exteriores con los `q+1` puntos de `C`
   forman un `K_{q+1,q+1}` explícito en `Z_q` (construido para
   `q=4,5,7`). **Por tanto `Z_4` y `Z_5` no son libres**, y las cotas de
   Fase 17 `z(21,21;5,5)≥336` (`PG(2,4)`) y `z(31,31;6,6)≥775`
   (`PG(2,5)`) quedan **inválidas** tal como estaban enunciadas. Las
   únicas cotas de esta familia que sobreviven son
   `z(7,7;3,3)≥28` (débil; `z(7,7;3,3)=33`) y `z(13,13;4,4)≥117`.

### 28.3 Cierre exacto de `z(9,9;4,4)` por búsqueda canónica en `B=1−Z` (`corte_18c_z994_B_exacta.py/json`, `corte_18c_z994_B_exacta.c`)

En `B=1−Z` (ceros de `Z`), la condición «`Z` sin `4×4` todo-uno» equivale
a: **toda 4-tupla de filas de `B` une `≥6` columnas**, o bien **todo
`U` de 5 columnas contiene a lo sumo 3 soportes de fila**. Se agotaron
todos los perfiles de fila de suma `w=19` y `w=18` que cumplen la
condición necesaria `d₁+d₂+d₃+d₄≥6` (particiones ordenadas en `0..9`),
con búsqueda DFS canónica: fila 0 (grado máximo) con soporte prefijo,
filas por grado no creciente y, a igual grado, máscara no decreciente
(cubre una copia de toda órbita `S₉×S₉`). Dos verificadores
independientes —contadores de los 126 subconjuntos de 5 columnas y unión
directa de 4 filas— coinciden **nodo a nodo** en los 15 perfiles.

| `w` | perfiles factibles | nodos (idénticos en ambos verificadores) | soluciones |
|---:|---:|---|---:|
| 19 | 9 | `639503, 22304384, 320628487, 252554938, 1086446, 44597202, 32700290, 2071989, 1484899` | **0** |
| 18 | 6 | `246629, 639503, 26365334, 19363904, 1481402, 1086446` | **0** |

Agotamiento completo sin abortar. Por monotonía (añadir unos a `B`
preserva la condición), `w≤19` es imposible. Testigo fresco con `w=20`
(perfil de filas y columnas `(3,3,3,2,2,2,2,2,1)`, máscaras hex de fila
sobre columnas `0..8`):

```text
007 019 02a 00c 041 060 082 090 100
```

Se verifica `|∪ 4 filas|≥6` (mínimo exacto 6), `≤3` soportes en todo
`U` de 5 columnas, `Z=1−B` con `61` unos y toda caja `4×4` con `≥1` uno.
Conclusión:

$$\boxed{z(9,9;4,4)=61},\qquad
\boxed{\tau_{\text{box}}(K_9^4)=81-61=20}.$$

Esto cierra por completo la frontera de §27.1 (`61≤z≤63`,
`18≤τ_box≤20`).

### 28.4 Conexiones nuevas y proyección

1. **Invariante de familia: gap de integralidad periódico `g_t mod k`.**
   Los cuatro diseños simétricos medidos tienen `g_t` periódico de periodo
   `k` y deriva exacta `+v`; el mecanismo `τ_{t+k}=τ_t+v ⟺ óptimo de
   t+k con coordenadas ≥1` convierte cualquier fallo en un cambio de
   `g_t`. El LP solo da la parte fraccionaria; queda abierto buscar el
   primer diseño simétrico con `g_t` no periódico (siguientes candidatos:
   biplano `2-(16,6,2)` y líneas de `PG(2,4)` `(21,5,1)`).
2. **Familia `PG(2,q)`: dos regímenes separados por `q=4`.**
   `q=2,3`: el conteo prohíbe `K_{q+1,q+1}` en `Z_q`; `q≥4`: la cónica
   produce un `K_{q+1,q+1}` explícito. El umbral sale de `q²−3q−2≥0`
   (no `q²−5q−2≥0`), y `q` debe ser potencia de primo (`PG(2,6)` no
   existe). Quedan retiradas las cotas de `q=4,5`; las cotas válidas de
   esta construcción son solo `z(7,7;3,3)≥28` y `z(13,13;4,4)≥117`.
3. **Secuencia `τ_box(K_n^4)` exacta hasta `n=9`:** valores de §15.1 más
   §28.3: `τ_box(K_n^4) = 1,3,5,7,13,20` para `n=4,5,6,7,8,9`
   (`z_n=15,22,31,42,51,61`); el salto `7→13→20` (`+6,+7`) queda ahora
   apoyado en el extremal exacto `z(9,9;4,4)=61`, no en una cota.
4. **Método exportable.** La representación dispersa `B=1−Z` con DFS
   canónico sobre máscaras de fila agotó 19 ceros en `~215 s` (dos
   verificadores en paralelo lógico) y produce testigo directo; es la
   misma pieza reutilizable para otras fronteras de Zarankiewicz
   (`z(10,10;5,5)` y capas `δ=1/2` de `n=9,k=4`).
5. **Estado de fase.** Las dos comprobaciones de Fase 17 quedaron
   cerradas: el biplano no rompe la deriva y `z(9,9;4,4)=61` queda
   decidido. `costura_dag` queda listo para empaquetarse junto a
   `leads-fase-py` (`a286029`), `Puente 1s+1t`, `cruce_puentes` y
   `HZK_113`.

---

## 29. Corte 19: eventual periodicidad de `g_t`, biclique máximo de `Z_q` y familia exacta `τ_box(K_{2k}^k)=3k+1`

### 29.1 Deriva afín: corrección del teorema y primer salto transitorio real (`corte_29a_deriva_regular_y_transitorio.py/json`)

Se auditó la conexión 1 de Gemini. El enunciado correcto es:

> Si `E` es `k`-uniforme sobre `v` vértices y `r`-regular (`m` bloques,
> `mk=vr`), entonces `g_t=τ_t(E)−⌈vt/k⌉∈ℤ_{≥0}` y
> `g_{t+k}≤g_t` para todo `t≥1`. Por tanto cada clase `t mod k` es una
> sucesión entera no creciente y acotada inferiormente por `0`: estabiliza
> y `τ_{t+k}=τ_t+v` vale para todo `t` suficientemente grande.

**Dos correcciones a Gemini:**

1. La extensión «de hecho cualquier hipergrafo `k`-uniforme» es **falsa**.
   Contraejemplo: un único borde `{0,1}` sobre `v=3,k=2` tiene
   `τ_t=t`, `⌈3t/2⌉`, y `g_t=[-1,-1,-2,-2,-3,-3,-4,-4]` en `t=1..8`
   (no acotada, sin periodicidad eventual). La cota `g_t≥0` usa la
   regularidad `m/r=v/k`.
2. El «primer salto transitorio» no aparece en `2-(16,6,2)` ni en
   `PG(2,4)` (ni en el Hadamard `2-(15,7,3)`), pero **sí existe** en un
   hipergrafo `3`-uniforme `3`-regular no-diseño con `v=9, m=9`:

| diseño sonda | `(v,k)` | `τ_t` (`t=1..12`) | gap `g_t` | salto `g_{t+k}<g_t` | deriva |
|---|---|---|---|---:|---:|
| biplano `2-(16,6,2)` (bent `𝔽₂⁴`) | `(16,6)` | `4,6,10,12,15,16,20,22,26,28,31,32` | `[1,0,2,1,1,0]` mod 6 | no (`t=1..12`) | `+16` OK `t=1..12` |
| Hadamard `2-(15,7,3)` (Sylvester) | `(15,7)` | `3,6,7,10,13,14,15,18,21,22,25,28` | `[0,1,0,1,2,1,0]` mod 7 | no (`t=1..8`) | `+15` OK `t=1..8` |
| líneas `PG(2,4)` | `(21,5)` | `5,10,15,20,21,26,31,36,41,42,47,52` | `[0,1,2,3,0]` mod 5 | no (`t=1..7`) | `+21` OK `t=1..7` |
| configuración `9` bloques, `k=r=3` | `(9,3)` | `4,7,9,12,15,18,21,24,27,30,33,36` | `[1,1,0,0,0,0,0,0,0,0,0,0]` | **sí** en `t=1,2` | falla: `τ_4=12<τ_1+9=13`; `τ_5=15<τ_2+9=16` |

La configuración transitoria es
`B={025,347,146,806,014,567,835,823,127}` (cada vértice en 3 bloques).
Como `g_3=g_4=g_5=0` y `g_{t+3}≤g_t`, `g_t=0` para todo `t≥3`: la deriva
`+9` se vuelve exacta permanentemente. Hipótesis `H29a`: **los diseños
simétricos `2-(v,k,λ)` medidos no tienen salto transitorio** (siete
diseños: Fano, `2-(7,4,2)`, `PG(2,3)`, `2-(11,5,2)`, `2-(16,6,2)`,
Hadamard `2-(15,7,3)`, `PG(2,4)`, todos con `g_t` periódico desde `t=1`);
en hipergrafos `r`-regulares generales el salto sí existe.

### 29.2 Biclique máximo de `Z_q = 1−H_q` y `K_{6,6}` en `Z_4` (`corte_29b_pg2q_biclique_max.py/json`)

Se cuantificó la conexión 2 de Gemini sobre «cuán libre» queda `Z_q` para
`q≥4` usando la cota de Cauchy sobre `r_L=|L∩S|`:

$$\sum_L r_L=|S|(q+1),\quad \sum_L\binom{r_L}{2}=\binom{|S|}{2}
\ \Longrightarrow\ |S|\frac{(q+1)^2}{q+|S|}\le \#\{L:L\cap S\neq\emptyset\},$$

de donde para un `K_{s,s}` en `Z_q` hace falta

$$s\le \bigl\lfloor (q+1)\sqrt q-q\bigr\rfloor
\qquad\bigl(s^2+2qs-q(q^2+q+1)\le0\bigr).$$

| `q` | `v` | cónica: puntos / exteriores | cota Cauchy `s≤` | `max biclique Z_q` |
|---:|---:|---|---:|---:|
| 2 | 7 | `3 / 1` | 2 | **2** (exhaustivo) |
| 3 | 13 | `4 / 3` | 3 | **3** (exhaustivo) |
| 4 | 21 | `5 / 6` (`K_{5,5}`) | 6 | **6** (hiperóvalo `K_{6,6}`) |
| 5 | 31 | `6 / 10` (`K_{6,6}`) | 8 | abierto (`6..8`) |

En `PG(2,4)`, la cónica tiene 5 puntos y 5 tangentes concurrentes en el
núcleo (`1`); el **hiperóvalo** de 6 puntos corta las 21 rectas en
`{0:6, 2:15}` (no hay tangentes) y sus 6 rectas exteriores dan un
`K_{6,6}` explícito en `Z_4`. La cota Cauchy fija `s≤6`, así que el
máximo biclique de `Z_4` es exactamente `6`. La frase de Gemini «6 rectas
exteriores no pueden cubrir más de 5 puntos» es incorrecta: la conica de
5 puntos ya deja 6 exteriores y las 6 exteriores cubren 15 de 21 puntos.

### 29.3 `z(10,10;5,5)=84` exacto y familia `τ_box(K_{2k}^k)=3k+1` (`corte_29c_z1010_5_5_exacta.py/json`)

La conexión 3 de Gemini proponía solo acotar `z(10,10;5,5)` con `B`
disperso antes de cerrar. No hace falta: hay una **ley exacta de familia**
para `n=2k`:

$$\boxed{\tau_{\text{box}}(K_{2k}^k)=3k+1},\qquad
\boxed{z(2k,2k;k,k)=4k^2-3k-1}\quad(k\ge2).$$

- **Cota inferior:** filas de `B` ordenadas `d_1≤…≤d_{2k}`. La condición
  «toda `k`-tupla de filas une `≥k+1` columnas» implica
  `d_1+…+d_k≥k+1`, luego `d_k≥2`; las `k` filas restantes suman `≥2k`.
  Total `≥(k+1)+2k=3k+1`.
- **Construcción:** `k+1` filas = aristas del ciclo `C_{k+1}` sobre `k+1`
  columnas, más `k−1` filas singleton sobre las `k−1` columnas restantes.
  Total `2k` filas, peso `2(k+1)+(k−1)=3k+1`. Cualquier `k`-tupla con
  `r` singletons y `k−r` aristas de `C_{k+1}` (`r≤k−1`) cubre al menos
  `(k−r+1)+r=k+1` columnas.

Para `k=5`: `n=10`, testigo `w=16` con filas
`01,12,23,34,45,05,6,7,8,9` (perfiles de fila y columna
`(2,2,2,2,2,2,1,1,1,1)`), unión mínima de 5 filas `=6`, y
`min` de unos de `Z` por caja `5×5` `=16`. No existe perfil con `w≤15`
(`sum` de 5 menores `≥6 ⇒ d_5≥2 ⇒ total≥16`). Resultado:

$$\boxed{z(10,10;5,5)=100-16=84},\qquad \boxed{\tau_{\text{box}}(K_{10}^5)=16}.$$

La ley reproduce los valores previos exactos `k=2:7`, `k=3:10`, `k=4:13`
(`corte_15a`) y extiende la tabla a `k=5:16`, `k=6:19`, `k=7:22`,
`k=8:25` (sin MILP). Valores de la familia `k=2..6`:

| `k` | `n=2k` | `τ_box=3k+1` | `z=4k²−3k−1` |
|---:|---:|---:|---:|
| 2 | 4 | 7 | 9 |
| 3 | 6 | 10 | 26 |
| 4 | 8 | 13 | 51 |
| 5 | 10 | **16** | **84** |
| 6 | 12 | 19 | 125 |

### 29.4 Hipótesis y estrategia para §30

1. **`H29a` (diseños simétricos sin transitorio):** todos los diseños
   simétricos medidos tienen `g_t` periódico desde `t=1`; el salto
   transitorio aparece en un `3`-uniforme `3`-regular no-diseño (`v=9`,
   `9` bloques). Probar o refutar `H29a` con los siguientes diseños
   simétricos de la familia Hadamard/Paley (`2-(23,11,5)` desde residuos
   cuadráticos mód 23) y `2-(19,9,4)`; y buscar el mínimo `v` de un
   hipergrafo regular con salto (actual `v=9,k=r=3`, ¿existe en `v≤8`?).
2. **Biclique máximo de `Z_q`:** decidir `q=5` (`K_{7,7}` o `K_{8,8}`
   en `Z_5`; la cota Cauchy deja `s≤8` y la cónica da `K_{6,6}`) y
   comparar con la fórmula `⌊(q+1)√q−q⌋`, que es exacta en `q=2,3,4`.
3. **Fronteras de Zarankiewicz:** la ley `n=2k` está cerrada; quedan
   `n=2k+1` (por ejemplo `z(11,11;6,6)`, `τ_box(K_{11}^6)`) y las
   diagonales desplazadas. Para `n=2k+2` no hay ley inmediata: el perfil
   mínimo permite `d_{k+1}≤2` (el conteo por grados no fuerza `≥2`),
   así que ahí vuelve a hacer falta la búsqueda canónica en `B`.
4. **Estado:** §28 sigue congelado byte-idéntico
   (`baseline_NOTA_after28.md`, `baseline_SHA256SUMS_after28.txt`);
   §29 es aditivo y deja `costura_dag` listo para empaquetar con dos
   leyes exactas más (`z(10,10;5,5)=84`, `τ_box(K_{2k}^k)=3k+1`) y la
   corrección definitiva del teorema de deriva afín.

---

## 30. Corte 20: Paley 19/23, biclique exacto de `Z_5` y banda exacta `k≤n≤2k−1`

### 30.1 Paley 19/23 y minimidad del salto transitorio (`corte_30a_paley_y_minimo_regular.py/json`)

Se probaron los dos diseños simétricos de Paley siguientes, construidos
con el conjunto de diferencias de residuos cuadráticos en `ℤ_p` y
verificados como `2`-diseños simétricos:

| diseño | `(v,k,λ)` | `τ_t` (`t=1..2k`) | `g_t` (periodo `k`) | deriva / saltos |
|---|---|---|---:|---|
| Paley `2-(19,9,4)` | `(19,9,4)` | `4,6,8,9,12,15,17,18,19,23,25,27,28,31,34,36,37,38` | `[1,1,1,0,1,2,2,1,0]` | `+19` OK; 0 saltos |
| Paley `2-(23,11,5)` | `(23,11,5)` | `4,6,8,10,11,15,17,19,21,22,23,27,29,31,33,34,38,40,42,44,45,46` | `[1,1,1,1,0,2,2,2,2,1,0]` | `+23` OK; 0 saltos |

Con estos, **nueve diseños simétricos medidos** (Fano, `2-(7,4,2)`,
`PG(2,3)`, `2-(11,5,2)`, `2-(16,6,2)`, Hadamard `2-(15,7,3)`, `PG(2,4)`,
Paley `19` y Paley `23`) tienen `g_t` periódico desde `t=1`, sin salto
transitorio. `H29a` sigue viva.

Búsqueda de minimidad del salto transitorio en hipergrafos `r`-regulares:

- **Exhaustivo `v=6, k=3`:** de los `2^20=1 048 576` hipergrafos
  `3`-uniformes simples, hay **3435 regulares** (por `r`: `1:10, 2:75,
  3:330, 4:780, 5:1044, 6:780, 7:330, 8:75, 9:10, 10:1`). Evaluados en
  `t=1..8`, cero saltos, cero timeouts.
- **Aleatorio regular `v=4..8`** (excluyendo `(6,3)`, semilla `20261221`,
  12 intentos por caso): **251 muestras válidas**, cero saltos.
- **Conclusión:** no se halló salto en `v≤8`; `v=9, k=r=3` de §29 sigue
  siendo el mínimo conocido. (El bloque `v=6` y el aleatorio se ejecutan
  en subprocesos frescos porque HiGHS dispara una `SIGBUS` nativa tras
  acumular ~35 000 MILP en un mismo proceso; el aislamiento es
  reproducible.)

### 30.2 Biclique máximo de `Z_5`: exactamente `7` (`corte_30b_z5_biclique.c/.py/.json`)

Búsqueda exhaustiva en C sobre **todos** los subconjuntos de puntos de
`PG(2,5)` (`v=31`), verificada con reconstrucción independiente en
Python del plano y de la no-incidencia de cada ejemplo:

| `s` | `max` rectas exteriores | subconjuntos con ese máximo | `K_{s,s}` en `Z_5` | ejemplo de puntos |
|---:|---:|---:|---|---|
| 6 | 10 | 3100 | sí | `[0,1,6,12,19,25]` |
| 7 | **8** | 46500 | **sí** | `[0,1,2,6,7,20,23]` |
| 8 | 7 | 46500 | **no** | `[0,1,2,6,7,14,20,23]` |

La cota Cauchy de §29.2 da `s≤⌊6√5−5⌋=8`, pero no es ajustada en `q=5`
(`max exteriores` para `s=8` es `7`). Por tanto:

$$\boxed{\max\{s:\ K_{s,s}\subseteq Z_5\}=7}.$$

Secuencia exacta de biclique máximo del complemento de `PG(2,q)`:
`q=2:2, q=3:3, q=4:6, q=5:7`. (La frase de que `s=7` era «abierto» queda
resuelta; `q=5` ya no está abierto.)

### 30.3 Banda exacta `k≤n≤2k−1` y unión con `n=2k` (`corte_30c_banda_zarankiewicz.py/json`)

Se generalizó el conteo de perfiles de §29.3 y se obtuvo una segunda ley
de familia:

$$\boxed{\tau_{\text{box}}(K_n^k)=2n-2k+1\quad(k\le n\le2k-1)},\qquad
\boxed{z(n,n;k,k)=n^2-(2n-2k+1)}.$$

Junto con `τ_box(K_{2k}^k)=3k+1` de §29.3, queda cerrada toda la banda
`k≤n≤2k`:

- **Cota (`k≤n≤2k−1`):** filas ordenadas `d_1≤…≤d_n`. Toda `k`-tupla de
  filas une `≥n−k+1` columnas ⇒ `d_1+…+d_k≥n−k+1` ⇒ `d_k≥1` ⇒ las `n−k`
  filas restantes suman `≥n−k`; total `≥2n−2k+1`.
- **Construcción:** `w=2n−2k+1` filas singleton en columnas distintas y
  `e=2k−n−1` filas vacías (`w+e=n`). Toda `k`-tupla incluye al menos
  `k−e=n−k+1` singletons, luego une `≥n−k+1` columnas.
- **Verificación:** construcciones comprobadas para todos `(k,n)` con
  `2≤k≤7`, `k≤n≤2k`, y coincidencia exacta con los 10 valores previos
  de `corte_15a` en `k=2,3,4`.

Tabla resultante (`τ=τ_box`, `z=n²−τ`):

| `k` | `n=k` | `n=k+1` | `…` | `n=2k−1` | `n=2k` |
|---:|---|---|---|---|---|
| 2 | `τ1/z3` | — | — | `τ3/z6` | `τ7/z9` |
| 3 | `τ1/z8` | `τ3/z13` | — | `τ5/z20` | `τ10/z26` |
| 4 | `τ1/z15` | `τ3/z22` | `n6:τ5/z31` | `n7:τ7/z42` | `n8:τ13/z51` |
| 5 | `τ1/z24` | `τ3/z33` | `n7:τ5/z44; n8:τ7/z57` | `n9:τ9/z72` | `n10:τ16/z84` |

Nuevos valores exactos destacados:
`z(8,8;5,5)=57`, `z(9,9;5,5)=72`, `z(10,10;5,5)=84`,
`z(11,11;6,6)=110`, `z(12,12;6,6)=125`. El caso `z(9,9;4,4)=61` de §28
queda fuera de la banda (`n=2k+1`) y sigue siendo una frontera propia.

### 30.4 Hipótesis y estrategia para §31

1. **`H29a/H30a` (diseños simétricos):** probar Paley `2-(31,15,7)` y
   diseños simétricos no Paley (p.ej. `2-(16,6,2)` ya probado; explorar
   diseños de Hadamard/orden mayor) para confirmar o romper la
   periodicidad desde `t=1`; el mínimo regular con salto conocido sigue
   siendo `v=9,k=r=3`.
2. **`H30b` (estructura del gap):** los patrones de Paley (`λ=4,5`,
   máximo gap `2`) y de `PG(2,q)` (escalera `0,1,…,k−2,0`) sugieren que
   `g_t` depende de `(λ,k)` y no solo de `(v,k)`; comparar con biplanos
   `λ=2` y `2-(11,5,2)`/`2-(16,6,2)`.
3. **Bicliques de `Z_q`:** decidir `q=7` (cota Cauchy `s≤14`; ¿la
   secuencia `2,3,6,7` sigue cerca de `q+2`?) y buscar una fórmula
   geométrica para el máximo, ya que Cauchy no es ajustada en `q=5`.
4. **Zarankiewicz:** toda la banda `k≤n≤2k` está cerrada; atacar
   `n=2k+1` (p.ej. `z(11,11;5,5)`, con cota por perfiles `w≥19`) y
   `n=2k+2`, donde el conteo de grados no fija `d≥2` y hace falta
   búsqueda canónica en `B`.
5. **Estado:** §29 conserva hash byte-idéntico en
   `baseline_NOTA_after29.md`/`baseline_SHA256SUMS_after29.txt`; §30 es
   aditivo, con el manifiesto ampliado a 150 entradas.

---

## 31. Corte 21: cotas de `z(11,11;5,5)` y Paley `2-(31,15,7)` parcial

### 31.1 `z(11,11;5,5)`: `w≤20` imposible, testigo `w=23` → `98≤z≤100` (`corte_31a_z1111_5_5.py/json`)

En la banda abierta `n=2k+1=11`, `k=5`, la condición en `B=1−Z` es que
toda `5`-tupla de filas de `B` una `≥7` columnas. Filas ordenadas
`d_1≤…≤d_11`; la suma de las `5` menores debe ser `≥7`.

- **`w≤18`:** imposible por conteo: `sum_{1..5} d_i≥7 ⇒ d_5≥2 ⇒` las
  `6` filas restantes suman `≥12`; total `≥19`.
- **Enumeración exacta de perfiles:** `w=19` tiene **2** perfiles y
  `w=20` tiene **4**. Todos se descartan por argumentos de soportes:

| `w` | perfil descendente | obstrucción |
|---:|---|---|
| 19 | `(2^9,1,0)` | vacía + singleton + 3 aristas exige 5 soportes disjuntos (`union=7`): 9 aristas disjuntas + singleton = 19 columnas `>11` |
| 19 | `(2^8,1^3)` | 2 aristas + 3 singleton exige 5 soportes disjuntos: 8 aristas disjuntas + 3 singleton = 19 `>11` |
| 20 | `(3,2^8,1,0)` | vacía + 3 aristas + singleton: 8 aristas disjuntas y ajenas al singleton = 17 `>11` |
| 20 | `(2^10,0)` | vacía + 4 aristas exige toda 4-tupla cubra `≥7`; sin componente de `3` aristas conexas, el máximo de aristas en `11` vértices es `7<10` |
| 20 | `(3,2^7,1^3)` | 2 aristas + 3 singleton: 7 aristas disjuntas + 3 singleton = 17 `>11` |
| 20 | `(2^9,1^2)` | 3 aristas + 2 singleton exige toda 3-tupla cubra `≥5` (sin componente conexa de `3` aristas): máximo `7<9` aristas |

Por tanto **`w≥21`** y `z(11,11;5,5)≤100`.

**Testigo `w=23`** (encontrado por annealing en C y verificado de forma
independiente):

- filas (`sets`): `[3,9], [0,1,8], [5], [6,7], [3,8], [0,4,9], [4,6,8], [4,10], [1,10], [2], [0,7]`;
- máscaras hex: `0208,0103,0020,00c0,0108,0211,0150,0410,0402,0004,0081`;
- perfil `(3,3,3,2,2,2,2,2,2,1,1)`, unión mínima de 5 filas `=7`,
  mínimo de unos de `Z` por caja `5×5` `=14`.

Luego **`z(11,11;5,5)≥121−23=98`**, y queda:

$$\boxed{98\le z(11,11;5,5)\le100},\qquad
\boxed{21\le\tau_{\text{box}}(K_{11}^5)\le23}.$$

Estado exacto de `w=21,22`: la búsqueda canónica en C (truncada a `5·10^6`
nodos por perfil, 7 y 12 perfiles) no halló testigos; annealing C
(`10^8` movimientos) dio mínimo de violaciones `12` en `w=21` y `4` en
`w=22`; ninguno es prueba de imposibilidad. Hipótesis `H31a`: si
`w=21,22` se descartan, `z(11,11;5,5)=98` y `τ_box(K_{11}^5)=23=3·5+8`,
que se alinea con `τ_box(K_9^4)=20=3·4+8` (el caso pequeño `k=3` da
`τ_box(K_7^3)=16≠17`).

### 31.2 Paley `2-(31,15,7)` parcial (`corte_31b_paley31_parcial.py/json`)

Diseño de Paley hallado y verificado (`2-(31,15,7)`, `λ=7`). El cálculo
MILP se volvió costoso a partir de `t=3`:

| `t` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `τ_t` | 4 | 6 | 9 | 11 | 13 | 14 | 15 | 19 | 21 | 23 | 25 | 27 | 29 | 30 | 31 | 35 | 37 |
| `g_t` | 1 | 1 | 2 | 2 | 2 | 1 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 0 | 1 | 1 |

- Primer periodo de `g_t` (`t=1..15`):
  `[1,1,2,2,2,1,0,2,2,2,2,2,2,1,0]`.
- `t=16,17` repiten `g=1,1`; no hay salto en las transiciones `t=1,2`.
- `t=18` (esperado `g=2`, `τ=40`) expiró con 25 s, 60 s y 120 s en las
  corridas formales; una corrida aislada previa lo dio en 54.8 s, pero
  no es reproducible. Queda pendiente `t=18..30` para completar el
  segundo periodo.
- `H29a`: 9 diseños simétricos con periodo completo verificado (los de
  §30.1) + Paley `31` parcial.

### 31.3 Estrategia para §32

1. **Decidir `w=21,22` en `z(11,11;5,5)`:** cerrar con argumentos de
   componentes de grafo perfil a perfil (los profiles tienen `5`–`11`
   aristas de tamaño `2`, y los de `w=21` con filas vacías ya caen por
   las mismas obstrucciones de soportes). Si se prueba `w=21,22`
   imposibles, `z(11,11;5,5)=98` exacto y se formula la frontera
   `n=2k+1`.
2. **Paley 31:** reanudar desde `t=18` con simetría cíclica/cortes del
   `2-(31,15,7)` o resolver con otro solver/estrategia; no es bloqueo
   conceptual, solo costo MILP. Después probar un Paley más (`p=43`,
   `2-(43,21,10)`) solo si el rango `t=1..k` se mantiene barato.
3. **`H30b` (gap vs λ):** confrontar patrones `g_t` de Paley `19,23,31`
   con la escalera de `PG(2,q)`; el patrón de Paley `31` (`[1,1,2,2,2,1,0,2,2,2,2,2,2,1,0]`) sigue siendo de máximo `2` como `λ=4,5`.
4. **Biclique `Z_7`:** pendiente de decidir; la cota Cauchy permite
   `s≤14` y la secuencia exacta `2,3,6,7` no alcanza `q+2` en `q=5`.
5. **Estado:** §30 queda sellado en
   `baseline_NOTA_after30.md`/`baseline_SHA256SUMS_after30.txt`; §31 es
   aditivo y el manifiesto pasa a 154 entradas.

---

## 32. Corte 22: `z(11,11;5,5)=98`, Paley 31 completo y `Z_7` biclique 13

### 32.1 `z(11,11;5,5)=98` exacto (`corte_32a_z1111_5_5_exacta.py/json`)

Se completó la clasificación de los perfiles de filas de `B=1−Z` con
`w≤22`: además de los `2` de `w=19` y `4` de `w=20` de §31.1, hay `7`
perfiles en `w=21` y `12` en `w=22`. Los `25` perfiles quedan
descartados por obstrucciones de soportes/componentes (incluyendo el
punto delicado de filas repetidas: donde el perfil lo permite, dos
aristas repetidas + dos aristas cubrirían `≤6` columnas, o forzarían un
matching de `8` aristas en `11` columnas; en `w=22` el perfil `(2^11)`
se elimina por clasificación de componentes simples `≤4` aristas y el
caso de una única arista repetida por las particiones `4+3+3` y
`3+3+3+1`, que violan la unión mínima `7`). Por tanto **`w≥23`**.

El testigo `w=23` ya verificado en §31.1 da `w≤23`. Luego:

$$\boxed{\tau_{\text{box}}(K_{11}^5)=23},\qquad
\boxed{z(11,11;5,5)=121-23=98}.$$

Esto confirma `H31a` y sugiere la frontera:
`τ_box(K_{2k+1}^k)=3k+8`, `z(2k+1,2k+1;k,k)=4k²+k−7` para `k≥4`
(`k=4: 20/61`, `k=5: 23/98`; `k=3` es excepción `16/33` frente a `17/32`).

### 32.2 Paley `2-(31,15,7)` completo (`corte_32b_paley31_completo.py/json`)

Con la ruptura de simetría cíclica `x_0≤x_i` (rotar el mínimo a la
posición 0) el MILP se volvió tratable: `t=18` bajó de timeout a ~12 s y
se cerró `t=1..30` completo:

| `t` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `τ_t` | 4 | 6 | 9 | 11 | 13 | 14 | 15 | 19 | 21 | 23 | 25 | 27 | 29 | 30 | 31 |
| `g_t` | 1 | 1 | 2 | 2 | 2 | 1 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 0 |

| `t` | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `τ_t` | 35 | 37 | 40 | 42 | 44 | 45 | 46 | 50 | 52 | 54 | 56 | 58 | 60 | 61 | 62 |
| `g_t` | 1 | 1 | 2 | 2 | 2 | 1 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 0 |

- `g_t` tiene **periodo exacto 15** y `τ_{t+15}=τ_t+31` en los 31
  desplazamientos; cero saltos transitorios.
- `H29a` pasa a **10 diseños simétricos con periodo completo
  verificado** (Fano, `2-(7,4,2)`, `PG(2,3)`, `2-(11,5,2)`,
  `2-(16,6,2)`, Hadamard `2-(15,7,3)`, `PG(2,4)`, Paley `19,23,31`).
- Observación `H30b`: en los tres Paley, `g_λ=0` y `g_k=0`
  (`19: λ=4,k=9`; `23: λ=5,k=11`; `31: λ=7,k=15`) y el máximo de `g_t`
  es `2`; los patrones varían con `λ` de forma no trivial.

### 32.3 Biclique máximo de `Z_7`: exactamente 13 (`corte_32c_z7_biclique.py/json`)

En `PG(2,7)` (`v=57`, rectas de tamaño 8), la cota Cauchy de §29.2 da
`s≤⌊8√7−7⌋=14`. Se formuló el biclique balanceado exacto en el
complemento de incidencia (114 binarias, 456 restricciones de
incidencia, `∑x=∑y=s`) con simetría `PGL(3,7)` fijando un anti-flag
`(p_0,L_0)` (`p_0∉L_0`), que es transitiva sobre pares no incidentes:

- **Control `s=13`:** factible en 1.1 s; testigo verificado:
  puntos `[0,3,6,10,13,17,20,23,25,38,39,51,53]`,
  rectas `[0,3,7,9,13,17,20,30,35,45,48,52,56]`, sin incidencias.
- **`s=14`:** **infactible** (HiGHS status 8, 70.1 s) aun con la
  simetría fijada; como Cauchy ya limita `s≤14`:

$$\boxed{\max\{s:\ K_{s,s}\subseteq Z_7\}=13}.$$

Secuencia exacta de biclique máximo del complemento de `PG(2,q)`:
`q=2:2, q=3:3, q=4:6, q=5:7, q=7:13` (`q=6` no es potencia de primo).

### 32.4 Estrategia para §33

1. **Probar/romper `H32a` (`n=2k+1`):** el perfil ganador para `k=5` es
   `(3,3,3,2^6,1^2)` y para `k=4` `(3,3,3,2^5,1)`; el patrón general
   `3^3, 2^{k+1}, 1^{k-3}` suma `3k+8`. Atacar `k=6` (`n=13`,
   `τ_target=26`, `z=143`): buscar testigo con ese perfil por
   annealing/canónica y clasificar perfiles `w≤25` (`w≥3k+4=22`).
2. **`Z_8`/`Z_9`:** decidir el siguiente biclique máximo (`PG(2,8)`
   `v=73` rectas de 9; Cauchy `s≤17`; `PG(2,9)` si se quiere) con el
   mismo MILP simétrico, o buscar fórmula geométrica que explique
   `2,3,6,7,13`.
3. **`H29a`:** probar Paley `2-(43,21,10)` con la misma ruptura
   `x_0≤x_i` (empezar por `t=1..k` para ver si es barato); y buscar un
   contraejemplo regular fuera de diseño con `v` mínimo `<9` por
   clasificación exacta de `v=7,8` (el exhaustivo actual es `v=6,k=3`
   más muestreo).
4. **`H30b`:** formalizar la conjetura `g_λ=0` y `g_k=0` para diseños
   simétricos; comprobar si se debe a una identidad de la matriz de
   incidencia o a la construcción Paley.
5. **Estado:** §31 queda sellado en
   `baseline_NOTA_after31.md`/`baseline_SHA256SUMS_after31.txt`; §32 es
   aditivo y el manifiesto pasa a 160 entradas.

---

## 33. Corte 23: `H32a` refutada en `k=6` (`τ_box(K_13^6)=27`), Paley 43 dirigido y partición de simetría en `Z_8`/`Z_9`

§32 dejó `H32a` como conjetura (`τ_box(K_{2k+1}^k)=3k+8`), `H30b` como
observación en tres Paley, y `Z_8`/`Z_9` como siguiente biclique. El corte 23
reasigna los tres frentes: **`H32a` cae ya en `k=6`** (no sólo
asintóticamente), `g_λ=g_k=0` pasa a teorema, y `Z_8` queda cerrado por doble
conteo con `max biclique = 16`. La sonda `corte_33a_verificacion_teoria.py`
hace la higiene; `sat_k6_lex.py` + `run_sat_profiles.py` deciden `k=6`;
`corte_33c_paley43_dirigido.py` ataca el falsador dirigido de `H33b`; y
`corte_33d_z8_z9_particion.py` + `corte_33d_cierre_z8.py` cierran `Z_8` y
acotan `Z_9`.

### 33.1 Higiene: cotas, identidades universales y testigo de `Z_7`

**`H32a` rebajada a régimen pequeño.** La reescritura del perfil por exceso
(`w = 26 - (2a_0+a_1) + E_R`, `E_R = Σ_{j≥3}(j-2)a_j`), junto con la
condición de expansión `|N(S)| ≥ k+2` para toda `S` de `k` filas, produce la
desigualdad necesaria

```
E_R + q_R + |M_R| ≤ 4      (w = 3k+8, con |R_2| ≥ t = k - a_0 - a_1)
```

y la simétrica en columnas. Para `k` grande (`k ≥ 524` en la cuenta de
palomar de §33) esa desigualdad contradice la existencia de suficientes
filas de grado 2: luego **ninguna fórmula lineal `3k+c` sobrevive
asintóticamente**. Eso rebaja `H32a` a una ventana corta de `k` y, como se ve
en §33.2, la ventana ni siquiera llega a `k=6`.

**`g_λ=0` y `g_k=0` son teoremas en todo diseño simétrico.** En
`2-(v,k,λ)` con `0<λ<k`: `g_k=0` porque `x=1_V` da `τ_k ≤ v = ⌈vk/k⌉`;
`g_λ=0` porque `λ(v-1)=k(k-1)` da `vλ/k = k-1+λ/k ∈ (k-1,k)`, luego
`⌈vλ/k⌉=k`, y cualquier bloque `x=1_{B_0}` tiene peso `k` y cubre todo bloque
exactamente `λ` veces. Para Paley `2-(2k+1,k,(k-1)/2)` además
`g_{k-1} = ⌊v/k⌋ - 1 = 1` quitando un punto. La sonda lo verifica en
Paley 19, 23 y 31 (`g_λ=g_k=0`, `g_{k-1}=1` en los tres, `corte_33a`).

**Biclique de `Z_7`: espectro, colinealidad y estabilizador.** El testigo
`K_{13,13}` de §32.3 tiene, respecto de las `44` rectas fuera de `T`,
espectro de intersección `{1:2, 2:24, 3:18}` (promedio `104/44 ≈ 2.364`),
máximo de puntos colineales `m = 3`, y estabilizador en `PGL(3,7)` de orden
**6** (tanto para `(S,T)` como para `S` sola, calculado por marcos ordenados
en `corte_33a`). No es un arco ni una órbita coherente de Singer grande: es
una configuración pequeña con simetría `S_3` residual.

**Cotas espectrales y exclusión de `s=21` en `Z_9`.** Con `n=q²+q+1`,
`d=q+1` y valores singulares no triviales `√q`,

```
s(Z_q) ≤ n√q / (q+1+√q)
```

da `q=2:2.24 (2)`, `q=3:3.93 (3)`, `q=4:6.00 (6)`, `q=5:8.42 (7)`,
`q=7:14.17 (13)`, `q=8:17.46 (17)`, `q=9:21.00`. En `Z_9` Desarguesiano la
igualdad `s=21` obliga a que cada recta fuera de `T` corte a `S` en
`21·10/70=3` puntos, i.e. un `(21,3)`-arco maximal; el teorema de
Ball–Blokhuis–Mazzocca (1997) prohíbe arcos maximales no triviales para `q`
impar, así que **`s=21` queda descartado gratis** y `s ≤ 20` es el único
techo abierto (los planos no Desarguesianos de orden 9 quedan anotados).

### 33.2 Zarankiewicz `k=6`, `n=13`: `τ_box(K_13^6)=27` exacto; `H32a` refutada

**Poda exacta de perfiles para `w=26`.** De las `2164` particiones de `26`
en `≤13` filas no negativas (i.e. perfiles de fila), `1713` tienen
`a_0+a_1 > 6`: seis filas de grado `≤1` dan unión `≤6 < 8`, imposibles. De
las `451` restantes, `419` tienen `a_2 ≥ t` y `E_R > 4` (la identidad
`2a_0+a_1=E_R` vale para todo perfil de `w=26`), así que caen por la cota de
§33.1; quedan **`27` perfiles de la cota** y **`5` con `a_2 < t`** (donde la
cota no aplica y se prueban directamente). Los **`32`** se codificaron en
SAT con variables `x_{ij}`, auxiliares `OR` por `(S de 6 filas, columna)`,
cardinalidad `≥8` por `S` y ruptura de simetría lexicográfica en filas y
columnas (`sat_k6_lex.py`, Glucose42): **`32/32 UNSAT`**, cero timeouts
(`sat_k6_profiles_resultado.json`, `corte_33b_cierre_k6.py`). Como añadir
unos preserva la cobertura, `w ≤ 26` es imposible: **`τ_box(K_13^6) ≥ 27`**.

**Testigo `w=27`.** La búsqueda local en C (`anneal_k6.c`) sobre el perfil
`(3^3,2^7,1^3)` llegó a penalización 2; añadir el único 1 en la celda
`(8,10)` repara las dos únicas cajas `6×6` violadas y produce el testigo

```
filas = [[4,11,12],[6,10,12],[2,3,7],[1,12],[1,7],[2,11],[6,9],
         [2,10],[3,4,10],[3,9],[5],[0],[8]]
perfil = (3^4,2^6,1^3),  w = 27,  coldeg = (3^4,2^6,1^3)
```

verificado en filas y columnas (`testigo_k6_w27.json`, `corte_33b_cierre_k6`).
Por tanto

$$\boxed{\tau_{\text{box}}(K_{13}^{6})=27},\qquad
\boxed{z(13,13;6,6)=169-27=142}.$$

La secuencia exacta queda `k=3:16, k=4:20, k=5:23, k=6:27`: el incremento ya
no es `+3` constante, y `H32a` (`3k+8 = 26`) es **falsa ya en `k=6`** con
defecto `+1`. Esto es exactamente el falsador directo de `H33a`: el defecto
`τ_box - (3k+8)` se vuelve positivo antes de que el perfil de exceso `≤4`
deje de existir; el umbral `k_corte` queda por debajo de `6`.

### 33.3 Paley `2-(43,21,10)`: dirigido a `H33b` y `H_BINARIO_PALEY`

Se construyó Paley 43 (`p=43, k=21, λ=10`, residuos cuadráticos de tamaño 21)
y se verificaron los parámetros `λ(v-1)=k(k-1)` y `λ` intersecciones por par.
Los valores dirigidos (`corte_33c_paley43_dirigido.py/json`), con ruptura
cíclica `x_0 ≤ x_i` en el MILP entero:

| `t` | 1 | 11 (`λ+1`) | 12 (`λ+2`) | 17 | 18 | 19 | 22 (`k+1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `τ_t` | 4 | 25 | 27 | 37 | 39 | 41 | 47 |
| `⌈43t/21⌉` | 3 | 23 | 25 | 35 | 37 | 39 | 46 |
| `g_t` | 1 | 2 | 2 | 2 | 2 | 2 | 1 |

* **Complemento binario** (`y=1-x`, `Ay ≤ j·1`): `α_2=2` (`t=19`,
  `τ_bin=41`), `α_3=4` (`t=18`, `τ_bin=39`), `α_4=6` (`t=17`,
  `τ_bin=37`). El MILP entero general da exactamente los mismos `τ_t` en
  `17,18,19`, así que en este rango **`H_BINARIO_PALEY` se sostiene**: no hay
  ganancia no binaria en la meseta.
* **Periodicidad:** `τ_22 = 47 = τ_1 + 43` y `g_22 = g_1 = 1`; el periodo
  exacto `k=21` se confirma en el primer desplazamiento `t=1→22`.
* **`H33b` no se falsa todavía:** el máximo `g_t` medido en la meseta y en
  `t=11,12` sigue siendo `2`, igual que en Paley 31; `t=11` (`λ+1`) salta con
  `g=2`, no con `g≥3`. El barrido completo `t=2..21` queda pendiente (sólo se
  corrieron los `t` dirigidos).

### 33.4 `Z_8` y `Z_9`: partición por terna colineal + punto exterior

**`Z_8` tiene `max biclique = 16`.** La búsqueda local encuentra `K_{16,16}`
verificado (`corte_33d_Z8_s16_testigo.json`, `S` y `T` de 16 puntos/rectas sin
incidencias). Para `s=17`, la imposibilidad es **puro doble conteo**: si `S`
tiene 17 puntos y `n_i` cuenta rectas con `i` puntos de `S`, entonces

```
Σ n_i = 73,   Σ i n_i = 17·9 = 153,   Σ C(i,2) n_i = C(17,2) = 136.
```

Para todo `i≥1`, `(2/3)i − (1/3)C(i,2) ≤ 1` (el máximo está en `i=2,3`),
luego sumando

```
N_meet = Σ_{i≥1} n_i ≥ (2/3)·153 − (1/3)·136 = 170/3,
n_0 = 73 − N_meet ≤ 49/3 = 16.333... < 17.
```

Un `K_{17,17}` exigiría `n_0 ≥ 17` rectas disjuntas: contradicción. (El LP
del mismo sistema da `max n_0 = 16.333`, confirmado por `corte_33d_cierre_z8`.)
Así `Z_8` queda cerrado: `2,3,6,7,13,16` para `q=2,3,4,5,7,8`.

**`Z_9`: `K_{19,19}` existe; `s=20` es el único hueco.** Búsqueda local
guardada y verificada (`corte_33d_Z9_s19_testigo.json`, 19 puntos y 19 rectas
sin incidencias); el SAT con terna fija (Glucose42) y el MILP con `s=20`
(`corte_33d_Z9_s20_milp.json`: HiGHS status 13, time limit 300 s, sin testigo
ni prueba de infactibilidad) no deciden `s=20`; la cota espectral + BBM deja
`19 ≤ s ≤ 20`. Las ecuaciones de diseño
para `s=20` sí son factibles (`n_0=20` con `n_2=16,n_3=52,n_4=3`, o máximo LP
`n_0=21` con `n_2=10,n_3=60`), así que el conteo no cierra el caso: es el
siguiente blanco exacto.

### 33.5 Lectura cruzada y estado

El patrón de §33 confirma la lectura de las otras pestañas: el defecto no vive
en el grado local sino en la **frontera** (`q_R+|M_R|` en Zarankiewicz; el
salto en `t=λ+1` en Paley; la terna colineal en `Z_q`). En `k=6` la cota de
frontera `E_R+q_R+|M_R|≤4` es exactamente lo que reduce `2164` perfiles a
`32`, y el SAT decide el resto en segundos/minutos con ruptura lexicográfica.
`H29a` suma un diseño más con periodo verificado en el primer desplazamiento
(Paley 43 en `t=1→22`), y `H32a` deja de ser conjetura abierta: es falsa en
`k=6` y sólo puede sobrevivir, si acaso, en `k≤5` (donde ya estaba verificada
para `k=4,5`).

**Estado:** §32 queda sellado en
`baseline_NOTA_after32.md`/`baseline_SHA256SUMS_after32.txt`; §33 es aditivo y
el manifiesto se regenera al final. Nuevos archivos: `corte_33a_*`,
`anneal_k6.c`, `sat_k6.py`, `sat_k6_case.py`, `sat_k6_lex.py`,
`run_sat_profiles.py`, `sat_k6_profiles_resultado.json`, `testigo_k6_w27.json`,
`corte_33b_cierre_k6.*`, `corte_33c_paley43_dirigido.*`,
`corte_33d_z8_z9_particion.py`, `corte_33d_Z8_s16_testigo.json`,
`corte_33d_Z9_s19_testigo.json`, `corte_33d_cierre_z8.py`,
`corte_33d_cierre.json`.

### 33.6 Cierre del barrido Paley 43 y frontera refinada de `Z_9` (`s=20`)

**Paley `2-(43,21,10)` completo (`t=1..21`).** Con `corte_33f_paley43_completo.py`
se reunieron testigos verificados para todos los `t` y se calculó
`g_t = τ_t − ⌈43t/21⌉`:

| `t` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `τ_t` | 4 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 20 | 21 | 25 | 27 | 29 | 31 | 33 | 35 | 37 | 39 | 41 | 42 | 43 |
| `g_t` | 1 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 0 |

* **`H33b` sobrevive al barrido completo:** `max_{1≤t≤21} g_t = 2`; los ceros
  son exactamente `t=λ=10` y `t=k=21`, con `g_{λ+1}=g_{11}=2`,
  `g_{k-1}=g_{20}=1` y `g_1=1`; sin saltos transitorios.
* **`t=22`:** `τ_22=47=τ_1+43`, `g_22=1=g_1`; primer desplazamiento del
  periodo `k=21` confirmado.
* **Optimalidad de `t=4..7`** (`corte_33f_optimalidad_t4_7.*`):
  `t=4` cerró `OPTIMAL=11` en CP-SAT (51.9 s). Para `t=5,6,7`, HiGHS con la
  restricción no binaria `x_0≥2` (rotación cíclica) da mínimo `13,15,17`; y
  CP-SAT binario con `x_0=0` y `Σx≤τ_t−1` es `INFEASIBLE` en `12,14,16`
  (95.2, 101.9, 98.8 s). Luego los óptimos son `11,13,15,17`.
* **Complemento binario en `t=5`:** `j=16` (`Ay≤16`) da `α_16=30` y
  `τ_bin=13`, igual al óptimo entero; `H_BINARIO_PALEY` se sostiene también en
  `t=4..7` (además de `17,18,19` de §33.3).

**`Z_9`: reducción exacta de `s=20` a dos distribuciones.** Si `|S|=20` y
`n_0(S)≥20` (necesario para `K_{20,20}`), las ecuaciones de diseño
`Σn_i=91`, `Σi n_i=200`, `ΣC(i,2)n_i=190` junto con la cota MILP `n_6=...=n_10=0`
(`n_5≤1`, `n_4≤3`) dejan exactamente seis distribuciones:

| caso | `n_0` | `n_1` | `n_2` | `n_3` | `n_4` | `n_5` |
|---|---:|---:|---:|---:|---:|---:|
| A | 21 | 0 | 10 | 60 | 0 | 0 |
| B | 20 | 3 | 7 | 61 | 0 | 0 |
| C | 20 | 2 | 10 | 58 | 1 | 0 |
| D | 20 | 1 | 13 | 55 | 2 | 0 |
| E | 20 | 0 | 16 | 52 | 3 | 0 |
| F | 20 | 0 | 15 | 55 | 0 | 1 |

Se atacaron por máxima colinealidad `m=max_L |L∩S|` con `p_1,p_2,p_3`
colineales en `L_0`, `p_4` exterior y estabilizador trivial:

* **`m=3` (casos A,B):** `corte_33e_z9_s20_sat.py 3`, Glucose42, con `≤3` en
  toda recta y `Σy=20` rectas disjuntas: **UNSAT en 75.85 s** (6352 vars,
  13306 cláusulas).
* **`m=5` (caso F):** `corte_33e_z9_s20_sat.py 5:i`, las `C(7,2)=21` posiciones
  de los dos puntos restantes en `L_0` (PGL(2,9) es 3-transitivo) y `≤3` en
  toda recta distinta de `L_0`: **21/21 UNSAT**, tiempo máximo 128.71 s.
* **`m=4` (casos C,D,E):** CP-SAT con distribución exacta
  (`corte_33e_z9_s20_cpsat_m4.py`): **C UNSAT/INFEASIBLE en 59.9 s**;
  **D y E quedan UNKNOWN tras 600 s**; el modelo compacto
  `corte_33e_z9_s20_u.py` (con `u_l` 4-secante y `z_l` recta disjunta como
  refuerzo) también agotó 900 s sin decidir (`corte_33e_z9_s20_u_D/E.json`).
* **Estado:** `K_{19,19}` verificado; `s=20` sólo puede existir en las
  distribuciones D (`n_4=2`) o E (`n_4=3`), es decir `m=4`. Si D y E son
  infactibles, `s(Z_9)=19` y la secuencia suma `q=9:19`; hoy
  `19 ≤ s(Z_9) ≤ 20`. La búsqueda local en C (`anneal_z9.c`) sobre 20 puntos
  no supera `n_0=18`, consistente con `s=19`, pero no es prueba.

**Archivos nuevos de §33.6:** `corte_33e_z9_s20_sa.py`,
`anneal_z9.c`, `z9_inc.txt`, `corte_33e_z9_s20_sat.py`,
`corte_33e_z9_s20_sat.json`, `corte_33e_z9_s20_sat_m5_*.json`,
`corte_33e_z9_s20_cpsat_m4.py` (+ `corte_33e_z9_s20_cpsat_m4_*.json`),
`corte_33e_z9_s20_u.py` (+ `corte_33e_z9_s20_u_*.json`),
`corte_33e_z9_s20_resumen.json`, `corte_33f_paley43_completo.py/json`,
`corte_33c_paley43_opt.py`, `corte_33f_optimalidad_t4_7.py/json`.

## 34. Corte 24: cierre de `Z_9` (`s(Z_9)=19`) y test quirúrgico en Paley 47

### 34.1 `Z_9` (`s=20`): cierre exacto fijando las rectas 4-secantes

La reducción de §33.6 dejaba `s=20` sólo en las distribuciones D
(`n_4=2`: `[n_0,n_1,n_2,n_3,n_4]=[20,1,13,55,2]`) y E (`n_4=3`:
`[20,0,16,52,3]`). Se descarta a mano la órbita de tamaño `13` del ciclo de
Singer en `PG(2,9)`: es un subplano de Baer `PG(2,3)` y sus `13` rectas ya son
4-secantes, incompatibles con `n_4=2,3`; añadir la órbita de `7` no puede
caer en D ni en E.

Con `corte_34a_z9_s20_rectas_fijas.py` se fijan explícitamente las 2 o 3
rectas 4-secantes y se rompe la simetría de `PGL(3,9)`:

* **D (`n_4=2`):** `L_X={x=0}`, `L_Y={y=0}`; dos subcasos por
  `p=L_X∩L_Y` en `S` o fuera de `S`. El estabilizador residual
  `AGL(1,9)×AGL(1,9)` fija dos puntos canónicos (`t=0,1`) en cada recta.
* **E concurrente:** `L_X,L_Y,L_XY={x+y=0}`; `p` en `S` o fuera;
  se fijan `t=0,0,1` en las tres rectas (residual trivial).
* **E triángulo:** `L_X,L_Y,L_Z` con vértices
  `[0:0:1],[0:1:0],[1:0:0]`; `r=0,1,2,3` vértices en `S`; el toro diagonal
  fija `t=1` en `L_X` y en `L_Y`.

El modelo CP-SAT usa la distribución exacta `w_{L,k}` y, además, las
identidades locales implicadas para todo punto `P` (dentro o fuera de `S`):

```
-r_0(P) + r_2(P) + 2 r_3(P) + 3 r_4(P) = 10 + 9 x_P,   r_0(P) ≤ 10(1-x_P)
```

donde `r_k(P)=#{L∋P : |L∩S|=k}` y `n_i=0` para `i≥5` (consecuencia de que,
con `n_0≥20` y `n_4∈{2,3}`, las únicas soluciones enteras de las ecuaciones de
diseño son D y E; verificado por enumeración exacta en `corte_34c`).

| subcaso | `status` | tiempo (s) |
|---|---:|---:|
| `D_p_in` | INFEASIBLE | 0.98 |
| `D_p_out` | INFEASIBLE | 28.95 |
| `E_conc_in` | INFEASIBLE | 1.09 |
| `E_conc_out` | INFEASIBLE | 3.75 |
| `E_tri_r0` | INFEASIBLE | 37.62 |
| `E_tri_r1` | INFEASIBLE | 15.07 |
| `E_tri_r2` | INFEASIBLE | 0.79 |
| `E_tri_r3` | INFEASIBLE | 0.84 |

**Conclusión.** Los ocho subcasos son `INFEASIBLE` (CP-SAT, OR-Tools 9.15,
`workers=1`, límite 120 s), luego no existe `S` de 20 puntos con `n_0≥20` en
D ni en E. Como `K_{19,19}` está verificado en §33.4
(`corte_33d_Z9_s19_testigo.json`), se cierra

```
s(Z_9)=19,   secuencia q=2,3,4,5,7,8,9:  2, 3, 6, 7, 13, 16, 19.
```

### 34.2 Paley `2-(47,23,11)`: test quirúrgico de la ley de `g_t`

Para `p=47`, `k=23`, `λ=11`, bloques = traslados de los residuos cuadráticos
módulo 47. Se midió `τ_t` y `g_t = τ_t − ⌈47t/23⌉` sólo en
`t ∈ {1,10,11,12,22,23,24}` con MILP entero exacto
(`scipy.optimize.milp`/HiGHS, `mip_rel_gap=0`, ruptura cíclica `x_0≤x_i`):

| `t` | `τ_t` | `⌈47t/23⌉` | `g_t` | predicción |
|---:|---:|---:|---:|---:|
| 1 | 4 | 3 | 1 | 1 |
| 10 | 22 | 21 | 1 | 1 |
| 11 | 23 | 23 | 0 | 0 |
| 12 | 27 | 25 | 2 | 2 |
| 22 | 46 | 45 | 1 | 1 |
| 23 | 47 | 47 | 0 | 0 |
| 24 | 51 | 50 | 1 | 1 |

Los siete valores son óptimos probados (HiGHS estado 0) y coinciden con la ley
extrapolada de Paley 43: `g_t=0` en `{λ,k}={11,23}`, `g_t=1` en
`{1,λ−1,k−1,k+1}={1,10,22,24}` y `g_{λ+1}=g_{12}=2`. Además
`τ_24=51=τ_1+47`, primer desplazamiento del periodo `k=23` observado en
Paley 47. Esto es evidencia medida en un rango finito (no prueba para todo
`p≡3 (mod 4)`); `H_BINARIO_PALEY` y la periodicidad general
`τ_{t+k}=τ_t+v` quedan como corolarios abiertos.

### 34.3 Verificación y archivos nuevos

`corte_34c_verificacion.py` (sólo stdlib, `RC 0`) comprueba: geometría de
`PG(2,9)`; unicidad de D/E para `n_0≥20`, `n_4∈{2,3}`; la identidad local
sobre 50 subconjuntos deterministas de 20 puntos; las acciones canónicas
(`AGL(1,9)` 2-transitiva, grupo concurrente de orden 648, toro del triángulo);
los recibos JSON de 34a/34b; el testigo `K_{19,19}`; y la periodicidad
observada `τ_24=τ_1+47`. Deja `corte_34c_verificacion.json` con
`todas_ok: true`.

**Archivos nuevos de §34:** `corte_34a_z9_s20_rectas_fijas.py`
(+ `.json`), `corte_34b_paley47_quirurgico.py` (+ `.json`),
`corte_34c_verificacion.py` (+ `.json`).
