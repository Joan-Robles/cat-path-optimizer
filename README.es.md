# cat-path-optimizer

*[English](README.md) · Español*

Motor de reglas y simulación en R para *No sin mi gato* (*Chabyrinthe*, Antoine Bauza, Cocktail Games, 2007), un juego de cartas en el que se rotan e insertan cartas de canaletas para llevar gatos callejeros hasta un hogar. El objetivo del repositorio es explorar heurísticas y algoritmos que mejoren las decisiones de juego.

## Reglas implementadas

Según el reglamento oficial:

- **Tablero:** 4×4 cartas de canaleta. Las esquinas superior derecha e inferior izquierda llevan una curva mirando hacia adentro del tablero (S–O y N–E). Las otras 14 cartas salen al azar, con orientación al azar entre las orientaciones distintas de cada una. Las cartas sobrantes forman el mazo, boca abajo.
- **Anillo exterior:** 16 posiciones alrededor del tablero (4 por lado). Al empezar hay un gato arriba de la columna 1, un hogar a la derecha de la fila 1, un gato abajo de la columna 4 y un hogar a la izquierda de la fila 4. Los puntos de esos dos gatos salen al azar.
- **Turno: 2 acciones,** en cualquier combinación: dos giros, giro e inserción, inserción y giro, o dos inserciones.
  - *Rotar* una carta un cuarto de vuelta: 90° (derecha) o 270° (izquierda). Girarla 180° cuesta las dos acciones del turno. En la recta y la doble curva 90° y 270° dan la misma orientación; el puente y la cruz no cambian al girar.
  - *Insertar:* se roba la carta de arriba del mazo y se mete por una de las 16 posiciones del borde, empujando la fila o la columna. La carta que sale por el extremo opuesto va al fondo del mazo.
- **Rotación obligatoria (variante, parámetro):** `rotation_mandatory = TRUE` obliga a que una de las dos acciones sea un giro. El juego real no la exige.
- **Captura:** después de cada acción se ganan todos los gatos conectados a un hogar por un camino continuo de canaletas. Por cada gato ganado, su hogar avanza un lugar en sentido horario y entra un gato nuevo un lugar más allá del gato ganado; si la posición está ocupada, se salta. Después se vuelve a revisar el tablero, porque puede haber reacciones en cadena.
- **Fin:** cuando se ganan todos los gatos, o cuando pasan 3 turnos seguidos de cada jugador (6 en total con dos jugadores) sin que nadie gane un gato; entonces vale el puntaje que haya (`stall_turns`). En solitario se cuentan los turnos (escala del reglamento: 7 o menos es la mejor marca).

## Convenciones

- **Cartas:** matrices 4×4 de conexiones entre lados, numerados en sentido horario: 1 = N, 2 = E, 3 = S, 4 = O. Un lado está abierto si conecta con otro lado de la carta.
- **Rotación:** `rotate_card(card, 90)` rota en sentido horario.
- **Anillo:** numerado en sentido horario, con la misma numeración que `insert_new_card()`. Las posiciones 1–4 son la izquierda (filas 4 a 1), 5–8 arriba (columnas 1 a 4), 9–12 la derecha (filas 1 a 4) y 13–16 abajo (columnas 4 a 1). Insertar en la posición *p* mete la carta por esa casilla del anillo.

## Parámetros

```r
params <- game_params(
  deck_counts = c(curva = 12, recta = 9, te = 5, doble_curva = 4, puente = 4, cruz = 2),
  cat_points = rep(c(5, 4, 3), each = 5),
  rotation_mandatory = FALSE
)
```

| Parámetro | Valor por defecto | Estado |
|---|---|---|
| `deck_counts` | 36 cartas: 12 curvas, 9 rectas, 5 tes, 4 dobles curvas, 4 puentes y 2 cruces | Juego real. Quedan 20 en el mazo después de armar el tablero. |
| `cat_points` | 15 gatos: 5 de 5, 5 de 4 y 5 de 3 puntos | Juego real. Se barajan al empezar. En solitario no cambia el resultado, porque se cuentan turnos. |
| `rotation_mandatory` | `FALSE` | Juego real: se puede insertar dos veces. `TRUE` es una variante. |
| `corner_elbows` | `TRUE` | Reglamento original. |
| `stall_turns` | `3` | Turnos seguidos de cada jugador sin ganar gatos tras los cuales termina la partida. |

## Decisiones donde el reglamento no es explícito

- La carta insertada puede orientarse libremente.
- Si un gato queda conectado a los dos hogares, se usa el primero en el orden del anillo.
- Si el reparto inicial ya tiene un camino gato–hogar, se reparte de nuevo. En la práctica no pasa: las curvas de las esquinas les dan la espalda a los dos hogares (0 de 200 000 repartos simulados).

## Políticas

- `policy_random()`: acciones al azar. Sirve de referencia.
- `policy_greedy()`: evalúa todas las jugadas de una acción y elige la que más gatos gana de inmediato (puntos, si hay varios jugadores). Desempata por el tamaño de la red conectada a los gatos. Para decidir si inserta, estima el valor esperado sobre las cartas que quedan en el mazo, sin mirar su orden. No usa información oculta.

- `policy_search(horizon, belief, w_reach, w_next, adaptive)`: usa el motor rápido en C++.
  - `horizon = "turno"`: expectimax sobre las acciones que quedan en el turno, con un nodo de azar por cada carta robada (unas 13 000 jugadas evaluadas por turno). `horizon = "accion"` decide una acción a la vez, como la codiciosa.
  - `belief = "exacta"`: la carta robada sale de las cartas que nadie ha visto. El mazo siempre tiene 20 cartas y las expulsadas van al fondo, así que después de 20 inserciones se conoce el orden de tipos del mazo. `belief = "mazo"` promedia sobre todo el mazo, como la codiciosa.
  - Con `horizon = "accion"` y `belief = "mazo"` da los mismos valores que `policy_greedy()`; solo cambia el desempate al azar.
  - Valor esperado de un turno: los gatos que entran durante el turno valen el promedio de los que faltan por salir. Como las capturas no dependen de los valores, eso da el valor esperado exacto de una secuencia fija de dos acciones. Lo que sí depende del valor es la elección de la segunda acción: si la primera gana gatos y el gato nuevo se puede ganar en la segunda, su valor se conoce antes de decidir. Con `adaptive = TRUE` (por defecto) la búsqueda promedia el mejor valor de la segunda acción sobre los valores posibles del gato nuevo, asignados sin reemplazo (E[max] en vez de max E). Se ramifica solo cuando hace falta: con puntos (en solitario se cuentan gatos), cuando entró un gato, cuando quedan al menos dos valores distintos por salir y cuando alguna segunda acción captura al gato nuevo; eso se detecta con la misma enumeración que ya se hace con promedios.
  - `w_next` (0 por defecto, menor que 1) suma al final del turno `w_next` por lo que se podría ganar con una sola acción al empezar el turno siguiente. Con 1 o más, dejar una captura lista vale tanto como hacerla y la política la posterga indefinidamente.

Una política es una lista con `choose_action(state, allow_insert)` y `choose_insertion(state, card)`. Para probar una estrategia nueva basta con escribir esas dos funciones. `state$action` dice si es la primera o la segunda acción del turno, y `state$n_unknown` cuántas cartas de arriba del mazo no se han visto.

## Motor rápido

`src/engine.cpp` replica en C++ la conectividad, las capturas con reacciones en cadena, la inserción y la búsqueda. `fast.R` lo compila con Rcpp (`load_fast_engine()`) y traduce el estado de R. El motor en R sigue siendo la referencia: `tests/test_fast.R` compara los dos en 2000 estados al azar con capturas y cadenas, en 300 rotaciones e inserciones y en los valores de todas las jugadas de la codiciosa.

- El tablero se pasa como 16 códigos de carta: código 0–23 = (tipo − 1) × 4 + r, con la matriz de `rotate_card(card_types[[tipo]], 90 * r)`.
- La conectividad usa union-find sobre los 64 nodos (celda, lado).
- La primera compilación tarda unos 30 s; queda en `.rcpp_cache/` y los procesos siguientes la reutilizan.
- En Windows hace falta Rtools. Si `make` no está en el PATH, `load_fast_engine()` usa el de `RTOOLS45_HOME` o `RTOOLS44_HOME` (R 4.6 compila con el Rtools 4.4 de `C:/RBuildTools/4.4`).

## Juego web

`web/index.html` es una página independiente para jugar contra la máquina, con las reglas portadas a JavaScript y marcador de puntos por jugador. Variante de la web: las dos primeras cartas del mazo están a la vista de los dos jugadores. Tiene dos modos: **tú contra la máquina** y **máquina contra máquina**, con un menú de inicio para elegir idioma (inglés por defecto o español), modelo de cada máquina (fuerza bruta en tres niveles y los agentes de aprendizaje por refuerzo de `web/models/`, que corren en el navegador con `web/rl.js`), quién empieza y la velocidad; durante la partida se puede pausar y volver al menú.

Las reacciones en cadena se animan paso a paso y cada gato suma sus puntos. El enlace del juego con `#cadena` al final abre una posición de ejemplo en la que un giro y una inserción ganan 4 gatos en cadena. Esa misma posición está en `tests/test_game.R`, y el motor en R, el de C++ y el de la web dan la misma secuencia de capturas.

Los dos niveles de búsqueda de la máquina usan la misma regla que `adaptive` en R: si la primera acción hace entrar un gato que se puede ganar en la segunda, el valor de la primera acción promedia la mejor continuación sobre los valores posibles de ese gato.

Niveles de la máquina:

- **Piensa en tu respuesta** (por defecto): enumera los estados finales distintos de su turno, estima para cada uno lo mejor que podría sumar el rival con una acción, y a los más prometedores les calcula la mejor respuesta del rival con sus dos acciones. Elige el que maximiza sus puntos menos los puntos esperados del rival. Las cartas que el rival verá después y la máquina todavía no, las promedia según lo que queda en el mazo. Piensa unos 0,7 s más el filtro inicial.
- **Busca el turno completo:** expectimax sobre las dos acciones del turno, sin mirar al rival.
- **Una acción a la vez:** como la codiciosa.

En 34 partidas de la máquina nueva contra "Busca el turno completo", alternando quién empieza, la nueva ganó 30, empató 2 y perdió 2, con 14 puntos más de media (de 60 en juego). Tarda alrededor de 1,3 s por decisión (máximo 3 s); la anterior, menos de 0,1 s.

## Etapa 2: aprendizaje por refuerzo

Pregunta de la etapa: ¿un agente entrenado con los métodos de Sutton y Barto le gana al optimizador de turnos (la fuerza bruta)? Respuesta: sí, con búsqueda de dos capas y una red que ve las amenazas del rival. Todo está en `rl/`; el detalle del diseño, con la sección del libro de donde sale cada pieza, y las tablas completas están en [`rl/README.md`](rl/README.md).

### Qué se hizo

1. **Motor en C++ para Python** (`rl/engine_c.cpp`, `rl/env.py`): las reglas de la web, el optimizador de turnos y los rasgos del estado, con una API en C cargada por `ctypes`. Una partida de entrenamiento cuesta 30 ms.
2. **Agente de post-estados con TD(λ)** (`rl/agent.py`, `rl/train.py`): red de una capa oculta (160 unidades `tanh`) que estima la diferencia final de puntos; trazas de elegibilidad, ε-greedy sin respaldo en las jugadas exploratorias, aprendizaje por lotes. Sin búsqueda se queda entre −7 y −9 puntos.
3. **Búsqueda de dos capas con la red en las hojas** (receta de TD-Gammon): recorre las dos acciones del turno (unos 3 800 estados finales) y evalúa la red al final. Hallazgo: esta búsqueda sin ninguna red ya le gana al optimizador por +2,4 ± 0,5, porque el desempate del optimizador (dejar los gatos en redes grandes) regala capturas en dos jugadores. Esa es la vara.
4. **Representaciones, una a la vez**: 302 rasgos base; más la matriz de conectividad del anillo (forma bilineal del tablero, 120 pares); más el estilo de juego de los dos jugadores; más la amenaza exacta a una acción del siguiente en mover. Solo la última da señal de fin de turno (correlación 0,31 contra 0,05–0,15).
5. **Evaluación Monte Carlo y regresión** (`rl/collect.py`, `rl/regress.py`): miles de partidas al azar con una política fija, retornos realizados, ajuste de la red con Adam y validación por partidas. Una iteración de política generalizada.
6. **Liga de versiones** (`rl/ladder.py`) con partidas al azar pareadas: el modelo con amenazas queda en positivo contra el generalista, la red nula y la fuerza bruta en sus dos niveles.
7. **Reto final** (`rl/challenge.py`): 30 minutos contra la fuerza bruta de turno completo, alternando quién empieza.
8. **Front**: dos modos (tú contra la máquina, máquina contra máquina) y selector de modelo: fuerza bruta en tres niveles, RL con amenazas y RL generalista experimental, con la misma red y los mismos rasgos en JavaScript (`web/rl.js`, `web/models/`).

### Reto final: 1 360 partidas en 30 minutos

Repartos al azar distintos en cada partida; diferencia de puntos del RL menos la fuerza bruta (± es el error estándar).

| | Partidas | Gana el RL | Empata | Pierde | Diferencia media | Mediana |
|---|---|---|---|---|---|---|
| Todas | 1 360 | 61,8 % | 7,3 % | 31,0 % | **+3,73 ± 0,26** | +4 |
| Empieza la fuerza bruta | 680 | 48,5 % | 7,9 % | 43,5 % | +0,73 ± 0,34 | 0 |
| Empieza el RL | 680 | 75,0 % | 6,6 % | 18,4 % | +6,73 ± 0,35 | +6 |

![Histogramas del reto final: diferencia de puntos cuando empieza la fuerza bruta y cuando empieza el RL](web/reto_final.svg)

Empezar vale unos 6 puntos en este juego: el RL gana con claridad cuando empieza y queda ligeramente por encima cuando empieza la fuerza bruta. Datos en `rl/results/challenge_final.csv`; el gráfico se regenera con `python rl/histograms.py rl/results/challenge_final.csv web/reto_final.svg`.

### Lo que no funcionó

El generalista con rasgos de estilo del rival (entrenado contra cuatro rivales distintos) juega peor que la búsqueda sin red: la información que faltaba era táctica (qué captura el rival en una acción), no quién es el rival. Queda en el front como contraste.

## Espacio de jugadas y posiciones

Medido con el motor de la web sobre 47 posiciones de partidas reales, con las dos cartas a insertar conocidas:

| Por turno (2 acciones) | Promedio |
|---|---|
| Secuencias contando todo (32 giros y 64 inserciones por acción) | 9 216 |
| Secuencias sin acciones que no cambian nada (giros de cartas simétricas y orientaciones repetidas al insertar) | 4 003 |
| Estados finales distintos | 2 600 a 2 800 |
| Estados finales que ganan algún gato | ≈ 300 |

- Por acción hay unos 21 giros distintos (de 32) y 40 inserciones distintas (de 64).
- Lo que sobra al pasar de secuencias a estados finales son los giros que se deshacen (≈ 15 por turno), los pares de giros en celdas distintas que dan lo mismo en cualquier orden (≈ 190) y las inserciones seguidas de un giro que equivalen a insertar con otra orientación. Girar y deshacer queda como un único "turno nulo": es legal y puede servir para no dejarle un camino al rival.
- Insertar dos veces por la misma fila o columna casi nunca es redundante: si se inserta por arriba y luego por abajo, la columna queda igual salvo la carta de un extremo, que se cambia por la nueva, y eso no se logra con una sola acción.

Posiciones posibles (tablero, orientaciones, las 2 cartas visibles del mazo y puntos de los gatos), contando las simetrías del tablero. Las reflexiones no cuentan: invierten el sentido horario en que avanzan hogares y gatos.

| | Sin simetría | Con simetría |
|---|---|---|
| Inicio (14 casillas libres; esquinas, hogares y gatos fijos). La única simetría es el giro de 180°. | ≈ 2,0 × 10¹⁸ | ≈ 1,0 × 10¹⁸ |
| Cualquier momento (16 casillas, 2 hogares y 2 gatos en cualquier lugar del anillo). Simetrías: giros de 90°, 180° y 270°. | ≈ 3,2 × 10²⁴ | ≈ 8,0 × 10²³ |

Son demasiadas para guardar la mejor jugada de cada una: las políticas calculan cada turno sobre la marcha.

## Resultados con los parámetros por defecto

30 partidas en solitario (`main.R`, semilla 2016), medidas cuando un giro de 180° costaba una sola acción; las cifras con la regla actual están en el banco de pruebas de abajo:

| Política | Partidas completas | Turnos: media | Mediana | Mejor | Peor |
|---|---|---|---|---|---|
| Aleatoria (tope de 400 turnos) | 90 % | 266 | 270 | 116 | 400 |
| Codiciosa | 100 % | 10,6 | 11 | 5 | 15 |
| Codiciosa sin rotación obligatoria | 100 % | 8,6 | 9 | 6 | 12 |

Permitir dos inserciones por turno ahorra unos dos turnos por partida. Estos números y los del banco de pruebas se midieron con el mazo supuesto anterior (26 cartas: 8, 6, 4, 3, 3, 2); falta volver a medir con el mazo real.

### Banco de pruebas

`bench.R` juega cada política en los mismos repartos y compara por semilla. Hay dos conjuntos fijos: desarrollo (100 repartos, semillas 1001–1100) para ajustar pesos y evaluación (200 repartos, semillas 5001–5200) para reportar. Corre en paralelo y guarda un CSV en `results/` con el hash del commit.

```bash
Rscript bench.R eval oficial    # dos inserciones permitidas
Rscript bench.R eval rotacion   # variante con giro obligatorio
```

Conjunto de evaluación, 200 repartos, con giro obligatorio (la variante; en estas corridas se llamaba "oficial"), rotaciones de 90° o 270° por acción y el mazo supuesto anterior de 26 cartas:

| Política | Turnos: media | Mediana | Mejor | Peor | ≤ 7 turnos | Diferencia pareada con la codiciosa (IC 95 %) |
|---|---|---|---|---|---|---|
| Codiciosa (`policy_greedy`) | 11,3 | 11 | 6 | 18 | 3,5 % | — |
| Búsqueda por acción, mazo completo | 11,1 | 11 | 6 | 18 | 4 % | −0,15 (−0,46 a 0,17) |
| Búsqueda por acción, creencia exacta | 11,2 | 11 | 6 | 19 | 4 % | −0,12 (−0,42 a 0,23) |
| **Búsqueda por turno, creencia exacta** | **8,9** | **9** | 5 | 13 | **20 %** | **−2,38 (−2,69 a −2,08)** |

Sin rotación obligatoria, que es la regla real (en esas corridas se llamaba "libre"), la búsqueda por turno baja de 8,7 a 6,8 turnos de media (−1,86; IC −2,12 a −1,62) y termina en 7 turnos o menos en el 78 % de los repartos.

- La búsqueda sobre el turno completo es la mejora grande: gana en el 84 % de los repartos y pierde en el 8,5 %.
- La creencia exacta del mazo no cambia el resultado a una acción: la diferencia con el promedio sobre todo el mazo está dentro del ruido.
- Con 15 partidas en paralelo, la codiciosa tarda de 13 a 25 s por partida y la búsqueda por turno alrededor de 1 s.
- Antes del cambio de regla, cuando un giro de 180° costaba una acción, las cifras eran 11,1 y 8,5 turnos (CSV con sufijo `_giro180` en `results/`).

### Mirar el turno siguiente (`w_next`)

Con el mazo real y las reglas reales (dos inserciones permitidas):

| Conjunto | `turno` (w_next = 0) | `w_next = 0,5` | Diferencia pareada (IC 95 %) | Tiempo por partida |
|---|---|---|---|---|
| Desarrollo, 100 repartos (para elegir el peso; también se probaron 0,25 y 0,75) | 8,05 | 7,71 | −0,34 (−0,56 a −0,11) | 2 s → 15 s |
| Evaluación, 200 repartos | 7,78 | 7,62 | −0,15 (−0,33 a 0,03), p = 0,10 | 0,5 s → 13 s |

La mejora en desarrollo no se confirma con claridad en evaluación y cuesta 25 veces más tiempo, así que queda como opción y no como valor por defecto.

## Uso

```r
source("functions.R"); source("cards.R"); source("game.R"); source("policies.R")
res <- play_game(game_params(), policy_greedy(), n_players = 1, seed = 1)
res$turns

source("fast.R"); load_fast_engine()
res <- play_game(game_params(), policy_search(horizon = "turno"), n_players = 1, seed = 1)
```

`main.R` ejecuta una partida de ejemplo y las comparaciones de arriba; tarda unos 4 minutos.

## Pruebas

```bash
Rscript -e 'testthat::test_file("tests/test_game.R")'
```

```bash
Rscript -e 'testthat::test_file("tests/test_fast.R")'
```

`test_game.R` prueba las reglas (21 tests). `test_fast.R` prueba la equivalencia del motor rápido con el de R y la búsqueda (8 tests, unas 14 000 expectativas, menos de 1 minuto), incluida una posición en la que la segunda acción adaptada vale 7,5 y la no adaptada 7.

## Archivos

| Archivo | Contenido |
|---|---|
| `cards.R` | Los seis tipos de carta de canaleta. |
| `functions.R` | Utilidades: matrices, álgebra circular, inserción y rotación sobre el tablero. |
| `game.R` | Motor de reglas: preparación, caminos, acciones, capturas, turnos y partida. |
| `policies.R` | Políticas de juego y simulación en solitario. |
| `fast.R` | Carga del motor rápido y traducción del estado de R. |
| `src/engine.cpp` | Motor rápido en C++: capturas, inserción y búsqueda. |
| `bench.R` | Banco de pruebas pareado de políticas en solitario. |
| `main.R` | Ejemplo de uso y comparación de políticas. |
| `web/index.html` | Juego web: tú contra la máquina o máquina contra máquina (reglas, búsqueda y animaciones en JavaScript). |
| `web/rl.js`, `web/models/` | Agentes de aprendizaje por refuerzo en el navegador: rasgos, red y búsqueda; modelos exportados en JSON. |
| `rl/` | Etapa 2: motor en C++ para Python, agente TD(λ), evaluación Monte Carlo, liga y reto final (ver `rl/README.md`). |
| `tests/test_game.R` | Pruebas del motor. |
| `tests/test_fast.R` | Equivalencia del motor rápido con el motor en R. |
