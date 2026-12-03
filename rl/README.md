# Etapa 2: aprendizaje por refuerzo

Pregunta: ¿un agente entrenado con los métodos de Sutton y Barto (*Reinforcement Learning: An Introduction*, 2.ª ed. en progreso) le gana al optimizador de turnos? El interés es ver si desarrolla visión de largo plazo: dejar el tablero difícil para el rival, o esperar para ganar varios gatos de una vez.

## Qué hay en esta carpeta

| Archivo | Contenido |
|---|---|
| `engine_c.cpp` | Motor del juego y optimizador de turnos en C++ con API en C, traducidos de `web/index.html`. Reglas de la web: mazo real de 36 cartas, 15 gatos (5 de 5, 5 de 4 y 5 de 3 puntos), dos inserciones permitidas por turno, giros de 90°, las dos primeras cartas del mazo a la vista. Tope de 40 turnos por jugador. |
| `engine.dll` | El motor compilado (`g++ -O2 -std=c++17 -shared -static -o engine.dll engine_c.cpp`, con el g++ de Rtools). |
| `env.py` | Envoltorio en Python (ctypes): partidas, acciones legales, post-estados con sus rasgos, estados finales del turno, y el optimizador como rival. |
| `agent.py` | Red de valor de post-estados y agente TD(λ). |
| `train.py` | Entrenamiento contra el optimizador, con evaluación periódica. |
| `eval.py` | Evaluación pareada en paralelo (ply 1 o ply 2). |
| `baselines.py` | Líneas base entre niveles del optimizador. |
| `selftest.py` | Verifica el motor en C++ contra posiciones conocidas de la web y de las pruebas de R. |
| `summary.py` | Resumen de las curvas de aprendizaje de `results/*.csv`. |
| `ladder.py` | Liga de versiones: todos contra todos (redes, red nula, optimizadores) con partidas al azar pareadas. |
| `challenge.py` | Reto final: el agente contra la fuerza bruta durante un tiempo fijo con todos los núcleos, alternando quién empieza; datos para los histogramas. |
| `export_model.py` | Exporta una red a JSON para `web/rl.js` (la misma red y los mismos rasgos en el navegador). |
| `dump_state.py` | Vuelca una posición con sus rasgos para comparar C++ con JavaScript. |
| `bake_beta.py` | Fija el factor β (peso de la red en la búsqueda) dentro de los pesos. |
| `histograms.py` | Histogramas del reto final en SVG a partir de `results/challenge_<tag>.csv`. |
| `check_vectorized.py` | Verifica, partida por partida y decisión por decisión, que las operaciones vectorizadas en numpy dan lo mismo que los bucles que reemplazaron. |

## Diseño, con las secciones del libro de donde sale

- **Post-estados (6.6, y el tres en raya de 1.5).** El agente no aprende valores de acciones sino de la posición que queda después de su jugada. Para decidir, calcula el post-estado de cada acción legal (con información pública: los gatos que entren valen el promedio de los que faltan) y elige el de mayor recompensa inmediata más valor estimado.
- **Función de valor aproximada (9.1–9.2, 14.1).** Red con una capa oculta de 160 unidades `tanh` y salida lineal. V estima la diferencia final de puntos (míos menos los del rival) en unidades de 10 puntos. Entradas en escala 0–1, una por cada cosa conceptualmente distinta, como en TD-Gammon: por celda, los 4 lados abiertos y el tipo de carta (160); por posición del anillo, si hay gato u hogar, sus puntos, si la entrada está abierta, el tamaño de la red conectada y cuántos gatos y hogares toca (112); las dos cartas visibles, las que siguen boca abajo por tipo y las conocidas del fondo; los gatos que faltan por valor; puntajes; y si sigo moviendo yo y con cuántas acciones. 302 rasgos.
- **TD(λ) con descenso de gradiente (7.3, 9.2, figura 9.1).** δ = R + V(S′) − V(S); e ← λe + ∇V(S); w ← w + αδe, con γ = 1 (episodio = partida). La recompensa es la diferencia de puntos: los que gano en mi acción y, en negativo, los que gana el rival en su turno. El error TD se recorta a ±3 unidades para evitar que una racha de malas estimaciones dispare los pesos.
- **Exploración (1.5 y Q(λ) de Watkins, figura 9.9).** ε-greedy entre post-estados. Una jugada exploratoria no respalda su valor hacia atrás: el estado anterior se actualiza hacia el mejor post-estado y las trazas se ponen en cero.
- **Búsqueda con la red en las hojas (8.7, TD-Gammon 2.x).** En la evaluación, `--ply 2` recorre las dos acciones del turno (unos 3 800 estados finales distintos, 18 ms en C++) y evalúa la red al final del turno. El aprendizaje sigue siendo de una capa.
- **Rival de entrenamiento.** El optimizador de turno completo (`nivel 1`), que es exacto en el puntaje esperado del turno. Tarda 2 ms por decisión en C++, así que una partida de entrenamiento cuesta unos 30 ms. El nivel 2 ("piensa en tu respuesta") se usa para evaluar.
- **Fin por falta de capturas.** Tres turnos seguidos de cada jugador sin ganar gatos terminan la partida con el puntaje que haya (y hay un tope de 40 turnos por seguridad).
- **Representación, paso a paso.** Conjunto 1: los 302 rasgos de arriba. Conjunto 2 (`--featset 2`): además, la matriz de conectividad del anillo, 16 × 16 simétrica (120 pares): 1 si dos posiciones del borde están unidas por canaletas del tablero. Es la forma bilineal del tablero vista desde el borde: dice qué gato puede llegar a qué hogar y qué entradas comparten red (potencial de cadenas).
- **Conjunto 3: estilo del rival.** Seis rasgos que resumen la partida en curso, para los dos jugadores: proporción de inserciones, puntos por turno y tasa de bloqueo (turnos tras los cuales dejó al otro sin captura posible en una acción). Permiten que un mismo modelo se adapte al rival que tiene enfrente (`--featset 3`).
- **Conjunto 4: amenazas exactas.** Dos rasgos: lo máximo que el siguiente en mover captura con una sola acción (el rival al fin del turno, yo a mitad). Son el único rasgo caro (unos 100 µs por hoja: 0,8 s por decisión con búsqueda de dos capas) y le dan a la red justo la pieza que la geometría del tablero no deja ver: cuánto cuesta dejarle puntos al rival (`--featset 4`).
- **Evaluación Monte Carlo y regresión (caps. 4–5).** `collect.py` juega miles de partidas en paralelo con una política fija contra un rival (o un conjunto de rivales) y guarda cada post-estado con su retorno realizado G = (diferencia final − diferencia actual) / 10. `regress.py` ajusta la red a G con Adam, minilotes y validación por partidas. Es una iteración de política generalizada: evaluar la política actual y luego actuar greedy respecto a V. Mide además si los rasgos tienen señal (correlación en validación), independiente de la velocidad del aprendizaje en línea.
- **Aprendizaje por lotes (6.3).** `--replay-every N` guarda las transiciones greedy (x, r, x′) y cada N partidas hace pasadas de TD(0) por minilotes sobre todas, con los objetivos calculados con una copia congelada de la red y pesos movidos con Adam. El libro muestra que TD por lotes converge a la estimación de certeza-equivalencia: usa mejor la experiencia que una sola pasada en línea.

## Cómo correr

```bash
python selftest.py                       # verifica el motor
python train.py --games 20000 --alpha 0.01 --lam 0.7 --tag A
python eval.py weights/A_last.npz --opp 1 --games 400 --ply 2 --workers 12
python summary.py
```

Dónde está el cómputo: las hojas de la búsqueda (unos 4 000 estados finales por decisión, con sus rasgos) se generan en C++ (`turn_ends`, 14 ms); en Python todo lo que recorre hojas, filas o parejas es una operación de numpy: la red evalúa las hojas en lote (`forward_batch`), el mejor valor por primera acción es un máximo por segmento (`best_per_first`, `np.maximum.at`: 0,17 ms frente a 1,75 ms del bucle), la máscara de validación es `np.isin`, y la matriz de la liga y los retornos de cada partida se arman por bloques. Los bucles que quedan son los inherentes al problema: una partida es una secuencia de decisiones y el descenso de gradiente va por minilotes. `check_vectorized.py` juega partidas con las dos versiones y exige la misma acción en cada decisión (y la misma elección con exploración en `train.py`, con el mismo generador aleatorio).

Variables útiles: `OPENBLAS_NUM_THREADS=1` (un hilo por proceso; con varios procesos en paralelo numpy se pisa a sí mismo), `PYTHONUTF8=1` en Windows.

## Resultados

Líneas base con partidas al azar pareadas (200 por pareja; la fuerza bruta de turno completo es el nivel 1):

| Enfrentamiento | Diferencia media de puntos | Gana |
|---|---|---|
| Al azar vs turno completo | −54,8 ± 0,5 | 0 % |
| Una acción vs turno completo | −8,4 ± 0,8 | 18 % |
| Turno completo vs turno completo | 0,0 ± 0,8 | 47 % |
| Piensa en tu respuesta (K = 60) vs turno completo | +5,0 ± 1,4 | 63 % |
| **Búsqueda de dos capas con red nula** (desempate al azar) vs turno completo | **+2,4 ± 0,5** | 60 % |

El último renglón es un hallazgo: la búsqueda sobre el turno sin ninguna red ya le gana al optimizador. La única diferencia es el desempate: el optimizador prefiere, entre jugadas de igual valor, la que deja a los gatos conectados a redes más grandes, y en dos jugadores eso le facilita capturas al rival. Por eso la vara para la red no es 0 sino +2,4.

Los agentes de una capa (sin búsqueda) se estancan entre −7 y −9 puntos. Con búsqueda de dos capas y la red en las hojas, las corridas van entre +0,5 y +2,0 en las primeras 3 000 partidas: la red todavía no supera a la red nula.

### Representaciones, una a la vez

| Modelo | Datos | Señal de la red (correlación en validación, fin de turno) | Contra turno completo, búsqueda de dos capas |
|---|---|---|---|
| TD(λ) en línea, conjuntos 1 y 2 | 3 000–20 000 partidas vs turno completo | — | +0,5 a +2,0 (no supera la red nula) |
| Regresión Monte Carlo, conjunto 2 | 4 000 partidas vs turno completo, 30 627 post-estados | 0,05–0,15 | no supera la red nula con ningún β |
| **Regresión Monte Carlo, conjunto 4 (amenazas)** | 2 500 partidas vs turno completo, 18 920 post-estados | **0,31** (0,52 en todos los post-estados) | **+3,3 ± 0,7** (β = 1), **+3,8 ± 0,7** (β = 0,5); 200 partidas |
| Regresión Monte Carlo, conjunto 3 (estilo), rivales mixtos | 4 000 partidas vs una acción, turno completo, rival y red nula; 35 859 post-estados | 0,15–0,18 (0,36 en todos los post-estados) | ver la liga |

β escala el valor de la red en la búsqueda (`bake_beta.py` lo fija dentro de los pesos). La lectura: la geometría del tablero (conjuntos 1 y 2) no deja ver cuánto cuesta regalarle puntos al rival; con el rasgo exacto de amenaza a una acción la red aprende justo eso, y es el primer modelo que supera a la búsqueda sin red. El precio es el tiempo: 12 s de agente por partida (2,5 s por primera acción en el navegador).

### Liga de versiones

`ladder.py weights/mc_fs4_b05.npz weights/mc_pool.npz zero opt1 opt2 --games 80`: todos contra todos, 80 partidas al azar pareadas por pareja (error estándar típico ±1,1). Diferencia media de puntos de la fila menos la columna; entre paréntesis, % de victorias de la fila.

| | RL amenazas | RL generalista | Red nula | Turno completo | Rival (K = 60) | Balance |
|---|---|---|---|---|---|---|
| **RL amenazas** (`mc_fs4_b05`) | — | +2,5 (56) | +0,8 (51) | +2,9 (59) | +1,1 (50) | **+1,81** |
| RL generalista (`mc_pool`) | −2,5 (39) | — | −2,6 (42) | +0,6 (50) | −4,2 (32) | −2,17 |
| Red nula (búsqueda sin red) | −0,8 (40) | +2,6 (50) | — | +1,8 (56) | 0,0 (48) | +0,92 |
| Turno completo (`opt1`) | −2,9 (30) | −0,6 (44) | −1,8 (35) | — | −4,4 (26) | −2,42 |
| Rival, K = 60 (`opt2`) | −1,1 (41) | +4,2 (60) | 0,0 (49) | +4,4 (62) | — | +1,86 |

El modelo con amenazas es el único que queda en positivo contra todos, incluido el nivel "rival" de la fuerza bruta, que cuesta diez veces más tiempo. El generalista con rasgos de estilo no funcionó: su red tiene poca señal (correlación 0,17 al fin del turno) y juega peor que la búsqueda sin red; el estilo del rival no compensa no ver las amenazas. La lectura es que, con este presupuesto, la información que falta es táctica (qué captura el rival en una acción), no estratégica (quién es el rival).

### Reto final

`challenge.py weights/mc_fs4_b05.npz --minutes 30 --opp 1 --ply 2`, 10 procesos (la recolección del generalista corría en paralelo), repartos al azar distintos en cada partida, alternando quién empieza. El rasgo de amenazas limita el ritmo a 0,6 partidas por segundo: **1 360 partidas** en 30 minutos.

| | Partidas | Gana el RL | Empata | Pierde | Diferencia media (RL menos fuerza bruta) | Mediana |
|---|---|---|---|---|---|---|
| Todas | 1 360 | 61,8 % | 7,3 % | 31,0 % | **+3,73 ± 0,26** | +4 |
| Empieza la fuerza bruta | 680 | 48,5 % | 7,9 % | 43,5 % | +0,73 ± 0,34 | 0 |
| Empieza el RL | 680 | 75,0 % | 6,6 % | 18,4 % | +6,73 ± 0,35 | +6 |

(± es el error estándar.) Los histogramas están en [`web/reto_final.svg`](../web/reto_final.svg) (`histograms.py`) y los datos en `results/challenge_final.csv`.

![Histogramas del reto final](../web/reto_final.svg) Empezar vale unos 6 puntos en este juego: el RL gana con claridad cuando empieza y queda ligeramente por encima cuando empieza la fuerza bruta.

### Modelos del front (`web/models/`)

1. **RL con amenazas** (`rl_fuerte.json`): conjunto 4, β = 0,5. El mejor contra la fuerza bruta.
2. **RL generalista, experimental** (`rl_general.json`): conjunto 3, entrenado contra cuatro rivales distintos con los rasgos de estilo del rival. Queda en el front como contraste: en la liga pierde con la red nula y con el modelo de amenazas. Un generalista que valga la pena necesita amenazas y estilo juntos, y una segunda iteración de política generalizada contra una liga que incluya al modelo de amenazas.

### Límites

El presupuesto fue de cinco horas, así que se hizo una sola iteración de política generalizada por modelo (evaluar la política de búsqueda sin red y ajustar V); la siguiente mejora natural es recolectar con la política nueva y reajustar. El rasgo de amenazas es exacto pero caro; una versión aproximada (red auxiliar) daría el mismo juego a diez veces la velocidad.
