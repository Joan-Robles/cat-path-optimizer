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

## Diseño, con las secciones del libro de donde sale

- **Post-estados (6.6, y el tres en raya de 1.5).** El agente no aprende valores de acciones sino de la posición que queda después de su jugada. Para decidir, calcula el post-estado de cada acción legal (con información pública: los gatos que entren valen el promedio de los que faltan) y elige el de mayor recompensa inmediata más valor estimado.
- **Función de valor aproximada (9.1–9.2, 14.1).** Red con una capa oculta de 160 unidades `tanh` y salida lineal. V estima la diferencia final de puntos (míos menos los del rival) en unidades de 10 puntos. Entradas en escala 0–1, una por cada cosa conceptualmente distinta, como en TD-Gammon: por celda, los 4 lados abiertos y el tipo de carta (160); por posición del anillo, si hay gato u hogar, sus puntos, si la entrada está abierta, el tamaño de la red conectada y cuántos gatos y hogares toca (112); las dos cartas visibles, las que siguen boca abajo por tipo y las conocidas del fondo; los gatos que faltan por valor; puntajes; y si sigo moviendo yo y con cuántas acciones. 302 rasgos.
- **TD(λ) con descenso de gradiente (7.3, 9.2, figura 9.1).** δ = R + V(S′) − V(S); e ← λe + ∇V(S); w ← w + αδe, con γ = 1 (episodio = partida). La recompensa es la diferencia de puntos: los que gano en mi acción y, en negativo, los que gana el rival en su turno. El error TD se recorta a ±3 unidades para evitar que una racha de malas estimaciones dispare los pesos.
- **Exploración (1.5 y Q(λ) de Watkins, figura 9.9).** ε-greedy entre post-estados. Una jugada exploratoria no respalda su valor hacia atrás: el estado anterior se actualiza hacia el mejor post-estado y las trazas se ponen en cero.
- **Búsqueda con la red en las hojas (8.7, TD-Gammon 2.x).** En la evaluación, `--ply 2` recorre las dos acciones del turno (unos 3 800 estados finales distintos, 18 ms en C++) y evalúa la red al final del turno. El aprendizaje sigue siendo de una capa.
- **Rival de entrenamiento.** El optimizador de turno completo (`nivel 1`), que es exacto en el puntaje esperado del turno. Tarda 2 ms por decisión en C++, así que una partida de entrenamiento cuesta unos 30 ms. El nivel 2 ("piensa en tu respuesta") se usa para evaluar.
- **Fin por falta de capturas.** Tres turnos seguidos de cada jugador sin ganar gatos terminan la partida con el puntaje que haya (y hay un tope de 40 turnos por seguridad).
- **Representación, paso a paso.** Conjunto 1: los 302 rasgos de arriba. Conjunto 2 (`--featset 2`): además, la matriz de conectividad del anillo, 16 × 16 simétrica (120 pares): 1 si dos posiciones del borde están unidas por canaletas del tablero. Es la forma bilineal del tablero vista desde el borde: dice qué gato puede llegar a qué hogar y qué entradas comparten red (potencial de cadenas).
- **Aprendizaje por lotes (6.3).** `--replay-every N` guarda las transiciones greedy (x, r, x′) y cada N partidas hace pasadas de TD(0) por minilotes sobre todas, con los objetivos calculados con una copia congelada de la red y pesos movidos con Adam. El libro muestra que TD por lotes converge a la estimación de certeza-equivalencia: usa mejor la experiencia que una sola pasada en línea.

## Cómo correr

```bash
python selftest.py                       # verifica el motor
python train.py --games 20000 --alpha 0.01 --lam 0.7 --tag A
python eval.py weights/A_last.npz --opp 1 --games 400 --ply 2 --workers 12
python summary.py
```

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

(resultados finales pendientes)
