# cat-path-optimizer

*English · [Español](README.es.md)*

Rules engine and simulator in R for *No sin mi gato* (*Chabyrinthe*, Antoine Bauza, Cocktail Games, 2007), a card game in which you rotate and insert gutter cards to lead stray cats to a home. The goal of the repository is to explore heuristics and algorithms that improve play, from brute-force search to reinforcement learning, and to play against them in the browser.

## Rules implemented

Following the official rulebook:

- **Board:** 4×4 gutter cards. The top-right and bottom-left corners carry a curve facing the inside of the board (S–W and N–E). The other 14 cards are dealt at random, with a random orientation among the distinct orientations of each card. The remaining cards form the deck, face down.
- **Outer ring:** 16 positions around the board (4 per side). At the start there is a cat above column 1, a home to the right of row 1, a cat below column 4 and a home to the left of row 4. The points of those two cats are random.
- **Turn: 2 actions,** in any combination: two rotations, rotation and insertion, insertion and rotation, or two insertions.
  - *Rotate* a card a quarter turn: 90° (clockwise) or 270° (counterclockwise). A 180° turn costs both actions of the turn. For the straight and the double curve, 90° and 270° give the same orientation; the bridge and the cross do not change when rotated.
  - *Insert:* draw the top card of the deck and push it in through one of the 16 edge positions, in any orientation, shifting that row or column. The card that comes out at the opposite end goes to the bottom of the deck.
- **Mandatory rotation (variant, parameter):** `rotation_mandatory = TRUE` forces one of the two actions to be a rotation. The real game does not require it.
- **Capture:** after each action, every cat connected to a home by a continuous gutter path is won. For each cat won, its home advances one place clockwise and a new cat enters one place beyond the cat that was won; occupied positions are skipped. The board is then checked again, because there can be chain reactions.
- **End:** when all cats are won, or when 3 consecutive turns per player (6 in total with two players) pass without anyone winning a cat; the score at that point stands (`stall_turns`). In solitaire, turns are counted (the rulebook's scale: 7 or fewer is the best mark).

## Conventions

- **Cards:** 4×4 matrices of connections between sides, numbered clockwise: 1 = N, 2 = E, 3 = S, 4 = W. A side is open if it connects to another side of the card.
- **Rotation:** `rotate_card(card, 90)` rotates clockwise.
- **Ring:** numbered clockwise, with the same numbering as `insert_new_card()`. Positions 1–4 are the left side (rows 4 to 1), 5–8 the top (columns 1 to 4), 9–12 the right (rows 1 to 4) and 13–16 the bottom (columns 4 to 1). Inserting at position *p* pushes the card in through that ring slot.

## Parameters

```r
params <- game_params(
  deck_counts = c(curva = 12, recta = 9, te = 5, doble_curva = 4, puente = 4, cruz = 2),
  cat_points = rep(c(5, 4, 3), each = 5),
  rotation_mandatory = FALSE
)
```

| Parameter | Default | Status |
|---|---|---|
| `deck_counts` | 36 cards: 12 curves, 9 straights, 5 tees, 4 double curves, 4 bridges and 2 crosses | Real game. 20 remain in the deck after the board is set up. |
| `cat_points` | 15 cats: 5 worth 5, 5 worth 4 and 5 worth 3 points | Real game. Shuffled at the start. In solitaire it does not change the result, because turns are counted. |
| `rotation_mandatory` | `FALSE` | Real game: inserting twice is allowed. `TRUE` is a variant. |
| `corner_elbows` | `TRUE` | Original rulebook. |
| `stall_turns` | `3` | Consecutive turns per player without winning a cat after which the game ends. |

## Decisions where the rulebook is not explicit

- The inserted card can be oriented freely.
- If a cat is connected to both homes, the first one in ring order is used.
- If the initial deal already has a cat–home path, it is dealt again. In practice it does not happen: the corner curves turn their backs on both homes (0 out of 200,000 simulated deals).

## Policies

- `policy_random()`: random actions. A reference point.
- `policy_greedy()`: evaluates every one-action move and picks the one that wins the most cats immediately (points, with several players). Ties are broken by the size of the network connected to the cats. To decide whether to insert, it estimates the expected value over the cards left in the deck, without looking at their order. It uses no hidden information.

- `policy_search(horizon, belief, w_reach, w_next, adaptive)`: uses the fast engine in C++.
  - `horizon = "turno"`: expectimax over the actions left in the turn, with a chance node for each card drawn (about 13,000 moves evaluated per turn). `horizon = "accion"` decides one action at a time, like the greedy policy.
  - `belief = "exacta"`: the drawn card comes from the cards nobody has seen. The deck always has 20 cards and the expelled ones go to the bottom, so after 20 insertions the order of types in the deck is known. `belief = "mazo"` averages over the whole deck, like the greedy policy.
  - With `horizon = "accion"` and `belief = "mazo"` it gives the same values as `policy_greedy()`; only the random tie-break changes.
  - Expected value of a turn: cats that enter during the turn are worth the average of those still to come. Since captures do not depend on the values, that gives the exact expected value of a fixed sequence of two actions. What does depend on the value is the choice of the second action: if the first wins cats and the new cat can be won in the second, its value is known before deciding. With `adaptive = TRUE` (default) the search averages the best value of the second action over the possible values of the new cat, assigned without replacement (E[max] instead of max E). It branches only when needed: with points (in solitaire cats are counted), when a cat entered, when at least two distinct values remain and when some second action captures the new cat; that is detected with the same enumeration already done with averages.
  - `w_next` (0 by default, less than 1) adds at the end of the turn `w_next` times what could be won with a single action at the start of the next turn. With 1 or more, leaving a capture ready is worth as much as making it and the policy postpones it indefinitely.

A policy is a list with `choose_action(state, allow_insert)` and `choose_insertion(state, card)`. To try a new strategy it is enough to write those two functions. `state$action` says whether it is the first or the second action of the turn, and `state$n_unknown` how many cards at the top of the deck have not been seen.

## Fast engine

`src/engine.cpp` replicates in C++ the connectivity, the captures with chain reactions, the insertion and the search. `fast.R` compiles it with Rcpp (`load_fast_engine()`) and translates the R state. The R engine remains the reference: `tests/test_fast.R` compares the two on 2,000 random states with captures and chains, on 300 rotations and insertions, and on the values of every greedy move.

- The board is passed as 16 card codes: code 0–23 = (type − 1) × 4 + r, with the matrix of `rotate_card(card_types[[type]], 90 * r)`.
- Connectivity uses union-find over the 64 (cell, side) nodes.
- The first compilation takes about 30 s; it is kept in `.rcpp_cache/` and later processes reuse it.
- On Windows, Rtools is needed. If `make` is not on the PATH, `load_fast_engine()` uses the one from `RTOOLS45_HOME` or `RTOOLS44_HOME` (R 4.6 compiles with the Rtools 4.4 in `C:/RBuildTools/4.4`).

## Web game

`web/index.html` is a self-contained page to play the game, with the rules ported to JavaScript and a score for each player. Web variant: the first two cards of the deck are visible to both players. A start menu sets the language (English by default, or Spanish), the mode (**you vs. machine** or **machine vs. machine**), the model of each machine (brute force at three levels and the reinforcement-learning agents in `web/models/`, which run in the browser with `web/rl.js`), who starts and the speed. During a game you can pause and go back to the menu. To insert, you draw the card, choose the edge slot, then the orientation.

Chain reactions are animated step by step and each cat adds its points. Opening the game with `#cadena` at the end of the URL loads an example position in which one rotation and one insertion win 4 cats in a chain. That same position is in `tests/test_game.R`, and the R engine, the C++ engine and the web give the same capture sequence.

The machine's two search levels use the same rule as `adaptive` in R: if the first action brings in a cat that can be won in the second, the value of the first action averages the best continuation over the possible values of that cat.

Machine levels:

- **Thinks of your reply** (default): enumerates the distinct end states of its turn, estimates for each the most the rival could add with one action, and for the most promising ones computes the rival's best reply with both actions. It picks the one that maximizes its points minus the rival's expected points. The cards the rival will see later and the machine does not yet see are averaged according to what is left in the deck. It thinks for about 0.7 s plus the initial filter.
- **Full turn:** expectimax over the two actions of the turn, without looking at the rival.
- **One action:** like the greedy policy.

In 34 games of the new machine against "Full turn", alternating who starts, the new one won 30, drew 2 and lost 2, with 14 more points on average (out of 60 in play). It takes about 1.3 s per decision (3 s at most); the previous one, under 0.1 s.

## Stage 2: reinforcement learning

The question of the stage: does an agent trained with the methods of Sutton and Barto beat the turn optimizer (the brute force)? Answer: yes, with a two-ply search and a network that sees the rival's threats. Everything is in `rl/`; the design details, with the section of the book each piece comes from, and the full tables are in [`rl/README.md`](rl/README.md) (in Spanish).

### What was done

1. **C++ engine for Python** (`rl/engine_c.cpp`, `rl/env.py`): the web rules, the turn optimizer and the state features, behind a C API loaded with `ctypes`. A training game costs 30 ms.
2. **Afterstate agent with TD(λ)** (`rl/agent.py`, `rl/train.py`): a network with one hidden layer (160 `tanh` units) that estimates the final point difference; eligibility traces, ε-greedy with no backup on exploratory moves, batch learning. Without search it stalls between −7 and −9 points.
3. **Two-ply search with the network at the leaves** (the TD-Gammon recipe): it walks the two actions of the turn (about 3,800 end states) and evaluates the network at the end. Finding: this search with no network at all already beats the optimizer by +2.4 ± 0.5, because the optimizer's tie-break (leaving cats on large networks) hands captures to the rival in two-player games. That is the bar.
4. **Representations, one at a time**: 302 base features; plus the ring connectivity matrix (a bilinear form of the board, 120 pairs); plus the playing style of both players; plus the exact one-action threat of the next player to move. Only the last one carries an end-of-turn signal (correlation 0.31 against 0.05–0.15).
5. **Monte Carlo evaluation and regression** (`rl/collect.py`, `rl/regress.py`): thousands of random games with a fixed policy, realized returns, fitting the network with Adam and validation by game. One iteration of generalized policy iteration.
6. **League of versions** (`rl/ladder.py`) with paired random games: the threat model stays positive against the generalist, the null network and brute force at both of its levels.
7. **Final challenge** (`rl/challenge.py`): 30 minutes against the full-turn brute force, alternating who starts.
8. **Front end**: two modes (you vs. machine, machine vs. machine) and a model selector: brute force at three levels, RL with threats and an experimental RL generalist, with the same network and features in JavaScript (`web/rl.js`, `web/models/`).

### Final challenge: 1,360 games in 30 minutes

A different random deal in each game; point difference of the RL agent minus brute force (± is the standard error).

| | Games | RL wins | Draws | Loses | Mean difference | Median |
|---|---|---|---|---|---|---|
| All | 1,360 | 61.8 % | 7.3 % | 31.0 % | **+3.73 ± 0.26** | +4 |
| Brute force starts | 680 | 48.5 % | 7.9 % | 43.5 % | +0.73 ± 0.34 | 0 |
| RL starts | 680 | 75.0 % | 6.6 % | 18.4 % | +6.73 ± 0.35 | +6 |

![Final challenge histograms: point difference when brute force starts and when the RL agent starts](web/reto_final.svg)

Starting is worth about 6 points in this game: the RL agent wins clearly when it starts and stays slightly ahead when brute force starts. Data in `rl/results/challenge_final.csv`; the chart is regenerated with `python rl/histograms.py rl/results/challenge_final.csv web/reto_final.svg`.

### What did not work

The generalist with rival-style features (trained against four different rivals) plays worse than the search without a network: the missing information was tactical (what the rival captures in one action), not who the rival is. It stays in the front end as a contrast.

## Move and position space

Measured with the web engine over 47 positions from real games, with the two cards to insert known:

| Per turn (2 actions) | Average |
|---|---|
| Sequences counting everything (32 rotations and 64 insertions per action) | 9,216 |
| Sequences without no-op actions (rotations of symmetric cards and repeated orientations when inserting) | 4,003 |
| Distinct end states | 2,600 to 2,800 |
| End states that win some cat | ≈ 300 |

- Per action there are about 21 distinct rotations (out of 32) and 40 distinct insertions (out of 64).
- What is left when going from sequences to end states are rotations that undo each other (≈ 15 per turn), pairs of rotations in different cells that give the same result in either order (≈ 190), and insertions followed by a rotation that amount to inserting with another orientation. Rotating and undoing remains as a single "null turn": it is legal and can serve to leave the rival no path.
- Inserting twice through the same row or column is almost never redundant: inserting from the top and then from the bottom leaves the column unchanged except for the card at one end, which is swapped for the new one, and that cannot be achieved with a single action.

Possible positions (board, orientations, the 2 visible deck cards and cat points), counting the board symmetries. Reflections do not count: they reverse the clockwise direction in which homes and cats advance.

| | Without symmetry | With symmetry |
|---|---|---|
| Start (14 free cells; corners, homes and cats fixed). The only symmetry is the 180° turn. | ≈ 2.0 × 10¹⁸ | ≈ 1.0 × 10¹⁸ |
| Any moment (16 cells, 2 homes and 2 cats anywhere on the ring). Symmetries: 90°, 180° and 270° turns. | ≈ 3.2 × 10²⁴ | ≈ 8.0 × 10²³ |

Too many to store the best move for each: the policies compute each turn on the fly.

## Results with the default parameters

30 solitaire games (`main.R`, seed 2016), measured when a 180° turn cost a single action; the figures with the current rule are in the benchmark below:

| Policy | Complete games | Turns: mean | Median | Best | Worst |
|---|---|---|---|---|---|
| Random (cap of 400 turns) | 90 % | 266 | 270 | 116 | 400 |
| Greedy | 100 % | 10.6 | 11 | 5 | 15 |
| Greedy without mandatory rotation | 100 % | 8.6 | 9 | 6 | 12 |

Allowing two insertions per turn saves about two turns per game. These numbers and those of the benchmark were measured with the earlier assumed deck (26 cards: 8, 6, 4, 3, 3, 2); they remain to be measured again with the real deck.

### Benchmark

`bench.R` plays each policy on the same deals and compares by seed. There are two fixed sets: development (100 deals, seeds 1001–1100) to tune weights and evaluation (200 deals, seeds 5001–5200) to report. It runs in parallel and saves a CSV in `results/` with the commit hash.

```bash
Rscript bench.R eval oficial    # two insertions allowed
Rscript bench.R eval rotacion   # variant with mandatory rotation
```

Evaluation set, 200 deals, with mandatory rotation (the variant; in these runs it was called "oficial"), 90° or 270° rotations per action and the earlier assumed deck of 26 cards:

| Policy | Turns: mean | Median | Best | Worst | ≤ 7 turns | Paired difference vs. greedy (95 % CI) |
|---|---|---|---|---|---|---|
| Greedy (`policy_greedy`) | 11.3 | 11 | 6 | 18 | 3.5 % | — |
| Search per action, whole deck | 11.1 | 11 | 6 | 18 | 4 % | −0.15 (−0.46 to 0.17) |
| Search per action, exact belief | 11.2 | 11 | 6 | 19 | 4 % | −0.12 (−0.42 to 0.23) |
| **Search per turn, exact belief** | **8.9** | **9** | 5 | 13 | **20 %** | **−2.38 (−2.69 to −2.08)** |

Without mandatory rotation, which is the real rule (in those runs it was called "libre"), the per-turn search drops from 8.7 to 6.8 turns on average (−1.86; CI −2.12 to −1.62) and finishes in 7 turns or fewer in 78 % of the deals.

- The full-turn search is the big improvement: it wins in 84 % of the deals and loses in 8.5 %.
- The exact belief about the deck does not change the one-action result: the difference against averaging over the whole deck is within the noise.
- With 15 games in parallel, the greedy policy takes 13 to 25 s per game and the per-turn search about 1 s.
- Before the rule change, when a 180° turn cost one action, the figures were 11.1 and 8.5 turns (CSV with the `_giro180` suffix in `results/`).

### Looking at the next turn (`w_next`)

With the real deck and the real rules (two insertions allowed):

| Set | `turno` (w_next = 0) | `w_next = 0.5` | Paired difference (95 % CI) | Time per game |
|---|---|---|---|---|
| Development, 100 deals (to choose the weight; 0.25 and 0.75 were also tried) | 8.05 | 7.71 | −0.34 (−0.56 to −0.11) | 2 s → 15 s |
| Evaluation, 200 deals | 7.78 | 7.62 | −0.15 (−0.33 to 0.03), p = 0.10 | 0.5 s → 13 s |

The improvement in development is not clearly confirmed in evaluation and costs 25 times more time, so it stays as an option and not as the default.

## Usage

```r
source("functions.R"); source("cards.R"); source("game.R"); source("policies.R")
res <- play_game(game_params(), policy_greedy(), n_players = 1, seed = 1)
res$turns

source("fast.R"); load_fast_engine()
res <- play_game(game_params(), policy_search(horizon = "turno"), n_players = 1, seed = 1)
```

`main.R` runs an example game and the comparisons above; it takes about 4 minutes.

## Tests

```bash
Rscript -e 'testthat::test_file("tests/test_game.R")'
```

```bash
Rscript -e 'testthat::test_file("tests/test_fast.R")'
```

`test_game.R` tests the rules (21 tests). `test_fast.R` tests the equivalence of the fast engine with the R one and the search (8 tests, about 14,000 expectations, under 1 minute), including a position in which the adaptive second action is worth 7.5 and the non-adaptive one 7.

## Files

| File | Contents |
|---|---|
| `cards.R` | The six types of gutter card. |
| `functions.R` | Utilities: matrices, circular algebra, insertion and rotation on the board. |
| `game.R` | Rules engine: setup, paths, actions, captures, turns and game. |
| `policies.R` | Playing policies and solitaire simulation. |
| `fast.R` | Loading of the fast engine and translation of the R state. |
| `src/engine.cpp` | Fast engine in C++: captures, insertion and search. |
| `bench.R` | Paired benchmark of solitaire policies. |
| `main.R` | Usage example and policy comparison. |
| `web/index.html` | Web game: you vs. machine or machine vs. machine (rules, search and animations in JavaScript), in English and Spanish. |
| `web/rl.js`, `web/models/` | Reinforcement-learning agents in the browser: features, network and search; models exported as JSON. |
| `rl/` | Stage 2: C++ engine for Python, TD(λ) agent, Monte Carlo evaluation, league and final challenge (see `rl/README.md`). |
| `tests/test_game.R` | Engine tests. |
| `tests/test_fast.R` | Equivalence of the fast engine with the R engine. |
