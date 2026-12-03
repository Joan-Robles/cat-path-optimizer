"""Vuelca una posición de partida y sus rasgos (conjuntos 1 y 2) en JSON, para comparar con web/rl.js.

  python dump_state.py --seed 7 --moves 5 > state.json
Juega `moves` acciones del optimizador desde el reparto `seed` y vuelca el estado del jugador en turno.
"""
import argparse, json, os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from env import Game, set_featset

ap = argparse.ArgumentParser()
ap.add_argument("--seed", type=int, default=7)
ap.add_argument("--moves", type=int, default=5)
a = ap.parse_args()
g = Game(seed=a.seed, first=0)
for _ in range(a.moves):
    if g.over:
        break
    g.apply(g.opt_action(1))
info = g.info(); b = g.board()
out = dict(board=b, info=info)
for fs in (1, 2, 3, 4):
    set_featset(fs)
    out["features_%d" % fs] = [float(x) for x in g.features(info["player"])]
    ids, rews, F = g.afterstates()
    out["afterstates_%d" % fs] = dict(ids=[int(i) for i in ids], rewards=[float(r) for r in rews], first=[float(x) for x in F[0]])
print(json.dumps(out))
