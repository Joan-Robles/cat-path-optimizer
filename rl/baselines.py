"""Líneas base: niveles del optimizador y una política al azar, en partidas pareadas."""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from env import Game

def duel(level_a, level_b, n, seed0=10_000, K=60):
    diffs = []
    for g in range(n):
        me = g % 2; game = Game(seed=seed0 + g // 2, first=0); rng = np.random.default_rng(g)
        while not game.over:
            lv = level_a if game.player == me else level_b
            a = int(rng.choice(game.legal())) if lv < 0 else game.opt_action(lv, K)
            game.apply(a)
        s = game.scores(); diffs.append(s[me] - s[1 - me])
    d = np.array(diffs); return d.mean(), d.std(ddof=1) / np.sqrt(n), (d > 0).mean(), (d == 0).mean()

for a, b, n, name in [(-1, 1, 200, "azar vs turno"), (0, 1, 200, "accion vs turno"), (1, 1, 200, "turno vs turno"), (2, 1, 60, "rival(K=60) vs turno")]:
    m, se, w, t = duel(a, b, n)
    print("%-22s n=%d  dif %+.2f ± %.2f  gana %.2f  empata %.2f" % (name, n, m, se, w, t), flush=True)
