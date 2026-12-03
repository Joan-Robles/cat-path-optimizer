"""Evaluación pareada del agente contra el optimizador, en paralelo.

  python eval.py weights/A_last.npz --opp 1 --games 400 --ply 1
  python eval.py weights/A_last.npz --opp 2 --games 200 --ply 2 --workers 12

ply 1: elige la acción con mejor recompensa inmediata + V(post-estado).
ply 2: en la primera acción del turno recorre las dos acciones (estados finales del turno) y evalúa
       la red al final del turno, como la búsqueda de dos capas de TD-Gammon.
Cada partida g usa la semilla seed0 + g // 2: las pares las juega el agente de primero y las impares de segundo.
"""
import argparse, os, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from env import Game, set_featset
from agent import ValueNet, SCALE

FEAT_TOWIN = 160 + 112 + 12 + 6 + 1 + 3 + 1 + 3


def agent_move(net, game, ply, beta=1.0):
    """beta escala el valor de la red en la búsqueda: 0 = solo recompensa inmediata (red nula), 1 = completo."""
    info = game.info()
    if ply >= 2 and info["action"] == 1:
        ids, rews, F = game.turn_ends()
        if len(ids):
            vals, _ = net.forward_batch(F)
            q = rews / SCALE + beta * np.where(F[:, FEAT_TOWIN] <= 1e-9, 0.0, vals)
            # mejor estado final por primera acción
            best = {}
            for i, a in enumerate(ids):
                if a not in best or q[i] > best[a]:
                    best[int(a)] = q[i]
            return max(best, key=best.get)
    ids, rews, F = game.afterstates()
    vals, _ = net.forward_batch(F)
    q = rews / SCALE + beta * np.where(F[:, FEAT_TOWIN] <= 1e-9, 0.0, vals)
    return int(ids[int(np.argmax(q))])


_NETS = {}


def load_net(path):
    if path not in _NETS:
        _NETS[path] = ValueNet.load(path)
    return _NETS[path]


def play_one(args):
    """Una partida: el agente (`path`) contra el optimizador de nivel `opp`, o contra otro agente si
    `opp_path` no es None (entonces ambos juegan con la misma búsqueda `ply`). Los rasgos se calculan con
    el conjunto de cada red antes de cada decisión, así dos redes con conjuntos distintos pueden enfrentarse."""
    path, g, opp, ply, K, seed0, opp_path, beta = args
    net = load_net(path)
    me = g % 2
    game = Game(seed=seed0 + g // 2, first=0)
    t_agent = 0.0
    while not game.over:
        if game.player == me:
            set_featset(net.featset)
            t = time.time(); a = agent_move(net, game, ply, beta); t_agent += time.time() - t
        elif opp_path:
            onet = load_net(opp_path); set_featset(onet.featset)
            a = agent_move(onet, game, ply, beta)
        else:
            a = game.opt_action(opp, K)
        game.apply(a)
    s = game.scores()
    return s[me] - s[1 - me], game.info()["turn"], t_agent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("weights")
    ap.add_argument("--opp", type=int, default=1)
    ap.add_argument("--games", type=int, default=400)
    ap.add_argument("--ply", type=int, default=1)
    ap.add_argument("--K", type=int, default=60)
    ap.add_argument("--seed0", type=int, default=20_000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--opp-weights", default=None, help="otra red como rival (en vez del optimizador)")
    ap.add_argument("--beta", type=float, default=1.0, help="peso del valor de la red en la búsqueda")
    a = ap.parse_args()
    t0 = time.time()
    jobs = [(a.weights, g, a.opp, a.ply, a.K, a.seed0, a.opp_weights, a.beta) for g in range(a.games)]
    with Pool(a.workers) as pool:
        res = pool.map(play_one, jobs, chunksize=4)
    d = np.array([r[0] for r in res]); turns = np.array([r[1] for r in res]); ta = np.array([r[2] for r in res])
    se = d.std(ddof=1) / np.sqrt(len(d))
    rival = os.path.basename(a.opp_weights) if a.opp_weights else "nivel %d" % a.opp
    print("%s (beta %.2f) vs %s, ply %d, %d partidas: gana %.3f, empata %.3f, pierde %.3f | dif %+.2f ± %.2f (IC95 %+.2f a %+.2f) | turnos %.1f | %.2f s de agente por partida | %.0f s" % (
        os.path.basename(a.weights), a.beta, rival, a.ply, len(d), (d > 0).mean(), (d == 0).mean(), (d < 0).mean(), d.mean(), se, d.mean() - 1.96 * se, d.mean() + 1.96 * se, turns.mean(), ta.mean(), time.time() - t0))


if __name__ == "__main__":
    main()
