"""Reto final: el agente contra el optimizador de fuerza bruta durante un tiempo fijo, con todos los núcleos.

  python challenge.py weights/mejor.npz --minutes 30 --workers 16 --opp 1

Alterna quién empieza (partidas pares: empieza la fuerza bruta; impares: empieza el agente), cada una con
un reparto al azar distinto. Guarda cada diferencia de puntos (agente menos fuerza bruta) en
results/challenge_<tag>.csv con la columna `starts` ("bruta" o "rl"), e imprime el resumen y los dos
histogramas en texto.
"""
import argparse, csv, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from env import Game, set_featset
from eval import agent_move, load_net


def play_batch(args):
    path, opp, ply, K, seeds = args
    net = load_net(path); set_featset(net.featset)
    out = []
    for seed in seeds:
        me = seed % 2            # pares: empieza la fuerza bruta (jugador 0), el agente es el 1
        game = Game(seed=seed, first=0)
        while not game.over:
            a = agent_move(net, game, ply) if game.player == me else game.opt_action(opp, K)
            game.apply(a)
        s = game.scores()
        out.append((seed, "rl" if me == 0 else "bruta", s[me] - s[1 - me], game.info()["turn"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("weights")
    ap.add_argument("--minutes", type=float, default=30)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--opp", type=int, default=1)
    ap.add_argument("--ply", type=int, default=2)
    ap.add_argument("--K", type=int, default=60)
    ap.add_argument("--batch", type=int, default=20, help="partidas por tarea")
    ap.add_argument("--seed0", type=int, default=1_000_000)
    ap.add_argument("--tag", default="final")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "results", "challenge_%s.csv" % a.tag)
    t0 = time.time(); rows = []; next_seed = a.seed0
    with Pool(a.workers) as pool, open(out_path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["seed", "starts", "diff", "turns"])
        pending = []
        while time.time() - t0 < a.minutes * 60:
            while len(pending) < a.workers * 2:
                seeds = list(range(next_seed, next_seed + a.batch)); next_seed += a.batch
                pending.append(pool.apply_async(play_batch, ((a.weights, a.opp, a.ply, a.K, seeds),)))
            done = [p for p in pending if p.ready()]
            if not done:
                time.sleep(0.2); continue
            for p in done:
                for r in p.get():
                    rows.append(r); w.writerow(r)
                pending.remove(p)
            f.flush()
        # termina lo que ya está en marcha
        for p in pending:
            for r in p.get():
                rows.append(r); w.writerow(r)
    d = np.array([r[2] for r in rows]); st = np.array([r[1] for r in rows])
    print("%d partidas en %.1f min (%.1f por segundo) | agente %s vs nivel %d" % (len(d), (time.time() - t0) / 60, len(d) / (time.time() - t0), os.path.basename(a.weights), a.opp))
    for name, m in [("todas", np.ones(len(d), bool)), ("empieza la fuerza bruta", st == "bruta"), ("empieza el RL", st == "rl")]:
        x = d[m]; se = x.std(ddof=1) / np.sqrt(len(x))
        print("  %-24s n=%6d  gana %.3f  empata %.3f  pierde %.3f  dif media %+.2f ± %.2f  mediana %+.0f" % (name, len(x), (x > 0).mean(), (x == 0).mean(), (x < 0).mean(), x.mean(), se, np.median(x)))
    edges = np.arange(-40, 41, 5)
    for name, m in [("empieza la fuerza bruta", st == "bruta"), ("empieza el RL", st == "rl")]:
        h, _ = np.histogram(d[m], bins=edges)
        print("\nHistograma, %s (diferencia agente menos fuerza bruta):" % name)
        for lo, c in zip(edges[:-1], h):
            print("  %+4d a %+4d | %-50s %d" % (lo, lo + 5, "#" * int(50 * c / max(1, h.max())), c))
    print("\nCSV:", out_path)


if __name__ == "__main__":
    main()
