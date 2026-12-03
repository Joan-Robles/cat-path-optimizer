"""Liga de versiones: todos contra todos con partidas al azar pareadas.

  python ladder.py weights/H_last.npz weights/K_last.npz zero opt1 opt2 --games 200 --workers 12

Participantes: rutas .npz (agentes con búsqueda de dos capas), `zero` (búsqueda de dos capas sin red:
desempate al azar), `opt1` (optimizador de turno completo) y `opt2` (optimizador que piensa en la
respuesta del rival, K = 60). Imprime la matriz de diferencias medias de puntos (fila menos columna),
el error estándar y el balance total de cada participante.
"""
import argparse, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from env import Game, set_featset
from eval import agent_move, load_net


def play(args):
    a, b, g, ply, K, seed0 = args
    me = g % 2
    game = Game(seed=seed0 + g // 2, first=0)
    players = {me: a, 1 - me: b}
    while not game.over:
        who = players[game.player]
        if who == "opt1":
            act = game.opt_action(1, K)
        elif who == "opt2":
            act = game.opt_action(2, K)
        else:
            net = load_net(who); set_featset(net.featset)
            act = agent_move(net, game, ply)
        game.apply(act)
    s = game.scores()
    return s[me] - s[1 - me]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("players", nargs="+")
    ap.add_argument("--games", type=int, default=200, help="partidas por pareja (pares)")
    ap.add_argument("--ply", type=int, default=2)
    ap.add_argument("--K", type=int, default=60)
    ap.add_argument("--seed0", type=int, default=30_000)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    zero = os.path.join(here, "weights", "zero.npz")
    players = [zero if p == "zero" else p for p in a.players]
    names = [os.path.basename(p).replace("_last.npz", "").replace(".npz", "") for p in players]
    n = len(players)
    t0 = time.time()
    jobs, index = [], []
    for i in range(n):
        for j in range(i + 1, n):
            for g in range(a.games):
                jobs.append((players[i], players[j], g, a.ply, a.K, a.seed0)); index.append((i, j))
    with Pool(a.workers) as pool:
        res = pool.map(play, jobs, chunksize=4)
    M = np.full((n, n), np.nan); S = np.full((n, n), np.nan); W = np.full((n, n), np.nan)
    I, J = np.triu_indices(n, 1)                      # las parejas, en el orden en que se generaron los trabajos
    D = np.array(res, dtype=float).reshape(len(I), a.games)   # una fila por pareja
    mean = D.mean(axis=1); se = D.std(axis=1, ddof=1) / np.sqrt(a.games)
    M[I, J] = mean; M[J, I] = -mean
    S[I, J] = S[J, I] = se
    W[I, J] = (D > 0).mean(axis=1); W[J, I] = (D < 0).mean(axis=1)
    w = max(len(x) for x in names) + 2
    print("Diferencia media de puntos (fila menos columna), %d partidas por pareja; entre paréntesis, %% de victorias de la fila" % a.games)
    print(" " * w + "".join(("%" + str(w) + "s") % x for x in names) + "   balance")
    for i in range(n):
        cells = "".join(("%" + str(w) + "s") % ("—" if i == j else "%+.1f (%.0f)" % (M[i, j], 100 * W[i, j])) for j in range(n))
        print(("%" + str(w) + "s") % names[i] + cells + "   %+.2f" % np.nanmean(M[i]))
    print("error estándar típico: ±%.2f | %.0f s" % (np.nanmean(S), time.time() - t0))


if __name__ == "__main__":
    main()
