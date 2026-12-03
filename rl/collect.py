"""Evaluación Monte Carlo de una política (cap. 5): juega partidas con la política dada contra el optimizador
y guarda, para cada post-estado del agente, sus rasgos (conjunto 2) y el retorno realizado
G = (diferencia final − diferencia en ese momento) / SCALE.

  python collect.py --games 4000 --workers 8 --out data/mc_zero.npz [--weights w.npz --beta 1]
Sin --weights, la política es la búsqueda de dos capas con red nula (solo recompensa inmediata).
"""
import argparse, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from env import Game, set_featset, n_features
from agent import ValueNet, SCALE
from eval import agent_move, load_net

HERE = os.path.dirname(os.path.abspath(__file__))


def zero_net():
    set_featset(2); net = ValueNet(n_features(), 8, featset=2); net.W1[:] = 0; net.w2[:] = 0; net.b2 = 0.0
    return net


def opponent_move(token, game, rng):
    """Jugada de un rival del conjunto: opt0/opt1/opt2 (fuerza bruta), zero (búsqueda sin red) o una red .npz."""
    if token.startswith("opt"):
        return game.opt_action(int(token[3]), 30)
    if token == "zero":
        return agent_move(zero_net(), game, 2, 0.0)
    net = load_net(token); set_featset(net.featset)
    return agent_move(net, game, 2, 1.0)


def worker(args):
    seeds, weights, beta, pool, featset = args
    set_featset(featset); nf = n_features()
    net = load_net(weights) if weights else None
    if net is None:
        net = zero_net(); beta = 0.0
    X, G, END, GID, OPP = [], [], [], [], []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        token = pool[int(rng.integers(len(pool)))]
        me = seed % 2; game = Game(seed=seed, first=0); recs = []
        while not game.over:
            if game.player == me:
                set_featset(net.featset); a = agent_move(net, game, 2, beta); game.apply(a)
                if not game.over:
                    set_featset(featset); x = game.features(me); s = game.scores()
                    recs.append((x, s[me] - s[1 - me], game.info()["player"] != me))
            else:
                game.apply(opponent_move(token, game, rng))
        s = game.scores(); final = s[me] - s[1 - me]
        if recs:
            xs, ds, ends = zip(*recs)
            X.append(np.array(xs, dtype=np.float32)); G.append((final - np.array(ds)) / SCALE); END.append(np.array(ends))
            GID.append(np.full(len(recs), seed)); OPP.append(np.full(len(recs), token))
    cat = lambda parts, **kw: np.concatenate(parts) if parts else np.zeros(0, **kw)
    return cat(X, dtype=np.float32).reshape(-1, nf), cat(G), cat(END, dtype=bool), cat(GID, dtype=np.int64), cat(OPP, dtype=str)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--games", type=int, default=4000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed0", type=int, default=100_000)
    ap.add_argument("--weights", default=None)
    ap.add_argument("--beta", type=float, default=1.0)
    ap.add_argument("--opp-pool", default="opt1", help="rivales separados por coma: opt0, opt1, opt2, zero o rutas .npz; uno al azar por partida")
    ap.add_argument("--featset", type=int, default=2, help="conjunto de rasgos que se guarda")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "mc_zero.npz"))
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    t0 = time.time()
    seeds = list(range(a.seed0, a.seed0 + a.games))
    chunks = [seeds[i::a.workers * 4] for i in range(a.workers * 4)]
    opp_pool = a.opp_pool.split(",")
    with Pool(a.workers) as pool:
        parts = pool.map(worker, [(c, a.weights, a.beta, opp_pool, a.featset) for c in chunks])
    X = np.concatenate([p[0] for p in parts]); G = np.concatenate([p[1] for p in parts])
    END = np.concatenate([p[2] for p in parts]); GID = np.concatenate([p[3] for p in parts]); OPP = np.concatenate([p[4] for p in parts])
    np.savez_compressed(a.out, X=X, G=G, END=END, GID=GID, OPP=OPP)
    for tok in opp_pool:
        m = OPP == tok
        if m.any(): print("  rival %-28s %5d post-estados | G medio %+.3f" % (tok, m.sum(), G[m].mean()))
    print("%d partidas, %d post-estados (%d de fin de turno) en %.0f s → %s" % (a.games, len(G), END.sum(), time.time() - t0, a.out))
    print("G: media %+.3f, desv %.3f | fin de turno: media %+.3f, desv %.3f" % (G.mean(), G.std(), G[END].mean(), G[END].std()))


if __name__ == "__main__":
    main()
