"""Verifica que las versiones vectorizadas (numpy) dan exactamente lo mismo que los bucles que reemplazaron.

  python check_vectorized.py --games 10 --models weights/mc_pool.npz,weights/zero.npz,weights/mc_fs4_b05.npz

Para cada modelo juega `games` partidas contra el optimizador de turno completo y, en cada decisión del
agente, compara la acción del bucle original con la de la versión vectorizada (búsqueda de dos capas de
eval.py) y, en las primeras acciones, también la elección con exploración de train.py (mismo generador
aleatorio para las dos). Además compara, con datos sintéticos, la máscara de validación de regress.py,
la agregación de la liga (ladder.py) y la de los retornos de collect.py.
"""
import argparse, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from env import Game, set_featset
from agent import ValueNet, TDAgent, SCALE
from eval import agent_move, load_net, FEAT_TOWIN
from train import choose_2ply


# ---- versiones anteriores, copiadas tal cual ----
def agent_move_loop(net, game, ply, beta=1.0):
    info = game.info()
    if ply >= 2 and info["action"] == 1:
        ids, rews, F = game.turn_ends()
        if len(ids):
            vals, _ = net.forward_batch(F)
            q = rews / SCALE + beta * np.where(F[:, FEAT_TOWIN] <= 1e-9, 0.0, vals)
            best = {}
            for i, a in enumerate(ids):
                if a not in best or q[i] > best[a]:
                    best[int(a)] = q[i]
            return max(best, key=best.get)
    ids, rews, F = game.afterstates()
    vals, _ = net.forward_batch(F)
    q = rews / SCALE + beta * np.where(F[:, FEAT_TOWIN] <= 1e-9, 0.0, vals)
    return int(ids[int(np.argmax(q))])


def choose_2ply_loop(agent, game, greedy):
    ids, rews, F = game.turn_ends()
    vals, _ = agent.net.forward_batch(F)
    q = rews / SCALE + np.where(F[:, FEAT_TOWIN] <= 1e-9, 0.0, vals)
    best = {}
    for i, a in enumerate(ids):
        if a not in best or q[i] > best[a]:
            best[int(a)] = float(q[i])
    acts = list(best); qs = np.array([best[a] for a in acts])
    b = int(np.argmax(qs))
    if not greedy and len(acts) > 1 and agent.rng.random() < agent.eps:
        k = int(agent.rng.integers(len(acts) - 1)); k += k >= b
        return acts[k], True, float(qs[b])
    ties = np.flatnonzero(qs >= qs[b] - 1e-9)
    if len(ties) > 1:
        b = int(agent.rng.choice(ties))
    return acts[b], False, float(qs[b])


def ladder_loop(res, index, n):
    M = np.full((n, n), np.nan); S = np.full((n, n), np.nan); W = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(i + 1, n):
            d = np.array([r for r, ij in zip(res, index) if ij == (i, j)])
            M[i, j] = d.mean(); M[j, i] = -d.mean()
            S[i, j] = S[j, i] = d.std(ddof=1) / np.sqrt(len(d))
            W[i, j] = (d > 0).mean(); W[j, i] = (d < 0).mean()
    return M, S, W


def ladder_vec(res, n, games):
    M = np.full((n, n), np.nan); S = np.full((n, n), np.nan); W = np.full((n, n), np.nan)
    I, J = np.triu_indices(n, 1)
    D = np.array(res, dtype=float).reshape(len(I), games)
    mean = D.mean(axis=1); se = D.std(axis=1, ddof=1) / np.sqrt(games)
    M[I, J] = mean; M[J, I] = -mean
    S[I, J] = S[J, I] = se
    W[I, J] = (D > 0).mean(axis=1); W[J, I] = (D < 0).mean(axis=1)
    return M, S, W


def same(a, b):
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    return a.shape == b.shape and np.array_equal(np.isnan(a), np.isnan(b)) and np.array_equal(a[~np.isnan(a)], b[~np.isnan(b)])


def check_games(path, games, seed0, eps):
    net = load_net(path); set_featset(net.featset)
    agent_a = TDAgent(net, eps=eps, seed=0); agent_b = TDAgent(net, eps=eps, seed=0)
    n_dec = n_first = n_explored = 0; t_loop = t_vec = 0.0
    for g in range(games):
        me = g % 2; game = Game(seed=seed0 + g, first=0); k = 0
        while not game.over:
            if game.player == me:
                t = time.perf_counter(); a_loop = agent_move_loop(net, game, 2); t_loop += time.perf_counter() - t
                t = time.perf_counter(); a_vec = agent_move(net, game, 2); t_vec += time.perf_counter() - t
                assert a_loop == a_vec, "%s partida %d decisión %d: bucle %d, vectorizado %d" % (path, g, k, a_loop, a_vec)
                if game.info()["action"] == 1:
                    # elección con exploración de train.py, mismo generador para las dos versiones
                    agent_a.rng = np.random.default_rng(1000 * g + k); agent_b.rng = np.random.default_rng(1000 * g + k)
                    r_loop = choose_2ply_loop(agent_a, game, greedy=False); r_vec = choose_2ply(agent_b, game, greedy=False)
                    assert r_loop[0] == r_vec[0] and r_loop[1] == r_vec[1] and r_loop[2] == r_vec[2], "%s partida %d: train %s vs %s" % (path, g, r_loop, r_vec)
                    n_first += 1; n_explored += r_vec[1]
                game.apply(a_vec); n_dec += 1; k += 1
            else:
                game.apply(game.opt_action(1, 60))
    print("%-28s %2d partidas, %4d decisiones iguales (%d primeras acciones, %d exploradas) | bucle %.3f s, vectorizado %.3f s por decisión" % (
        os.path.basename(path), games, n_dec, n_first, n_explored, t_loop / n_dec, t_vec / n_dec), flush=True)


def check_synthetic(seed=0):
    rng = np.random.default_rng(seed)
    # regress.py: máscara de validación por partidas
    GID = rng.integers(0, 300, 5000); games = np.unique(GID); rng.shuffle(games)
    val_games = set(games[: len(games) // 5].tolist())
    assert np.array_equal(np.array([g in val_games for g in GID]), np.isin(GID, games[: len(games) // 5]))
    # ladder.py: matriz de la liga
    n, G = 5, 12
    index = [(i, j) for i in range(n) for j in range(i + 1, n) for _ in range(G)]
    res = [int(x) for x in rng.integers(-20, 21, len(index))]
    A, B = ladder_loop(res, index, n), ladder_vec(res, n, G)
    assert all(same(x, y) for x, y in zip(A, B))
    # collect.py: retornos de una partida
    recs = [(rng.random(7).astype(np.float32), float(rng.integers(-10, 11)), bool(rng.integers(2))) for _ in range(9)]
    final = 13.0
    X1, G1, E1 = [], [], []
    for x, d, end in recs:
        X1.append(x); G1.append((final - d) / SCALE); E1.append(end)
    xs, ds, ends = zip(*recs)
    X2 = np.array(xs, dtype=np.float32); G2 = (final - np.array(ds)) / SCALE; E2 = np.array(ends)
    assert np.array_equal(np.array(X1), X2) and np.array_equal(np.array(G1), G2) and np.array_equal(np.array(E1), E2)
    print("regress.py, ladder.py y collect.py: iguales con datos sintéticos", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--games", type=int, default=10)
    ap.add_argument("--seed0", type=int, default=500)
    ap.add_argument("--eps", type=float, default=0.3)
    ap.add_argument("--models", default="weights/mc_pool.npz,weights/zero.npz,weights/mc_fs4_b05.npz")
    a = ap.parse_args()
    check_synthetic()
    for p in a.models.split(","):
        check_games(p, a.games, a.seed0, a.eps)
    print("todo igual")
