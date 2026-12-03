"""Entrenamiento del agente TD(λ) contra el optimizador de turnos.

Uso:
  python train.py --games 5000 --opp 1 --alpha 0.02 --lam 0.7 --eps 0.05 --tag base

Cada `--eval-every` partidas juega `--eval-games` partidas pareadas (mitad empezando el agente,
mitad el rival) sin exploración ni aprendizaje contra el nivel `--eval-opp`, y guarda los pesos y
una fila en results/<tag>.csv.
"""
import argparse, csv, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np
from env import Game, n_features, set_featset, LEVEL_TURNO
from agent import ValueNet, TDAgent, Replay, SCALE

HERE = os.path.dirname(os.path.abspath(__file__))
FEAT_TOWIN = 160 + 112 + 12 + 6 + 1 + 3 + 1 + 3  # índice del rasgo "gatos que faltan" (0 = terminal)


def choose_2ply(agent, game, greedy):
    """Primera acción del turno con búsqueda sobre las dos acciones y la red al final del turno
    (TD-Gammon 2.x). Devuelve (acción, exploró, mejor valor esperado de la acción elegida)."""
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


def play_episode(game, agent, me, opp_level, learn=True, opp_param=60, ply=1, reward="dense", replay=None):
    """Juega una partida completa. Devuelve (puntos del agente, puntos del rival).

    reward = "dense": la recompensa es la diferencia de puntos en cada paso.
    reward = "final": solo al final, la diferencia final de puntos (Monte Carlo si λ = 1)."""
    agent.begin_episode()
    prev = None   # rasgos del último post-estado del agente
    R = 0.0       # recompensa acumulada desde ese post-estado (puntos del rival, en negativo)
    dense = reward == "dense"
    while not game.over:
        if game.player == me:
            if ply >= 2 and game.info()["action"] == 1:
                a, explored, q_star = choose_2ply(agent, game, greedy=not learn)
            else:
                ids, rews, F = game.afterstates()
                terminal = F[:, FEAT_TOWIN] <= 1e-9
                a, explored, q_star = agent.choose(ids, rews, F, terminal, greedy=not learn)
            pts, _ = game.apply(a)
            x = game.features(me)
            if learn and prev is not None:
                if explored:
                    # q_star mezcla recompensa inmediata y valor; con recompensa final se usa solo el valor
                    target = R + (q_star if dense else agent.value(x))
                else:
                    target = R + (pts / SCALE if dense else 0.0) + (0.0 if game.over else agent.value(x))
                    if replay is not None:
                        replay.add(prev, R + (pts / SCALE if dense else 0.0), x, game.over)
                if agent.alpha > 0:
                    agent.update(prev, target)
                if explored:
                    agent.reset_traces()
            prev = x
            R = 0.0
        else:
            a = game.opt_action(opp_level, opp_param)
            pts, _ = game.apply(a)
            if dense:
                R -= pts / SCALE
        if learn and game.over and prev is not None:
            s = game.scores()
            final = R if dense else (s[me] - s[1 - me]) / SCALE
            if replay is not None:
                replay.add(prev, final, None, True)
            if agent.alpha > 0:
                agent.update(prev, final)
            prev = None
    s = game.scores()
    return s[me], s[1 - me]


def evaluate(net, n_games, opp_level, seed0=10_000, opp_param=60, ply=1):
    agent = TDAgent(net, eps=0.0, seed=1)
    diffs, wins, ties = [], 0, 0
    for g in range(n_games):
        me = g % 2
        game = Game(seed=seed0 + g // 2, first=0)
        mine, theirs = play_episode(game, agent, me, opp_level, learn=False, opp_param=opp_param, ply=ply)
        d = mine - theirs
        diffs.append(d); wins += d > 0; ties += d == 0
    diffs = np.array(diffs)
    se = diffs.std(ddof=1) / np.sqrt(len(diffs)) if len(diffs) > 1 else 0.0
    return dict(n=n_games, win=wins / n_games, tie=ties / n_games, diff=diffs.mean(), se=se)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--games", type=int, default=5000)
    ap.add_argument("--opp", type=int, default=LEVEL_TURNO, help="nivel del rival en el entrenamiento")
    ap.add_argument("--eval-opp", type=int, default=LEVEL_TURNO)
    ap.add_argument("--alpha", type=float, default=0.02)
    ap.add_argument("--lam", type=float, default=0.7)
    ap.add_argument("--eps", type=float, default=0.05)
    ap.add_argument("--eps-final", type=float, default=0.01)
    ap.add_argument("--hidden", type=int, default=160)
    ap.add_argument("--eval-every", type=int, default=500)
    ap.add_argument("--eval-games", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="base")
    ap.add_argument("--init", default=None, help="pesos iniciales (.npz)")
    ap.add_argument("--ply", type=int, default=1, help="2: búsqueda sobre el turno completo al elegir la primera acción")
    ap.add_argument("--eval-ply", type=int, default=None)
    ap.add_argument("--reward", choices=["dense", "final"], default="dense")
    ap.add_argument("--featset", type=int, default=1, help="1 base, 2 base + conectividad del anillo")
    ap.add_argument("--replay-every", type=int, default=0, help="partidas entre pasadas por lotes (0 = sin lotes)")
    ap.add_argument("--replay-passes", type=int, default=2)
    ap.add_argument("--replay-lr", type=float, default=1e-3)
    ap.add_argument("--replay-cap", type=int, default=60_000)
    args = ap.parse_args()

    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "weights"), exist_ok=True)
    if args.init:
        net = ValueNet.load(args.init); set_featset(net.featset)
    else:
        set_featset(args.featset); net = ValueNet(n_features(), args.hidden, seed=args.seed, featset=args.featset)
    agent = TDAgent(net, alpha=args.alpha, lam=args.lam, eps=args.eps, seed=args.seed)
    replay = Replay(net, net.W1.shape[1], cap=args.replay_cap, lr=args.replay_lr, seed=args.seed) if args.replay_every else None
    loss = float("nan")
    log_path = os.path.join(HERE, "results", args.tag + ".csv")
    new = not os.path.exists(log_path)
    log = open(log_path, "a", newline="")
    w = csv.writer(log)
    if new:
        w.writerow(["games", "secs", "train_win", "train_diff", "eval_win", "eval_tie", "eval_diff", "eval_se", "eps", "replay_loss"])
    t0 = time.time(); tw, td = [], []
    rng = np.random.default_rng(args.seed + 1)
    for g in range(1, args.games + 1):
        # exploración que baja linealmente hasta eps_final
        agent.eps = args.eps + (args.eps_final - args.eps) * min(1.0, g / args.games)
        me = int(rng.integers(2))
        game = Game(seed=int(rng.integers(2**62)), first=0)
        mine, theirs = play_episode(game, agent, me, args.opp, learn=True, ply=args.ply, reward=args.reward, replay=replay)
        tw.append(mine > theirs); td.append(mine - theirs)
        if replay is not None and g % args.replay_every == 0:
            loss = replay.fit(args.replay_passes)
        if g % args.eval_every == 0 or g == args.games:
            ev = evaluate(net, args.eval_games, args.eval_opp, ply=args.eval_ply or args.ply)
            net.save(os.path.join(HERE, "weights", "%s_%06d.npz" % (args.tag, g)))
            net.save(os.path.join(HERE, "weights", "%s_last.npz" % args.tag))
            w.writerow([g, round(time.time() - t0), np.mean(tw), np.mean(td), ev["win"], ev["tie"], ev["diff"], ev["se"], agent.eps, loss]); log.flush()
            if not np.isfinite(ev["diff"]) or np.abs(net.W1).max() > 1e3:
                print("DIVERGIO en la partida %d" % g, flush=True); break
            print("%6d partidas | %5.0f s | entrenando: gana %.2f, dif %+.1f | eval vs nivel %d: gana %.2f, empata %.2f, dif %+.2f ± %.2f | lotes: pérdida %.3f, %d transiciones" % (
                g, time.time() - t0, np.mean(tw), np.mean(td), args.eval_opp, ev["win"], ev["tie"], ev["diff"], ev["se"], loss, replay.n if replay else 0), flush=True)
            tw, td = [], []


if __name__ == "__main__":
    main()
