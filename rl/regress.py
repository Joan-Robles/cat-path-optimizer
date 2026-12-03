"""Ajusta la red de valor por regresión a los retornos Monte Carlo guardados por collect.py (Adam, minilotes,
validación por partidas). Guarda los pesos con el conjunto de rasgos 2.

  python regress.py data/mc_zero.npz weights/mc_zero.npz --hidden 160 --epochs 40
"""
import argparse, os, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import numpy as np
from agent import ValueNet

ap = argparse.ArgumentParser()
ap.add_argument("data"); ap.add_argument("out")
ap.add_argument("--hidden", type=int, default=160)
ap.add_argument("--epochs", type=int, default=40)
ap.add_argument("--lr", type=float, default=1e-3)
ap.add_argument("--batch", type=int, default=256)
ap.add_argument("--l2", type=float, default=1e-5)
ap.add_argument("--featset", type=int, default=2, help="1 recorta a 304 rasgos, 2 a 424, 3 usa los 432")
ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
d = np.load(a.data); X, G, END, GID = d["X"], d["G"], d["END"], d["GID"]
X = X[:, :{1: 304, 2: 424, 3: 432, 4: 432}[a.featset]]
rng = np.random.default_rng(a.seed)
games = np.unique(GID); rng.shuffle(games); val_games = set(games[: len(games) // 5].tolist())
val = np.array([g in val_games for g in GID]); tr = ~val
net = ValueNet(X.shape[1], a.hidden, seed=a.seed, featset=a.featset)
m = [np.zeros_like(p) for p in net.params()] + [0.0]; v = [np.zeros_like(p) for p in net.params()] + [0.0]; t = 0
b1, b2, eps = 0.9, 0.999, 1e-8
def evaluate(mask):
    pred, _ = net.forward_batch(X[mask]); g = G[mask]
    return np.mean((pred - g) ** 2), np.corrcoef(pred, g)[0, 1]
best = (np.inf, None); t0 = time.time()
Xtr, Gtr = X[tr], G[tr]
for ep in range(1, a.epochs + 1):
    order = rng.permutation(len(Gtr))
    for k in range(0, len(order), a.batch):
        idx = order[k:k + a.batch]; xb = Xtr[idx]; yb = Gtr[idx]
        H = np.tanh(xb @ net.W1.T + net.b1); pred = H @ net.w2 + net.b2
        dd = (pred - yb) / len(idx)
        gw2 = H.T @ dd + a.l2 * net.w2; gb2 = dd.sum()
        dH = np.outer(dd, net.w2) * (1 - H * H)
        gW1 = dH.T @ xb + a.l2 * net.W1; gb1 = dH.sum(axis=0)
        t += 1
        for j, (p, g) in enumerate(zip([net.W1, net.b1, net.w2], [gW1, gb1, gw2])):
            m[j] = b1 * m[j] + (1 - b1) * g; v[j] = b2 * v[j] + (1 - b2) * g * g
            p -= a.lr * (m[j] / (1 - b1 ** t)) / (np.sqrt(v[j] / (1 - b2 ** t)) + eps)
        m[3] = b1 * m[3] + (1 - b1) * gb2; v[3] = b2 * v[3] + (1 - b2) * gb2 ** 2
        net.b2 -= a.lr * (m[3] / (1 - b1 ** t)) / (np.sqrt(v[3] / (1 - b2 ** t)) + eps)
    mse_tr, c_tr = evaluate(tr); mse_va, c_va = evaluate(val); mse_end, c_end = evaluate(val & END)
    if mse_va < best[0]:
        best = (mse_va, ep); net.save(a.out)
    print("época %2d | entrenamiento ECM %.3f corr %.3f | validación ECM %.3f corr %.3f | fin de turno (val) ECM %.3f corr %.3f%s" % (
        ep, mse_tr, c_tr, mse_va, c_va, mse_end, c_end, "  *" if best[1] == ep else ""), flush=True)
g = G[val]; print("referencia: ECM del predictor nulo %.3f, del promedio %.3f | fin de turno: nulo %.3f, promedio %.3f | %.0f s" % (
    np.mean(g ** 2), g.var(), np.mean(G[val & END] ** 2), G[val & END].var(), time.time() - t0))
print("mejor época %d (ECM val %.3f) guardada en %s" % (best[1], best[0], a.out))
