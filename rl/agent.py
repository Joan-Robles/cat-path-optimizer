"""Agente de aprendizaje por refuerzo para "No sin mi gato".

Sigue a Sutton y Barto: una función de valor de post-estados (sección 6.6) aproximada con una red
de una capa oculta (cap. 9, TD-Gammon en 14.1), entrenada con TD(λ) con descenso de gradiente y
trazas de elegibilidad (figura 9.1):

    δ = R + γ V(S') − V(S),   e ← γ λ e + ∇V(S),   w ← w + α δ e

La jugada se elige entre los post-estados (greedy con exploración ε). Como en el tres en raya del
capítulo 1 y en Q(λ) de Watkins (figura 9.9), una jugada exploratoria no respalda su valor hacia
atrás: el estado anterior se actualiza hacia el mejor post-estado y las trazas se ponen en cero.

V(S) estima la diferencia final de puntos (míos menos los del rival) en unidades de SCALE puntos.
"""
import numpy as np

SCALE = 10.0  # puntos por unidad de valor


def best_per_first(ids, q):
    """Mejor valor por primera acción en la búsqueda de dos capas: máximo por segmento sobre los estados
    finales del turno (ids repite la primera acción de cada hoja). Devuelve (acciones, mejor q) en orden de
    primera aparición, igual que el recorrido hoja por hoja."""
    uniq, first, inv = np.unique(ids, return_index=True, return_inverse=True)
    qbest = np.full(len(uniq), -np.inf)
    np.maximum.at(qbest, inv, q)
    order = np.argsort(first, kind="stable")
    return uniq[order], qbest[order]


class ValueNet:
    """Red x → tanh(W1 x + b1) → w2·h + b2, con gradiente a mano."""

    def __init__(self, nf, nh=160, seed=0, featset=1):
        self.featset = featset
        rng = np.random.default_rng(seed)
        self.W1 = (rng.standard_normal((nh, nf)) / np.sqrt(nf)).astype(np.float64)
        self.b1 = np.zeros(nh)
        self.w2 = (rng.standard_normal(nh) / np.sqrt(nh)) * 0.1
        self.b2 = 0.0

    def params(self):
        return [self.W1, self.b1, self.w2]

    def forward_batch(self, X):
        H = np.tanh(X @ self.W1.T + self.b1)
        return H @ self.w2 + self.b2, H

    def forward(self, x):
        h = np.tanh(self.W1 @ x + self.b1)
        return float(h @ self.w2 + self.b2), h

    def grad(self, x, h):
        """Gradiente de V respecto a (W1, b1, w2, b2) en x, dado h = capa oculta en x."""
        dz = self.w2 * (1.0 - h * h)
        return [np.outer(dz, x), dz, h.copy(), 1.0]

    def save(self, path):
        np.savez(path, W1=self.W1, b1=self.b1, w2=self.w2, b2=np.array(self.b2), featset=np.array(getattr(self, "featset", 1)))

    @classmethod
    def load(cls, path):
        d = np.load(path)
        net = cls.__new__(cls)
        net.W1 = d["W1"]; net.b1 = d["b1"]; net.w2 = d["w2"]; net.b2 = float(d["b2"])
        net.featset = int(d["featset"]) if "featset" in d else 1
        return net


class TDAgent:
    def __init__(self, net, alpha=0.02, lam=0.7, eps=0.05, seed=0, clip=3.0):
        self.net = net
        self.clip = clip
        self.alpha = alpha
        self.lam = lam
        self.eps = eps
        self.rng = np.random.default_rng(seed)
        self.reset_traces()

    def reset_traces(self):
        n = self.net
        self.e = [np.zeros_like(n.W1), np.zeros_like(n.b1), np.zeros_like(n.w2), 0.0]

    def begin_episode(self):
        self.reset_traces()

    def value(self, x):
        return self.net.forward(x)[0]

    def choose(self, ids, rewards, feats, terminal_mask, greedy=False):
        """Elige una acción entre los post-estados. Devuelve (acción, exploró, mejor valor esperado)."""
        vals, _ = self.net.forward_batch(feats)
        q = rewards / SCALE + np.where(terminal_mask, 0.0, vals)
        best = int(np.argmax(q))
        if not greedy and len(ids) > 1 and self.rng.random() < self.eps:
            k = int(self.rng.integers(len(ids) - 1))
            if k >= best:
                k += 1
            return int(ids[k]), True, float(q[best])
        # desempate al azar entre valores iguales
        ties = np.flatnonzero(q >= q[best] - 1e-9)
        if len(ties) > 1:
            best = int(self.rng.choice(ties))
        return int(ids[best]), False, float(q[best])

    def update(self, x_prev, target):
        """Un paso de TD(λ): acumula la traza con ∇V(x_prev) y corrige los pesos con δ."""
        n = self.net
        v, h = n.forward(x_prev)
        g = n.grad(x_prev, h)
        lam = self.lam
        for i in range(3):
            self.e[i] *= lam
            self.e[i] += g[i]
        self.e[3] = lam * self.e[3] + g[3]
        delta = target - v
        # recorte del error TD: evita que una racha de estimaciones malas dispare los pesos
        delta = float(np.clip(delta, -self.clip, self.clip))
        a = self.alpha * delta
        n.W1 += a * self.e[0]
        n.b1 += a * self.e[1]
        n.w2 += a * self.e[2]
        n.b2 += a * self.e[3]
        return delta


class Replay:
    """Actualización por lotes (sección 6.3 del libro): guarda las transiciones del agente y, cada tantas
    partidas, repite varias pasadas de TD(0) por minilotes sobre todas ellas. Los objetivos se recalculan
    con una copia congelada de la red al empezar cada pasada. Los pesos se mueven con Adam.

    Transición: (x, r, x', terminal) con r = puntos del rival en negativo + puntos de mi acción, en
    unidades de SCALE. Solo se guardan las transiciones greedy."""

    def __init__(self, net, nf, cap=60_000, lr=1e-3, batch=256, seed=0):
        self.net = net; self.cap = cap; self.lr = lr; self.batch = batch
        self.X = np.zeros((cap, nf), dtype=np.float32); self.X2 = np.zeros((cap, nf), dtype=np.float32)
        self.r = np.zeros(cap); self.done = np.zeros(cap, dtype=bool)
        self.n = 0; self.i = 0
        self.rng = np.random.default_rng(seed)
        self.m = [np.zeros_like(p) for p in net.params()] + [0.0]
        self.v = [np.zeros_like(p) for p in net.params()] + [0.0]
        self.t = 0

    def add(self, x, r, x2, done):
        self.X[self.i] = x; self.r[self.i] = r; self.done[self.i] = done
        if not done:
            self.X2[self.i] = x2
        self.i = (self.i + 1) % self.cap; self.n = min(self.n + 1, self.cap)

    def fit(self, passes=1, beta1=0.9, beta2=0.999, eps=1e-8):
        net = self.net
        if self.n < self.batch:
            return float("nan")
        losses = []
        for _ in range(passes):
            W1, b1, w2, b2 = net.W1.copy(), net.b1.copy(), net.w2.copy(), net.b2   # red congelada para los objetivos
            H2 = np.tanh(self.X2[:self.n] @ W1.T + b1)
            target = self.r[:self.n] + np.where(self.done[:self.n], 0.0, H2 @ w2 + b2)
            order = self.rng.permutation(self.n)
            for k in range(0, self.n, self.batch):
                idx = order[k:k + self.batch]
                X = self.X[idx]; y = target[idx]
                H = np.tanh(X @ net.W1.T + net.b1)
                v = H @ net.w2 + net.b2
                d = (v - y) / len(idx)
                losses.append(float(np.mean((v - y) ** 2)))
                gw2 = H.T @ d; gb2 = d.sum()
                dH = np.outer(d, net.w2) * (1.0 - H * H)
                gW1 = dH.T @ X; gb1 = dH.sum(axis=0)
                self.t += 1
                for j, (p, g) in enumerate(zip([net.W1, net.b1, net.w2], [gW1, gb1, gw2])):
                    self.m[j] = beta1 * self.m[j] + (1 - beta1) * g
                    self.v[j] = beta2 * self.v[j] + (1 - beta2) * g * g
                    mh = self.m[j] / (1 - beta1 ** self.t); vh = self.v[j] / (1 - beta2 ** self.t)
                    p -= self.lr * mh / (np.sqrt(vh) + eps)
                self.m[3] = beta1 * self.m[3] + (1 - beta1) * gb2
                self.v[3] = beta2 * self.v[3] + (1 - beta2) * gb2 * gb2
                net.b2 -= self.lr * (self.m[3] / (1 - beta1 ** self.t)) / (np.sqrt(self.v[3] / (1 - beta2 ** self.t)) + eps)
        return float(np.mean(losses))
