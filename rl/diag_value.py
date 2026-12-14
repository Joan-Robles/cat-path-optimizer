"""Diagnóstico de la función de valor: ¿V predice lo que pasa después?

Juega partidas greedy (agente contra el optimizador) y, para cada post-estado del agente, guarda V(x)
y el retorno realizado G = (diferencia final de puntos − diferencia en ese momento) / SCALE, que es lo
que V debe estimar. Reporta correlación y error cuadrático de V, del predictor nulo (0) y del promedio.
"""
import os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from env import Game, set_featset
from agent import ValueNet, SCALE
from eval import agent_move

path = sys.argv[1]; n_games = int(sys.argv[2]) if len(sys.argv) > 2 else 300
net = ValueNet.load(path); set_featset(net.featset)
V, G, END = [], [], []
for g in range(n_games):
    me = g % 2; game = Game(seed=50_000 + g, first=0)
    recs = []   # (V(x), diff en ese momento, es fin de turno)
    while not game.over:
        if game.player == me:
            a = agent_move(net, game, 2); game.apply(a)
            x = game.features(me); s = game.scores(); info = game.info()
            if not game.over:
                recs.append((net.forward(x)[0], s[me] - s[1 - me], info["player"] != me))
        else:
            game.apply(game.opt_action(1))
    s = game.scores(); final = s[me] - s[1 - me]
    for v, d, end in recs:
        V.append(v); G.append((final - d) / SCALE); END.append(end)
V = np.array(V); G = np.array(G); END = np.array(END)
def report(mask, name):
    v, gg = V[mask], G[mask]
    mse = lambda pred: np.mean((pred - gg) ** 2)
    print("%-26s n=%5d | corr(V, G) %.3f | ECM: V %.3f, nulo %.3f, promedio %.3f | media G %+.3f, desv %.3f | media V %+.3f, desv %.3f" % (
        name, len(gg), np.corrcoef(v, gg)[0, 1], mse(v), mse(0 * gg), mse(gg.mean()), gg.mean(), gg.std(), v.mean(), v.std()))
report(np.ones(len(V), bool), "todos los post-estados")
report(END, "fin de turno (los de la búsqueda)")
report(~END, "a mitad de turno")
