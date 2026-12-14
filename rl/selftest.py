"""Verificaciones del motor en C++ contra posiciones conocidas de la web y de las pruebas de R."""
import time, numpy as np
from env import Game, lib, LEVEL_ACCION, LEVEL_TURNO, LEVEL_RIVAL, describe_action

L = lib(); NF = L.fe_nf(); print("NF =", NF)

# 1) Posición #cadena: girar (4,3) a la derecha y luego insertar la cruz por la derecha de la fila 1 → 4 gatos, 15 puntos
g = Game(seed=1)
g.set_position(codes=[4, 0, 3, 4, 9, 3, 4, 20, 16, 1, 8, 3, 3, 13, 3, 5],
               ring=[0, 1, 0, 0, 0, 0, 2, 1, 0, 0, 2, 0, 0, 0, 0, 0],
               pts=[0, 3, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0],
               deck=[20, 0, 8, 0, 8, 12, 16, 12, 12, 16, 0, 10, 5, 5, 6, 16, 1, 4, 4, 1], n_unknown=10,
               cat_deck=[3, 5, 3, 4, 4, 4, 3, 5, 4, 4, 3, 5, 3, 5, 5], cat_idx=10,
               scores=(16, 16), cats=(4, 4), player=0, action=1, turn=4)
legal = g.legal(); assert 14 * 4 + 1 in legal and 96 in legal, legal
p1, c1 = g.apply(14 * 4 + 1); p2, c2 = g.apply(96)
info = g.info()
print("cadena: acción 1 →", (p1, c1), "| acción 2 →", (p2, c2), "| puntajes", info["scores"], "| gatos", info["cats"], "| jugador", info["player"], "turno", info["turn"])
assert (p1, c1) == (0, 0) and (p2, c2) == (15, 4) and info["scores"] == (31, 16) and info["player"] == 1 and info["turn"] == 4

# 2) Posición adaptativa (test_fast.R): valor de girar (3,1) = 7 sin adaptar y 7,5 adaptado (W_REACH = 0)
g = Game(seed=1)
g.set_position(codes=[4, 1, 5, 20, 4, 16, 16, 4, 5, 16, 16, 5, 3, 16, 16, 4],
               ring=[2, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0],
               pts=[0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0],
               deck=[16] * 20, n_unknown=20, cat_deck=[4] * 13 + [5, 3], cat_idx=13,
               scores=(0, 0), cats=(6, 5), player=0, action=1, turn=1)
L.fe_set_w_reach(0.0)
L.fe_set_adaptive(0); v0 = g.debug_rot_value(8, 1, 2, False)
L.fe_set_adaptive(1); v1 = g.debug_rot_value(8, 1, 2, False)
L.fe_set_w_reach(0.001)
print("adaptativo: sin adaptar %.3f, adaptado %.3f" % (v0, v1)); assert abs(v0 - 7) < 1e-9 and abs(v1 - 7.5) < 1e-9

# 3) Post-estados: coinciden con las acciones legales y los rasgos están en [0, 1]
g = Game(seed=7)
ids, rews, F = g.afterstates(); legal = g.legal()
assert list(ids) == legal, (ids, legal)
assert F.min() >= -1 - 1e-6 and F.max() <= 1 + 1e-6 and F.shape == (len(legal), NF)
x = g.features(0); print("post-estados:", len(ids), "| rasgos no nulos del estado inicial:", int((x != 0).sum()))
# la recompensa esperada de un giro sin gato nuevo coincide con la real
for i, a in enumerate(ids):
    if a < 64:
        h = g.clone(); p, c = h.apply(int(a))
        if c == 0: assert p == rews[i] == 0
# 4) Partidas optimizador contra optimizador: terminan, reparten 60 puntos, conservan las 36 cartas; tiempos
for lv, name in [(LEVEL_ACCION, "accion"), (LEVEL_TURNO, "turno"), (LEVEL_RIVAL, "rival K=60")]:
    t0 = time.time(); times = []; res = []
    for seed in range(3 if lv == LEVEL_RIVAL else 5):
        g = Game(seed=100 + seed, first=seed % 2)
        while not g.over:
            t = time.time(); a = g.opt_action(lv, 60); times.append(time.time() - t)
            g.apply(a)
        info = g.info(); b = g.board()
        # la partida termina con los 15 gatos o por 6 turnos seguidos sin capturas (con los puntos que haya)
        stalled = info["no_cap_turns"] >= 6
        assert len(b["deck"]) + 16 == 36 and (info["cats_left"] == 0 or stalled)
        # los puntos repartidos son 60 menos los gatos que siguen en el anillo o por salir
        pendientes = sum(b["pts"][p] for p in range(16) if b["ring"][p] == 1) + sum(b["cat_deck"][info["cat_idx"]:])
        assert abs(sum(info["scores"]) + pendientes - 60) < 1e-9
        res.append((info["turn"], info["scores"], "sin capturas" if stalled else "completa"))
    print("%-10s partidas %s | ms por decisión: mediana %.1f, máx %.1f | %.1f s en total" % (name, res, 1000 * np.median(times), 1000 * np.max(times), time.time() - t0))
print("OK")
