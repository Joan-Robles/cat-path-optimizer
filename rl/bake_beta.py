"""Fija el factor beta dentro de la red: V' = beta * V (escala w2 y b2). Así la liga, el reto y la web usan la
misma red sin parámetros extra.

  python bake_beta.py weights/mc_fs4.npz 0.5 weights/mc_fs4_b05.npz
"""
import sys
import numpy as np
from agent import ValueNet

src, beta, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
net = ValueNet.load(src)
net.w2 = net.w2 * beta
net.b2 = net.b2 * beta
net.save(out)
print("%s × %.2f → %s" % (src, beta, out))
