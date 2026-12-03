"""Exporta una red (.npz) a JSON para web/rl.js.

  python export_model.py weights/H_last.npz ../web/models/h.json --name "RL: TD(λ) base"
"""
import argparse, json, os
import numpy as np
from agent import ValueNet

ap = argparse.ArgumentParser()
ap.add_argument("weights"); ap.add_argument("out"); ap.add_argument("--name", default=None)
ap.add_argument("--decimals", type=int, default=5)
a = ap.parse_args()
net = ValueNet.load(a.weights)
r = lambda x: np.round(x, a.decimals).tolist()
model = dict(name=a.name or os.path.basename(a.weights), featset=int(net.featset), nh=int(net.W1.shape[0]), nf=int(net.W1.shape[1]),
             W1=r(net.W1), b1=r(net.b1), w2=r(net.w2), b2=round(float(net.b2), a.decimals))
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
with open(a.out, "w", encoding="utf-8") as f:
    json.dump(model, f, separators=(",", ":"))
print("%s → %s (%.0f KB)" % (a.weights, a.out, os.path.getsize(a.out) / 1024))
