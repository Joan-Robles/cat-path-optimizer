"""Histogramas del reto final a partir de results/challenge_<tag>.csv: diferencia de puntos (agente menos
fuerza bruta) cuando empieza la fuerza bruta y cuando empieza el agente. Genera un SVG autocontenido.

  python histograms.py results/challenge_final.csv ../web/reto_final.svg
"""
import csv, sys, os
import numpy as np

src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else None
rows = list(csv.DictReader(open(src, newline="")))
d = np.array([float(r["diff"]) for r in rows]); st = np.array([r["starts"] for r in rows])
edges = np.arange(-45, 50, 5)
groups = [("Empieza la fuerza bruta", st == "bruta", "#993C1D"), ("Empieza el agente de RL", st == "rl", "#0F6E56")]
W, H, PAD = 680, 260, 40
parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Inter, system-ui, sans-serif" font-size="12">' % (W, H * 2 + 30, W, H * 2 + 30)]
for gi, (name, m, color) in enumerate(groups):
    x = d[m]; h, _ = np.histogram(x, bins=edges); top = max(1, h.max()); y0 = gi * (H + 15)
    se = x.std(ddof=1) / np.sqrt(len(x))
    parts.append('<text x="%d" y="%d" font-size="14" font-weight="600" fill="#1D2A23">%s: n = %d, gana %.1f %%, empata %.1f %%, dif media %+.2f ± %.2f</text>' % (
        PAD, y0 + 18, name, len(x), 100 * (x > 0).mean(), 100 * (x == 0).mean(), x.mean(), 1.96 * se))
    bw = (W - 2 * PAD) / len(h)
    for i, c in enumerate(h):
        bh = (H - 70) * c / top
        parts.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="%s"/>' % (PAD + i * bw + 1, y0 + H - 40 - bh, bw - 2, bh, color, "0.9" if edges[i] >= 0 else "0.45"))
        if c: parts.append('<text x="%.1f" y="%.1f" text-anchor="middle" fill="#5B6A61" font-size="10">%d</text>' % (PAD + i * bw + bw / 2, y0 + H - 44 - bh, c))
    parts.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#B4B2A9"/>' % (PAD, y0 + H - 40, W - PAD, y0 + H - 40))
    for i in range(0, len(edges), 2):
        parts.append('<text x="%.1f" y="%d" text-anchor="middle" fill="#5B6A61">%+d</text>' % (PAD + i * bw, y0 + H - 24, edges[i]))
    zero = PAD + (0 - edges[0]) / 5 * bw
    parts.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#1D2A23" stroke-dasharray="3 3"/>' % (zero, y0 + 28, zero, y0 + H - 40))
    parts.append('<text x="%d" y="%d" text-anchor="middle" fill="#5B6A61">diferencia de puntos: agente menos fuerza bruta (barras claras: pierde; oscuras: gana)</text>' % (W / 2, y0 + H - 8))
parts.append('</svg>')
svg = "\n".join(parts)
if out:
    open(out, "w", encoding="utf-8").write(svg); print("SVG:", out)
for name, m, _ in groups:
    x = d[m]; print("%-26s n=%6d gana %.3f empata %.3f pierde %.3f dif %+.2f ± %.2f" % (name, len(x), (x > 0).mean(), (x == 0).mean(), (x < 0).mean(), x.mean(), 1.96 * x.std(ddof=1) / np.sqrt(len(x))))
