"""Resumen de las curvas de aprendizaje en results/*.csv: última fila y mejor evaluación de cada corrida."""
import csv, glob, os, sys
rows = []
for path in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "*.csv"))):
    tag = os.path.basename(path)[:-4]
    if tag.startswith("smoke"): continue
    with open(path, newline="") as f:
        data = list(csv.DictReader(f))
    if not data: continue
    best = max(data, key=lambda r: float(r["eval_diff"]))
    last = data[-1]
    rows.append((tag, int(last["games"]), int(float(last["secs"])), float(last["eval_win"]), float(last["eval_diff"]), float(last["eval_se"]),
                 int(best["games"]), float(best["eval_win"]), float(best["eval_diff"])))
print("%-18s %7s %6s | %-28s | %-28s" % ("corrida", "juegos", "seg", "última eval: gana / dif ± ee", "mejor eval: juegos, gana, dif"))
for r in rows:
    print("%-18s %7d %6d | %.2f / %+6.2f ± %.2f          | %6d  %.2f  %+6.2f" % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]))
