// Agentes de aprendizaje por refuerzo en el navegador: los mismos rasgos y la misma red que rl/engine_c.cpp
// y rl/agent.py. Un modelo es {featset, nh, W1 (nh x nf), b1, w2, b2}. V(s) estima la diferencia final de
// puntos (del que mueve menos los del rival) en unidades de 10 puntos.
// Requiere las funciones del juego de index.html (toSearch, turnEnds, link, find, entry, OPEN...).

const RL = (() => {
  const STALL = typeof STALL_TURNS === "number" ? STALL_TURNS : 6;
  const SCALE = 10;

  // Rasgos de un estado de búsqueda `s` (el de toSearch) desde el punto de vista del que mueve.
  // extra: { sc: [míos, del rival], actLeft, usedInsert, noCap }
  function features(s, extra, featset) {
    const f = [];
    for (let k = 0; k < 16; k++) {
      const c = s.codes[k];
      for (let a = 0; a < 4; a++) f.push(OPEN[c][a] ? 1 : 0);
      for (let t = 0; t < 6; t++) f.push((c >> 2) === t ? 1 : 0);
    }
    link(s.codes);
    const root = new Int8Array(64), size = new Int8Array(64);
    for (let x = 0; x < 64; x++) root[x] = find(x);
    for (let x = 0; x < 64; x++) size[root[x]]++;
    const catsIn = new Int8Array(64), homesIn = new Int8Array(64), er = new Int8Array(16);
    for (let p = 0; p < 16; p++) { const e = entry(s.codes, p); er[p] = e >= 0 ? root[e] : -1; if (e < 0) continue; if (s.ring[p] === 1) catsIn[root[e]]++; else if (s.ring[p] === 2) homesIn[root[e]]++; }
    for (let p = 0; p < 16; p++) {
      const e = entry(s.codes, p);
      f.push(s.ring[p] === 1 ? 1 : 0, s.ring[p] === 2 ? 1 : 0, s.ring[p] === 1 ? s.pts[p] / 5 : 0, e >= 0 ? 1 : 0,
        e >= 0 ? size[root[e]] / 64 : 0, e >= 0 ? catsIn[root[e]] / 4 : 0, e >= 0 ? homesIn[root[e]] / 2 : 0);
    }
    for (let j = 0; j < 2; j++) for (let t = 0; t < 6; t++) f.push(j < s.b.front.length && s.b.front[j] === t ? 1 : 0);
    for (let t = 0; t < 6; t++) f.push(s.b.unk[t] / 20);
    f.push(s.b.known.length / 20);
    for (const v of [3, 4, 5]) { const i = s.cv.indexOf(v); f.push(i >= 0 ? s.cc[i] / 5 : 0); }
    f.push(s.cn / 13);
    f.push(extra.sc[0] / 60, extra.sc[1] / 60, Math.max(-1, Math.min(1, (extra.sc[0] - extra.sc[1]) / 30)));
    f.push(s.toWin / 15, extra.actLeft > 0 ? 1 : 0, extra.actLeft === 2 ? 1 : 0, extra.usedInsert ? 1 : 0, extra.noCap / STALL);
    if (featset >= 2) for (let p = 0; p < 16; p++) for (let q = p + 1; q < 16; q++) f.push(er[p] >= 0 && er[p] === er[q] ? 1 : 0);
    if (featset >= 3) for (const v of extra.style || [0, 0, 0, 0, 0, 0]) f.push(v);
    if (featset >= 4) {
      // Amenazas exactas a una acción: lo que captura el siguiente en mover (el rival al fin de turno; yo a mitad)
      const nxt = s.toWin > 0 ? oppBest(s, 1, true, false, 0) : 0;
      if (extra.actLeft > 0) f.push(0, nxt / 10); else f.push(nxt / 10, 0);
    }
    return f;
  }

  function value(model, f) {
    const { W1, b1, w2, b2, nh } = model;
    let z = b2;
    for (let j = 0; j < nh; j++) {
      const row = W1[j]; let a = b1[j];
      for (let i = 0; i < f.length; i++) if (f[i] !== 0) a += row[i] * f[i];
      z += w2[j] * Math.tanh(a);
    }
    return z;
  }

  // Estilo de juego de los dos jugadores en la partida, desde el punto de vista de `pl`:
  // [inserciones/acción, puntos/turno/10, bloqueos/turno] míos y del rival
  function styleOf(G, pl) {
    const one = p => [G.acts[p] ? G.ins[p] / G.acts[p] : 0, G.turns[p] ? G.ptsBy[p] / G.turns[p] / 10 : 0, G.turns[p] ? G.denies[p] / G.turns[p] : 0];
    return G.acts ? one(pl).concat(one(1 - pl)) : [0, 0, 0, 0, 0, 0];
  }

  // Valor de un estado final del turno (le toca al rival): recompensa del turno + V, o solo la recompensa si terminó
  function endValue(model, st, g, sc, noCap, style) {
    const scAfter = [sc[0] + g, sc[1]];
    if (st.toWin <= 0) return g / SCALE;
    return g / SCALE + value(model, features(st, { sc: scAfter, actLeft: 0, usedInsert: false, noCap, style }, model.featset));
  }

  // Elige la acción de la máquina con búsqueda de dos capas en la primera acción y de una en la segunda
  function chooseAction(model, G, drawn) {
    const s = toSearch(G), sc = [G.scores[G.player], G.scores[1 - G.player]], noCap = G.noCap || 0, style = styleOf(G, G.player);
    if (drawn >= 0) s.b = { front: [drawn >> 2].concat(s.b.front), unk: s.b.unk, known: s.b.known };
    if (G.action === 1 && drawn < 0) {
      const seqs = turnEnds(s, 2, !(G.mand && G.usedInsert), G.mand, false);
      const best = new Map();
      for (const e of seqs) {
        const v = endValue(model, e.st, e.g, sc, noCap, style);
        const cur = best.get(e.fkey);
        if (!cur || v > cur.v) best.set(e.fkey, { first: e.first, v });
      }
      return pickBest([...best.values()]).first;
    }
    // una acción: post-estados con una acción más para mí (si era la primera) o el turno del rival
    const out = [];
    const kids = (st, ci) => { const arr = []; for (let k = 0; k < 16; k++) for (const q of rotQs(st.codes[k])) { const s2 = clone(st); s2.codes[k] = rot(st.codes[k], q); const r = resolve(s2); s2.toWin -= r.cats; arr.push({ st: s2, g: r.pts, a: { type: "rotate", k, q } }); }
      if (ci) { const os = outcomes(st.b); if (os.length === 1) for (const q of distinctQs(os[0].t * 4)) for (let p = 0; p < 16; p++) { const s2 = clone(st); const ex = insert(s2.codes, p, rot(os[0].t * 4, q)); s2.b = { front: os[0].b.front, unk: os[0].b.unk, known: os[0].b.known.concat([ex >> 2]) }; const r = resolve(s2); s2.toWin -= r.cats; arr.push({ st: s2, g: r.pts, a: { type: "insert", p, q } }); } }
      return arr; };
    const left = 3 - G.action;
    for (const c of kids(s, drawn >= 0 || !(G.mand && G.usedInsert))) {
      if (drawn >= 0 && c.a.type !== "insert") continue;
      const scAfter = [sc[0] + c.g, sc[1]];
      let v;
      if (c.st.toWin <= 0) v = c.g / SCALE;
      else v = c.g / SCALE + value(model, features(c.st, { sc: scAfter, actLeft: left - 1, usedInsert: c.a.type === "insert" || G.usedInsert, noCap, style }, model.featset));
      out.push({ first: c.a, v });
    }
    return pickBest(out).first;
  }

  return { features, value, chooseAction, SCALE };
})();
