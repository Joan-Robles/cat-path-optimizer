// Motor de "No sin mi gato" y optimizador de turnos con API en C, para usarlo desde Python (ctypes).
// Reglas de la web: mazo real de 36 cartas, 15 gatos (5 de 5, 5 de 4 y 5 de 3 puntos), dos inserciones
// permitidas por turno, giros de 90°, las dos primeras cartas del mazo a la vista y curvas de las
// esquinas mirando hacia adentro. Es una traducción del motor de web/index.html.
//
// Convenciones (las mismas de la web):
//  - Código de carta 0..23 = tipo * 4 + rotación (cuartos de vuelta en sentido horario).
//    Tipos: 0 curva, 1 recta, 2 te, 3 doble curva, 4 puente, 5 cruz. Lados: 0 N, 1 E, 2 S, 3 O.
//  - Celda k = fila * 4 + columna (0-based). Nodo = k * 4 + lado.
//  - Anillo 0..15 en sentido horario: 0-3 izquierda (filas 4..1), 4-7 arriba, 8-11 derecha, 12-15 abajo.
//    Contenido: 0 vacío, 1 gato, 2 hogar.
//  - Acción: id < 64 → girar la celda id / 4 con q = id % 4 (q en {1, 3});
//            id >= 64 → insertar la carta de arriba del mazo por la posición (id - 64) / 4 con
//            orientación q = (id - 64) % 4 (código tipo * 4 + q).
//
// Compilar: g++ -O2 -shared -static -o engine.dll engine_c.cpp

#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <random>

#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

// ---------------------------------------------------------------- tablas de cartas
static const int BASE[6][4][4] = {
  {{1,1,0,0},{1,1,0,0},{0,0,1,0},{0,0,0,1}},
  {{1,0,1,0},{0,1,0,0},{1,0,1,0},{0,0,0,1}},
  {{1,1,1,0},{1,1,1,0},{1,1,1,0},{0,0,0,1}},
  {{1,1,0,0},{1,1,0,0},{0,0,1,1},{0,0,1,1}},
  {{1,0,1,0},{0,1,0,1},{1,0,1,0},{0,1,0,1}},
  {{1,1,1,1},{1,1,1,1},{1,1,1,1},{1,1,1,1}}
};
static const int DECK_COUNTS[6] = {12, 9, 5, 4, 4, 2};
static const int N_CATS = 15;
static const double CAT_POINTS[N_CATS] = {5,5,5,5,5,4,4,4,4,4,3,3,3,3,3};
static const int VISIBLE = 2;
static const int MAX_TURNS = 40;  // tope de turnos por jugador: la partida termina con el marcador que haya
static const int STALL_TURNS = 6; // turnos seguidos (3 de cada jugador) sin ganar gatos: termina la partida
static double W_REACH = 0.001;
static int ADAPTIVE = 1;

static int CONN[24][4][4];
static bool OPEN[24][4];
static int CANON[24];
static int LAB[24][4];          // lado más bajo unido a cada lado dentro de la carta
static int NDQ[24], DQ[24][4];  // orientaciones distintas (q) de cada código
static int NRQ[24], RQ[24][2];  // giros de 90° que cambian la carta
static int ENTRY_K[16], ENTRY_S[16];
static int INITED = 0;

static inline int rot(int c, int q) { return (c & ~3) | (((c & 3) + q) & 3); }

static void init_tables() {
  if (INITED) return;
  for (int t = 0; t < 6; t++) for (int r = 0; r < 4; r++) {
    int c = t * 4 + r;
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) CONN[c][a][b] = BASE[t][(a - r + 4) % 4][(b - r + 4) % 4];
    for (int a = 0; a < 4; a++) { OPEN[c][a] = false; for (int b = 0; b < 4; b++) if (b != a && CONN[c][a][b]) OPEN[c][a] = true; }
  }
  for (int t = 0; t < 6; t++) for (int r = 0; r < 4; r++) {
    int c = t * 4 + r; CANON[c] = c;
    for (int r2 = 0; r2 < r; r2++) {
      int c2 = t * 4 + r2; bool same = true;
      for (int a = 0; a < 4 && same; a++) for (int b = 0; b < 4; b++) if (CONN[c][a][b] != CONN[c2][a][b]) { same = false; break; }
      if (same) { CANON[c] = CANON[c2]; break; }
    }
  }
  for (int c = 0; c < 24; c++) {
    for (int a = 0; a < 4; a++) { LAB[c][a] = a; for (int b = 0; b < a; b++) if (CONN[c][b][a]) { LAB[c][a] = b; break; } }
    NDQ[c] = 0;
    for (int q = 0; q < 4; q++) { int k = CANON[rot(c, q)]; bool dup = false; for (int i = 0; i < NDQ[c]; i++) if (CANON[rot(c, DQ[c][i])] == k) dup = true; if (!dup) DQ[c][NDQ[c]++] = q; }
    NRQ[c] = 0;
    for (int q : {1, 3}) { int k = CANON[rot(c, q)]; if (k == CANON[c]) continue; bool dup = false; for (int i = 0; i < NRQ[c]; i++) if (CANON[rot(c, RQ[c][i])] == k) dup = true; if (!dup) RQ[c][NRQ[c]++] = q; }
  }
  for (int p = 0; p < 16; p++) {
    int g = p >> 2, k = p & 3, i, j, s;
    if (g == 0) { i = 3 - k; j = 0; s = 3; } else if (g == 1) { i = 0; j = k; s = 0; } else if (g == 2) { i = k; j = 3; s = 1; } else { i = 3; j = 3 - k; s = 2; }
    ENTRY_K[p] = i * 4 + j; ENTRY_S[p] = s;
  }
  INITED = 1;
}

// ---------------------------------------------------------------- conectividad
static int PAR[64];
static inline int ufind(int x) { while (PAR[x] != x) { PAR[x] = PAR[PAR[x]]; x = PAR[x]; } return x; }
static inline void unite(int a, int b) { a = ufind(a); b = ufind(b); if (a != b) PAR[a] = b; }
static void link_board(const int *codes) {
  for (int i = 0; i < 64; i++) PAR[i] = i;
  for (int k = 0; k < 16; k++) { const int *l = LAB[codes[k]]; int n = k * 4; for (int a = 1; a < 4; a++) if (l[a] != a) unite(n + a, n + l[a]); }
  for (int i = 0; i < 4; i++) for (int j = 0; j < 3; j++) { int k = i * 4 + j; if (OPEN[codes[k]][1] && OPEN[codes[k + 1]][3]) unite(k * 4 + 1, (k + 1) * 4 + 3); }
  for (int i = 0; i < 3; i++) for (int j = 0; j < 4; j++) { int k = i * 4 + j; if (OPEN[codes[k]][2] && OPEN[codes[k + 4]][0]) unite(k * 4 + 2, (k + 4) * 4); }
}
static inline int entry(const int *codes, int p) { int k = ENTRY_K[p], s = ENTRY_S[p]; return OPEN[codes[k]][s] ? k * 4 + s : -1; }
static int next_free(const int *ring, int from) { int p = from; for (int s = 0; s < 16; s++) { p = (p + 1) & 15; if (ring[p] == 0) return p; } return -1; }
static int insert_card(int *codes, int p, int code) {
  int g = p >> 2, k = p & 3, ex;
  if (g == 0) { int i = 3 - k; ex = codes[i * 4 + 3]; for (int j = 3; j > 0; j--) codes[i * 4 + j] = codes[i * 4 + j - 1]; codes[i * 4] = code; }
  else if (g == 1) { int j = k; ex = codes[12 + j]; for (int i = 3; i > 0; i--) codes[i * 4 + j] = codes[(i - 1) * 4 + j]; codes[j] = code; }
  else if (g == 2) { int i = k; ex = codes[i * 4]; for (int j = 0; j < 3; j++) codes[i * 4 + j] = codes[i * 4 + j + 1]; codes[i * 4 + 3] = code; }
  else { int j = 3 - k; ex = codes[j]; for (int i = 0; i < 3; i++) codes[i * 4 + j] = codes[(i + 1) * 4 + j]; codes[12 + j] = code; }
  return ex;
}

// Posiciones capturadas en las jugadas exploradas desde que se puso en 0
static unsigned CAPMASK = 0;

// Un paso de captura sobre arreglos genéricos. drawCat(nc) da el valor del gato nuevo o < 0 si no quedan.
template <class F>
static bool resolve_step(int *codes, int *ring, double *pts, F drawCat, int &cats, double &points, unsigned &born,
                         int *moves = nullptr, int *nmoves = nullptr) {
  link_board(codes);
  int pc[16], ph[16], n = 0;
  for (int c = 0; c < 16; c++) {
    if (ring[c] != 1) continue;
    int e = entry(codes, c); if (e < 0) continue;
    int re = ufind(e);
    for (int h = 0; h < 16; h++) {
      if (ring[h] != 2) continue;
      int eh = entry(codes, h);
      if (eh >= 0 && ufind(eh) == re) { pc[n] = c; ph[n] = h; n++; break; }
    }
  }
  if (n == 0) return false;
  for (int r = 0; r < n; r++) { cats++; points += pts[pc[r]]; CAPMASK |= 1u << pc[r]; ring[pc[r]] = 0; pts[pc[r]] = 0; }
  int hn[16]; for (int r = 0; r < n; r++) hn[r] = ph[r];
  for (int r = 0; r < n; r++) {
    int h = hn[r];
    ring[h] = 0;
    int nh = next_free(ring, h);
    ring[nh] = 2;
    if (moves) { moves[(*nmoves) * 2] = h; moves[(*nmoves) * 2 + 1] = nh; (*nmoves)++; }
    for (int i = 0; i < n; i++) if (hn[i] == h) hn[i] = nh;
    double v = drawCat();
    if (v >= 0) { int nc = next_free(ring, pc[r]); ring[nc] = 1; pts[nc] = v; born |= 1u << nc; }
  }
  return true;
}

// ---------------------------------------------------------------- estado de búsqueda (información pública)
struct Belief { int front[2]; int nf; int unk[6]; std::vector<int8_t> known; };

struct S {
  int codes[16]; int ring[16]; double pts[16];
  int nrem;          // gatos que faltan por salir
  int catIdx;        // gatos nuevos ya entrados en la búsqueda
  double mean0;      // promedio de los gatos por salir
  double cv[3]; int cc[3]; int ncv; int cn; double cs; bool hasMo; double mo;
  int toWin;
  Belief b;
  // Para rasgos y recompensas: puntajes [yo, rival], gatos ganados, acciones que le quedan al que mueve
  double sc[2]; int catsWon[2]; int me; int actLeft; bool usedInsert;
  int noCap;  // turnos seguidos sin capturas al empezar el turno en curso
  double style[6];  // [yo: inserciones/acción, puntos/turno/10, bloqueos/turno] y lo mismo del rival
};

struct Res { int cats; double pts; unsigned born; };

static Res resolve_s(S &s) {
  Res r{0, 0, 0};
  auto draw = [&]() -> double { if (s.catIdx >= s.nrem) return -1; double v = s.hasMo ? s.mo : s.mean0; s.catIdx++; return v; };
  while (resolve_step(s.codes, s.ring, s.pts, draw, r.cats, r.pts, r.born)) {}
  s.toWin -= r.cats;
  return r;
}

static double reach_s(const S &s) {
  link_board(s.codes);
  int root[64], size[64]; for (int i = 0; i < 64; i++) { root[i] = ufind(i); size[i] = 0; }
  for (int i = 0; i < 64; i++) size[root[i]]++;
  double total = 0;
  for (int c = 0; c < 16; c++) if (s.ring[c] == 1) { int e = entry(s.codes, c); if (e >= 0) total += size[root[e]]; }
  return total;
}

struct Outcome { int t; double p; Belief b; };
static std::vector<Outcome> outcomes(const Belief &b) {
  std::vector<Outcome> out;
  if (b.nf > 0) { Belief b2 = b; b2.front[0] = b2.front[1]; b2.nf--; out.push_back({b.front[0], 1.0, b2}); return out; }
  int U = 0; for (int t = 0; t < 6; t++) U += b.unk[t];
  if (U > 0) { for (int t = 0; t < 6; t++) if (b.unk[t]) { Belief b2 = b; b2.unk[t]--; out.push_back({t, (double) b.unk[t] / U, b2}); } return out; }
  if (!b.known.empty()) { Belief b2 = b; b2.known.erase(b2.known.begin()); out.push_back({b.known[0], 1.0, b2}); }
  return out;
}

static int distinct_vals(const S &s) { int n = 0; for (int i = 0; i < s.ncv; i++) if (s.cc[i] > 0) n++; return n; }

// Lo más que se puede ganar con una sola acción desde s (giros, e inserción de la carta visible de arriba)
static double best_one_s(const S &s, bool canIns) {
  double best = 0;
  for (int k = 0; k < 16; k++) for (int i = 0; i < NRQ[s.codes[k]]; i++) { S s2 = s; s2.codes[k] = rot(s.codes[k], RQ[s.codes[k]][i]); Res r = resolve_s(s2); if (r.pts > best) best = r.pts; }
  if (canIns && s.b.nf > 0) {
    int t = s.b.front[0];
    for (int i = 0; i < NDQ[t * 4]; i++) for (int p = 0; p < 16; p++) { S s2 = s; insert_card(s2.codes, p, rot(t * 4, DQ[t * 4][i])); Res r = resolve_s(s2); if (r.pts > best) best = r.pts; }
  }
  return best;
}

static double V(const S &s, int left, bool canIns, bool mand);

// Estados en que los gatos nuevos `rel` toman cada valor posible, sin reemplazo, con su probabilidad
static void assign_values(const S &s, unsigned rel, std::vector<std::pair<S, double>> &out, double pacc) {
  if (!rel) { out.push_back({s, pacc}); return; }
  int nc = 0; while (!((rel >> nc) & 1u)) nc++;
  unsigned rest = rel & (rel - 1);
  for (int i = 0; i < s.ncv; i++) {
    if (!s.cc[i]) continue;
    double p = (double) s.cc[i] / s.cn;
    S s2 = s; s2.pts[nc] = s.cv[i]; s2.cc[i]--; s2.cn--; s2.cs -= s.cv[i]; s2.hasMo = true; s2.mo = s2.cn > 0 ? s2.cs / s2.cn : 0;
    assign_values(s2, rest, out, pacc * p);
  }
}

// Valor de seguir el turno después de una acción que hizo entrar los gatos `born` (E[max] si se pueden ganar)
static double cont(const S &s, int left, bool canIns, bool mand, unsigned born) {
  if (!ADAPTIVE || left == 0 || s.toWin <= 0 || !born || distinct_vals(s) <= 1) return V(s, left, canIns, mand);
  unsigned saved = CAPMASK; CAPMASK = 0;
  double vMean = V(s, left, canIns, mand);
  unsigned rel = born & CAPMASK; CAPMASK |= saved;
  if (!rel) return vMean;
  std::vector<std::pair<S, double>> br; assign_values(s, rel, br, 1.0);
  double ev = 0; for (auto &x : br) ev += x.second * V(x.first, left, canIns, mand);
  return ev;
}

struct Cand { int id; double v; };

static void rot_values(const S &s, int left, bool canIns, bool mand, std::vector<Cand> &out) {
  for (int k = 0; k < 16; k++) for (int i = 0; i < NRQ[s.codes[k]]; i++) {
    int q = RQ[s.codes[k]][i];
    S s2 = s; s2.codes[k] = rot(s.codes[k], q);
    Res r = resolve_s(s2);
    out.push_back({k * 4 + q, r.pts + cont(s2, left - 1, canIns, mand, r.born)});
  }
}
static void ins_values(const S &s, int code, int left, bool canAfter, const Belief &b, bool mand, std::vector<Cand> &out) {
  for (int i = 0; i < NDQ[code]; i++) { int q = DQ[code][i];
    for (int p = 0; p < 16; p++) {
      S s2 = s;
      int ex = insert_card(s2.codes, p, rot(code, q));
      s2.b = b; s2.b.known.push_back((int8_t) (ex >> 2));
      Res r = resolve_s(s2);
      out.push_back({64 + p * 4 + q, r.pts + cont(s2, left - 1, canAfter, mand, r.born)});
    }
  }
}
static double ins_ev(const S &s, int left, bool canAfter, bool mand) {
  double ev = 0;
  for (auto &o : outcomes(s.b)) {
    std::vector<Cand> c; ins_values(s, o.t * 4, left, canAfter, o.b, mand, c);
    double m = -1e18; for (auto &x : c) m = std::max(m, x.v);
    ev += o.p * m;
  }
  return ev;
}
static double V(const S &s, int left, bool canIns, bool mand) {
  if (s.toWin <= 0) return 0;
  if (left == 0) return W_REACH * reach_s(s);
  std::vector<Cand> c; rot_values(s, left, canIns, mand, c);
  double best = -1e18; for (auto &x : c) best = std::max(best, x.v);
  if (canIns) best = std::max(best, ins_ev(s, left, !mand, mand));
  return best;
}

// ---------------------------------------------------------------- partida real
struct Game {
  int codes[16]; int ring[16]; double pts[16];
  double catDeck[N_CATS]; int catIdx;
  std::vector<int> deck; int nUnknown;
  double scores[2]; int cats[2];
  int player, first, turn, action; bool usedInsert; bool over; bool mand;
  int noCapTurns;     // turnos seguidos terminados sin capturas
  bool turnCaptured;  // en el turno en curso ya se ganó algún gato
  // Estilo de juego en la partida: acciones, inserciones, puntos ganados, turnos jugados y turnos tras los
  // cuales el otro quedó sin captura posible en una acción (bloqueos), por jugador
  int acts[2], ins[2], turns[2], denies[2]; double ptsBy[2];
  std::mt19937_64 rng;
};

static int rnd(Game &g, int n) { return (int) (g.rng() % (uint64_t) n); }

static bool game_has_pairs(Game &g) {
  link_board(g.codes);
  for (int c = 0; c < 16; c++) {
    if (g.ring[c] != 1) continue;
    int e = entry(g.codes, c); if (e < 0) continue; int re = ufind(e);
    for (int h = 0; h < 16; h++) if (g.ring[h] == 2) { int eh = entry(g.codes, h); if (eh >= 0 && ufind(eh) == re) return true; }
  }
  return false;
}

static void new_deal(Game &g) {
  for (;;) {
    std::vector<int> deck;
    for (int t = 0; t < 6; t++) for (int n = 0; n < DECK_COUNTS[t]; n++) deck.push_back(t * 4);
    for (int i = (int) deck.size() - 1; i > 0; i--) { int j = rnd(g, i + 1); std::swap(deck[i], deck[j]); }
    // dos curvas para las esquinas
    for (int rep = 0; rep < 2; rep++) { auto it = std::find(deck.begin(), deck.end(), 0); deck.erase(it); }
    g.codes[3] = rot(0, 2); g.codes[12] = 0;
    for (int k = 0; k < 16; k++) if (k != 3 && k != 12) { int c = deck.front(); deck.erase(deck.begin()); g.codes[k] = rot(c, DQ[c][rnd(g, NDQ[c])]); }
    for (int i = 0; i < N_CATS; i++) g.catDeck[i] = CAT_POINTS[i];
    for (int i = N_CATS - 1; i > 0; i--) { int j = rnd(g, i + 1); std::swap(g.catDeck[i], g.catDeck[j]); }
    for (int p = 0; p < 16; p++) { g.ring[p] = 0; g.pts[p] = 0; }
    g.ring[0] = g.ring[8] = 2; g.ring[4] = g.ring[12] = 1; g.pts[4] = g.catDeck[0]; g.pts[12] = g.catDeck[1];
    g.catIdx = 2; g.deck = deck; g.nUnknown = (int) deck.size();
    g.scores[0] = g.scores[1] = 0; g.cats[0] = g.cats[1] = 0;
    g.player = g.first; g.turn = 1; g.action = 1; g.usedInsert = false; g.over = false;
    g.noCapTurns = 0; g.turnCaptured = false;
    for (int p = 0; p < 2; p++) { g.acts[p] = g.ins[p] = g.turns[p] = g.denies[p] = 0; g.ptsBy[p] = 0; }
    if (!game_has_pairs(g)) return;
  }
}

static S to_search(const Game &g) {
  S s;
  for (int k = 0; k < 16; k++) { s.codes[k] = g.codes[k]; s.ring[k] = g.ring[k]; s.pts[k] = g.pts[k]; }
  s.nrem = N_CATS - g.catIdx; s.catIdx = 0;
  double sum = 0; for (int i = g.catIdx; i < N_CATS; i++) sum += g.catDeck[i];
  s.mean0 = s.nrem ? sum / s.nrem : 0;
  // valores distintos de los gatos por salir y cuántos de cada uno
  s.ncv = 0;
  for (int i = g.catIdx; i < N_CATS; i++) { double v = g.catDeck[i]; int j = 0; for (; j < s.ncv; j++) if (s.cv[j] == v) break; if (j == s.ncv) { s.cv[s.ncv] = v; s.cc[s.ncv] = 0; s.ncv++; } }
  // ordenados (los valores posibles son a lo sumo 3)
  for (int a = 0; a < s.ncv; a++) for (int b2 = a + 1; b2 < s.ncv; b2++) if (s.cv[b2] < s.cv[a]) std::swap(s.cv[a], s.cv[b2]);
  for (int i = g.catIdx; i < N_CATS; i++) for (int j = 0; j < s.ncv; j++) if (s.cv[j] == g.catDeck[i]) s.cc[j]++;
  s.cn = s.nrem; s.cs = sum; s.hasMo = false; s.mo = 0;
  s.toWin = N_CATS - g.cats[0] - g.cats[1];
  int vis = std::min(VISIBLE, (int) g.deck.size()), cut = std::max(vis, g.nUnknown);
  s.b.nf = vis; for (int i = 0; i < vis; i++) s.b.front[i] = g.deck[i] >> 2; if (vis < 2) s.b.front[vis] = 0;
  for (int t = 0; t < 6; t++) s.b.unk[t] = 0;
  for (int i = vis; i < cut; i++) s.b.unk[g.deck[i] >> 2]++;
  s.b.known.clear(); for (int i = cut; i < (int) g.deck.size(); i++) s.b.known.push_back((int8_t) (g.deck[i] >> 2));
  s.sc[0] = g.scores[g.player]; s.sc[1] = g.scores[1 - g.player];
  s.catsWon[0] = g.cats[g.player]; s.catsWon[1] = g.cats[1 - g.player];
  s.me = g.player; s.actLeft = 3 - g.action; s.usedInsert = g.usedInsert; s.noCap = g.noCapTurns;
  for (int j = 0; j < 2; j++) {
    int p = j == 0 ? g.player : 1 - g.player;
    s.style[3 * j] = g.acts[p] ? (double) g.ins[p] / g.acts[p] : 0;
    s.style[3 * j + 1] = g.turns[p] ? g.ptsBy[p] / g.turns[p] / 10.0 : 0;
    s.style[3 * j + 2] = g.turns[p] ? (double) g.denies[p] / g.turns[p] : 0;
  }
  return s;
}

static int pick_best(Game &g, const std::vector<Cand> &c) {
  double m = -1e18; for (auto &x : c) m = std::max(m, x.v);
  std::vector<int> ties; for (auto &x : c) if (x.v >= m - 1e-9) ties.push_back(x.id);
  return ties[rnd(g, (int) ties.size())];
}

// Nivel "turno": expectimax sobre las acciones que quedan (left = 1 → una acción a la vez)
static int opt_turn(Game &g, int left) {
  S s = to_search(g);
  bool mand = g.mand, canIns = !(mand && g.usedInsert) && !g.deck.empty();
  std::vector<Cand> rv; rot_values(s, left, canIns, mand, rv);
  int best = rv.empty() ? -1 : pick_best(g, rv);
  double bv = -1e18; for (auto &x : rv) bv = std::max(bv, x.v);
  if (canIns && ins_ev(s, left, !mand, mand) > bv + 1e-9) {
    auto os = outcomes(s.b);
    std::vector<Cand> iv; ins_values(s, os[0].t * 4, left, !mand, os[0].b, mand, iv);
    return pick_best(g, iv);
  }
  return best;
}

// ---------------------------------------------------------------- nivel "rival"
static std::string end_key(const S &s) {
  std::string k; k.reserve(120);
  for (int i = 0; i < 16; i++) { k += (char) ('A' + CANON[s.codes[i]]); k += (char) ('0' + s.ring[i]); k += (char) ('0' + (int) s.pts[i]); k += (char) ('a' + (int) ((s.pts[i] - (int) s.pts[i]) * 20)); }
  k += (char) ('0' + s.toWin); k += '|';
  for (int i = 0; i < s.b.nf; i++) k += (char) ('0' + s.b.front[i]);
  k += '/'; for (auto c : s.b.known) k += (char) ('0' + c);
  return k;
}

static double opp_best(const S &s, int left, bool canIns, bool mand, int chance) {
  if (s.toWin <= 0 || left == 0) return 0;
  double best = 0;
  for (int k = 0; k < 16; k++) for (int i = 0; i < NRQ[s.codes[k]]; i++) {
    S s2 = s; s2.codes[k] = rot(s.codes[k], RQ[s.codes[k]][i]);
    Res r = resolve_s(s2);
    best = std::max(best, r.pts + opp_best(s2, left - 1, canIns, mand, chance));
  }
  if (!canIns) return best;
  auto os = outcomes(s.b);
  bool known = os.size() == 1 && s.b.nf > 0;
  if (!known && chance <= 0) return best;
  double ev = 0;
  for (auto &o : os) {
    double bi = 0;
    for (int i = 0; i < NDQ[o.t * 4]; i++) { int q = DQ[o.t * 4][i];
      for (int p = 0; p < 16; p++) {
        S s2 = s; int ex = insert_card(s2.codes, p, rot(o.t * 4, q));
        s2.b = o.b; s2.b.known.push_back((int8_t) (ex >> 2));
        Res r = resolve_s(s2);
        bi = std::max(bi, r.pts + opp_best(s2, left - 1, canIns && !mand, mand, known ? chance : chance - 1));
      }
    }
    ev += o.p * bi;
  }
  return std::max(best, ev);
}

struct Seq { int first; int bid; double p; S st; double g; int rec; };
struct Child { S st; Res r; bool ci; int a; };

static void children(const S &st, bool ci, bool mand, std::vector<Child> &out) {
  for (int k = 0; k < 16; k++) for (int i = 0; i < NRQ[st.codes[k]]; i++) {
    int q = RQ[st.codes[k]][i]; Child c; c.st = st; c.st.codes[k] = rot(st.codes[k], q); c.r = resolve_s(c.st); c.ci = ci; c.a = k * 4 + q; out.push_back(c);
  }
  if (!ci) return;
  auto os = outcomes(st.b);
  if (os.size() != 1) return;
  int t = os[0].t;
  for (int i = 0; i < NDQ[t * 4]; i++) { int q = DQ[t * 4][i];
    for (int p = 0; p < 16; p++) {
      Child c; c.st = st; int ex = insert_card(c.st.codes, p, rot(t * 4, q));
      c.st.b = os[0].b; c.st.b.known.push_back((int8_t) (ex >> 2));
      c.r = resolve_s(c.st); c.ci = ci && !mand; c.a = 64 + p * 4 + q; out.push_back(c);
    }
  }
}

static void rec_seqs(const S &st, int l, bool ci, bool mand, double g, int first, int bid, double p,
                     std::unordered_map<std::string, Seq> &seqs) {
  if (l == 0 || st.toWin <= 0) {
    std::string key = std::to_string(first) + "|" + std::to_string(bid) + "|" + end_key(st);
    auto it = seqs.find(key);
    if (it == seqs.end() || it->second.g < g) seqs[key] = Seq{first, bid, p, st, g, -1};
    return;
  }
  std::vector<Child> cs; children(st, ci, mand, cs);
  for (auto &c : cs) rec_seqs(c.st, l - 1, c.ci, mand, g + c.r.pts, first, bid, p, seqs);
}

static int opt_rival(Game &g, int K) {
  S s = to_search(g);
  bool mand = g.mand, canIns = !(mand && g.usedInsert) && !g.deck.empty();
  int left = 3 - g.action;
  std::unordered_map<std::string, Seq> seqs;
  std::vector<Child> cs; children(s, canIns, mand, cs);
  for (auto &c : cs) {
    int l = left - 1; double gg = c.r.pts;
    if (l == 0 || c.st.toWin <= 0 || !ADAPTIVE || !c.r.born || distinct_vals(c.st) <= 1) { rec_seqs(c.st, l, c.ci, mand, gg, c.a, 0, 1, seqs); continue; }
    unsigned saved = CAPMASK; CAPMASK = 0;
    std::unordered_map<std::string, Seq> tmp; rec_seqs(c.st, l, c.ci, mand, gg, c.a, 0, 1, tmp);
    unsigned rel = c.r.born & CAPMASK; CAPMASK |= saved;
    if (!rel) { for (auto &kv : tmp) seqs[kv.first] = kv.second; continue; }
    std::vector<std::pair<S, double>> br; assign_values(c.st, rel, br, 1.0);
    for (size_t i = 0; i < br.size(); i++) rec_seqs(br[i].first, l, c.ci, mand, gg, c.a, (int) i + 1, br[i].second, seqs);
  }
  // registros por estado final distinto
  struct Rec { S st; double gmax; double opp1; double opp2; bool has2; };
  std::vector<Rec> recs; std::unordered_map<std::string, int> idx;
  std::vector<Seq*> list; list.reserve(seqs.size());
  for (auto &kv : seqs) {
    Seq &e = kv.second; std::string key = end_key(e.st);
    auto it = idx.find(key);
    if (it == idx.end()) { idx[key] = (int) recs.size(); recs.push_back({e.st, e.g, 0, 0, false}); e.rec = (int) recs.size() - 1; }
    else { e.rec = it->second; recs[e.rec].gmax = std::max(recs[e.rec].gmax, e.g); }
    list.push_back(&e);
  }
  for (auto &r : recs) r.opp1 = opp_best(r.st, 1, true, mand, 0);
  std::vector<int> order(recs.size()); for (size_t i = 0; i < order.size(); i++) order[i] = (int) i;
  std::sort(order.begin(), order.end(), [&](int a, int b2) { return recs[a].gmax - recs[a].opp1 > recs[b2].gmax - recs[b2].opp1; });
  int n = 0;
  for (int i : order) { if (n >= K) break; recs[i].opp2 = opp_best(recs[i].st, 2, true, mand, 1); recs[i].has2 = true; n++; }
  // valor por primera acción: suma de ramas (p × mejor final de la rama)
  struct Br { double p, est, ev; };
  std::unordered_map<int, std::unordered_map<int, Br>> groups;
  for (auto *e : list) {
    auto &gr = groups[e->first]; auto it = gr.find(e->bid);
    if (it == gr.end()) { gr[e->bid] = Br{e->p, -1e18, -1e18}; it = gr.find(e->bid); }
    Rec &r = recs[e->rec];
    it->second.est = std::max(it->second.est, e->g - r.opp1);
    if (r.has2) it->second.ev = std::max(it->second.ev, e->g - r.opp2);
  }
  std::vector<Cand> cands;
  for (auto &kv : groups) { double v = 0; for (auto &b2 : kv.second) v += b2.second.p * (b2.second.ev > -1e17 ? b2.second.ev : b2.second.est); cands.push_back({kv.first, v}); }
  return pick_best(g, cands);
}

// ---------------------------------------------------------------- rasgos para el agente
// Conjuntos de rasgos: 1 = base (302); 2 = base + matriz de conectividad del anillo (16 x 16 simétrica, 120 pares);
// 3 = 2 + estilo de juego de los dos jugadores en la partida (6); 4 = 3 + amenazas exactas a una acción (2)
static const int NF_BASE = 302, NF_RING = 120, NF_STYLE = 6, NF_THREAT = 2;
static int FEATSET = 1;
static int NF = 304;

// Rasgos de un estado de búsqueda desde el punto de vista de `me` (sc[0] es "mi" puntaje).
// Todo en escala 0-1 (TD-Gammon): una entrada por cada cosa conceptualmente distinta.
static void features_s(const S &s, float *f) {
  int i = 0;
  for (int k = 0; k < 16; k++) {
    int c = s.codes[k];
    for (int a = 0; a < 4; a++) f[i++] = OPEN[c][a] ? 1.f : 0.f;
    for (int t = 0; t < 6; t++) f[i++] = (c >> 2) == t ? 1.f : 0.f;
  }
  link_board(s.codes);
  int root[64], size[64]; for (int x = 0; x < 64; x++) { root[x] = ufind(x); size[x] = 0; }
  for (int x = 0; x < 64; x++) size[root[x]]++;
  int catsIn[64] = {0}, homesIn[64] = {0};
  for (int p = 0; p < 16; p++) { int e = entry(s.codes, p); if (e < 0) continue; if (s.ring[p] == 1) catsIn[root[e]]++; else if (s.ring[p] == 2) homesIn[root[e]]++; }
  for (int p = 0; p < 16; p++) {
    int e = entry(s.codes, p);
    f[i++] = s.ring[p] == 1 ? 1.f : 0.f;
    f[i++] = s.ring[p] == 2 ? 1.f : 0.f;
    f[i++] = s.ring[p] == 1 ? (float) (s.pts[p] / 5.0) : 0.f;
    f[i++] = e >= 0 ? 1.f : 0.f;
    f[i++] = e >= 0 ? size[root[e]] / 64.f : 0.f;
    f[i++] = e >= 0 ? catsIn[root[e]] / 4.f : 0.f;
    f[i++] = e >= 0 ? homesIn[root[e]] / 2.f : 0.f;
  }
  for (int j = 0; j < 2; j++) for (int t = 0; t < 6; t++) f[i++] = (j < s.b.nf && s.b.front[j] == t) ? 1.f : 0.f;
  for (int t = 0; t < 6; t++) f[i++] = s.b.unk[t] / 20.f;
  f[i++] = s.b.known.size() / 20.f;
  for (double v : {3.0, 4.0, 5.0}) { int c = 0; for (int j = 0; j < s.ncv; j++) if (s.cv[j] == v) c = s.cc[j]; f[i++] = c / 5.f; }
  f[i++] = s.cn / 13.f;
  f[i++] = (float) (s.sc[0] / 60.0);
  f[i++] = (float) (s.sc[1] / 60.0);
  f[i++] = (float) std::max(-1.0, std::min(1.0, (s.sc[0] - s.sc[1]) / 30.0));
  f[i++] = s.toWin / 15.f;
  f[i++] = s.actLeft > 0 ? 1.f : 0.f;    // sigo moviendo yo
  f[i++] = s.actLeft == 2 ? 1.f : 0.f;   // y me quedan las dos acciones
  f[i++] = s.usedInsert ? 1.f : 0.f;
  f[i++] = s.noCap / (float) STALL_TURNS;  // qué tan cerca está el fin por falta de capturas
  if (FEATSET >= 2) {
    // Conectividad entre posiciones del anillo: 1 si p y q están unidas por canaletas del tablero.
    // Es la forma bilineal del tablero vista desde el borde: dice qué gato puede llegar a qué hogar y
    // qué entradas comparten red (potencial de reacciones en cadena)
    int er[16]; for (int p = 0; p < 16; p++) { int e = entry(s.codes, p); er[p] = e >= 0 ? root[e] : -1; }
    for (int p = 0; p < 16; p++) for (int q = p + 1; q < 16; q++) f[i++] = (er[p] >= 0 && er[p] == er[q]) ? 1.f : 0.f;
  }
  if (FEATSET >= 3) for (int j = 0; j < 6; j++) f[i++] = (float) s.style[j];
  if (FEATSET >= 4) {
    // Amenazas exactas: lo que capturaría el siguiente en mover con una acción, y lo que capturaría yo.
    // Al fin de turno (actLeft 0) mueve el rival; a mitad de turno sigo yo. Se guardan como [rival, yo].
    unsigned saved = CAPMASK;
    double nxt = s.toWin > 0 ? best_one_s(s, true) : 0;
    CAPMASK = saved;
    if (s.actLeft > 0) { f[i++] = 0.f; f[i++] = (float) (nxt / 10.0); }
    else { f[i++] = (float) (nxt / 10.0); f[i++] = 0.f; }
  }
  // relleno hasta NF
  while (i < NF) f[i++] = 0.f;
}

// ---------------------------------------------------------------- API en C
API int fe_nf() { return NF; }
// Elige el conjunto de rasgos (1 o 2); devuelve su longitud
API int fe_set_featset(int k) { FEATSET = k < 2 ? 1 : (k > 4 ? 4 : k); NF = FEATSET == 1 ? 304 : (FEATSET == 2 ? 424 : 432); return NF; }
API void fe_set_w_reach(double w) { W_REACH = w; }
API void fe_set_adaptive(int a) { ADAPTIVE = a; }

API void *game_new(uint64_t seed, int first, int mand) {
  init_tables();
  Game *g = new Game(); g->rng.seed(seed); g->first = first; g->mand = mand != 0;
  new_deal(*g);
  return g;
}
API void game_free(void *h) { delete (Game *) h; }
API void *game_clone(void *h) { Game *g = new Game(*(Game *) h); return g; }

// info: player, action, turn, over, cats0, cats1, catsLeft, deckSize, nUnknown, catIdx, first, noCapTurns,
//       acts0, acts1, ins0, ins1, turns0, turns1, denies0, denies1 (20 enteros); scores: score0, score1, ptsBy0, ptsBy1
API void game_info(void *h, int *info, double *scores) {
  Game &g = *(Game *) h;
  info[0] = g.player; info[1] = g.action; info[2] = g.turn; info[3] = g.over ? 1 : 0;
  info[4] = g.cats[0]; info[5] = g.cats[1]; info[6] = N_CATS - g.cats[0] - g.cats[1];
  info[7] = (int) g.deck.size(); info[8] = g.nUnknown; info[9] = g.catIdx; info[10] = g.first; info[11] = g.noCapTurns;
  for (int p = 0; p < 2; p++) { info[12 + p] = g.acts[p]; info[14 + p] = g.ins[p]; info[16 + p] = g.turns[p]; info[18 + p] = g.denies[p]; }
  scores[0] = g.scores[0]; scores[1] = g.scores[1]; scores[2] = g.ptsBy[0]; scores[3] = g.ptsBy[1];
}
API void game_board(void *h, int *codes, int *ring, double *pts, int *deck, double *catDeck) {
  Game &g = *(Game *) h;
  for (int k = 0; k < 16; k++) { codes[k] = g.codes[k]; ring[k] = g.ring[k]; pts[k] = g.pts[k]; }
  for (int i = 0; i < 20; i++) deck[i] = i < (int) g.deck.size() ? g.deck[i] : -1;
  for (int i = 0; i < N_CATS; i++) catDeck[i] = g.catDeck[i];
}
// Carga una posición (para pruebas). catDeck son los valores de todos los gatos en orden de salida.
API void game_set(void *h, const int *codes, const int *ring, const double *pts, const int *deck, int ndeck, int nUnknown,
                  const double *catDeck, int catIdx, const double *scores, const int *cats, int player, int action, int turn) {
  Game &g = *(Game *) h;
  for (int k = 0; k < 16; k++) { g.codes[k] = codes[k]; g.ring[k] = ring[k]; g.pts[k] = pts[k]; }
  g.deck.assign(deck, deck + ndeck); g.nUnknown = nUnknown;
  for (int i = 0; i < N_CATS; i++) g.catDeck[i] = catDeck[i];
  g.catIdx = catIdx; g.scores[0] = scores[0]; g.scores[1] = scores[1]; g.cats[0] = cats[0]; g.cats[1] = cats[1];
  g.player = player; g.first = 0; g.action = action; g.turn = turn; g.usedInsert = false; g.over = false;
  g.noCapTurns = 0; g.turnCaptured = false;
  for (int p = 0; p < 2; p++) { g.acts[p] = g.ins[p] = g.turns[p] = g.denies[p] = 0; g.ptsBy[p] = 0; }
}

// Lo más que puede ganar el jugador en turno con una sola acción (información pública)
static double best_one_action(const Game &g) {
  S s = to_search(g); double best = 0;
  for (int k = 0; k < 16; k++) for (int i = 0; i < NRQ[s.codes[k]]; i++) { S s2 = s; s2.codes[k] = rot(s.codes[k], RQ[s.codes[k]][i]); Res r = resolve_s(s2); best = std::max(best, r.pts); }
  if (!(g.mand && g.usedInsert) && !g.deck.empty()) {
    auto os = outcomes(s.b); int t = os[0].t;
    for (int i = 0; i < NDQ[t * 4]; i++) for (int p = 0; p < 16; p++) { S s2 = s; insert_card(s2.codes, p, rot(t * 4, DQ[t * 4][i])); Res r = resolve_s(s2); best = std::max(best, r.pts); }
  }
  return best;
}

static bool legal(const Game &g, int id) {
  if (g.over) return false;
  if (id < 64) { int k = id >> 2, q = id & 3; for (int i = 0; i < NRQ[g.codes[k]]; i++) if (RQ[g.codes[k]][i] == q) return true; return false; }
  if (g.mand && g.usedInsert) return false;
  if (g.deck.empty()) return false;
  int p = (id - 64) >> 2, q = (id - 64) & 3, code = g.deck[0];
  for (int i = 0; i < NDQ[code]; i++) if (DQ[code][i] == q) return p >= 0 && p < 16;
  return false;
}
API int game_legal(void *h, int *out) {
  Game &g = *(Game *) h; int n = 0;
  for (int id = 0; id < 128; id++) if (legal(g, id)) out[n++] = id;
  return n;
}

// Aplica la acción del jugador en turno. Devuelve 0 si fue legal; deja en pts los puntos ganados.
// moves: pares (de, a) de hogares que avanzaron, nmoves su número (para animar o depurar)
API int game_apply(void *h, int id, double *pts_out, int *cats_out) {
  Game &g = *(Game *) h;
  if (!legal(g, id)) return -1;
  if (id < 64) { int k = id >> 2, q = id & 3; g.codes[k] = rot(g.codes[k], q); }
  else {
    int p = (id - 64) >> 2, q = (id - 64) & 3, code = g.deck[0];
    g.deck.erase(g.deck.begin()); if (g.nUnknown > 0) g.nUnknown--;
    int ex = insert_card(g.codes, p, rot(code, q)); g.deck.push_back(ex); g.usedInsert = true;
  }
  int cats = 0; double pts = 0; unsigned born = 0;
  auto draw = [&]() -> double { if (g.catIdx >= N_CATS) return -1; return g.catDeck[g.catIdx++]; };
  while (resolve_step(g.codes, g.ring, g.pts, draw, cats, pts, born)) {}
  g.scores[g.player] += pts; g.cats[g.player] += cats;
  *pts_out = pts; *cats_out = cats;
  if (cats > 0) g.turnCaptured = true;
  g.acts[g.player]++; if (id >= 64) g.ins[g.player]++; g.ptsBy[g.player] += pts;
  g.action++;
  if (g.cats[0] + g.cats[1] >= N_CATS) { g.over = true; return 0; }
  if (g.action > 2) {
    int who = g.player;
    g.noCapTurns = g.turnCaptured ? 0 : g.noCapTurns + 1; g.turnCaptured = false;
    g.player = 1 - g.player; g.action = 1; g.usedInsert = false; if (g.player == g.first) g.turn++;
    g.turns[who]++;
    if (FEATSET >= 3 && best_one_action(g) <= 0) g.denies[who]++;  // dejó al otro sin captura inmediata
  }
  if (g.turn > MAX_TURNS || g.noCapTurns >= STALL_TURNS) g.over = true;
  return 0;
}

// Acción del optimizador para el jugador en turno. level: 0 una acción, 1 turno completo, 2 rival (param = K)
API int opt_action(void *h, int level, int param) {
  Game &g = *(Game *) h;
  if (g.over) return -1;
  if (level == 0) return opt_turn(g, 1);
  if (level == 1) return opt_turn(g, 3 - g.action);
  return opt_rival(g, param > 0 ? param : 60);
}

// Rasgos del estado actual desde el punto de vista del jugador `me`
API void game_features(void *h, int me, float *f) {
  Game &g = *(Game *) h;
  S s = to_search(g);
  if (me != g.player) { std::swap(s.sc[0], s.sc[1]); std::swap(s.catsWon[0], s.catsWon[1]); s.actLeft = 0; for (int j = 0; j < 3; j++) std::swap(s.style[j], s.style[3 + j]); }
  features_s(s, f);
}

// Post-estados de todas las acciones legales del jugador en turno, con información pública (los gatos
// nuevos valen el promedio): ids, recompensa inmediata (puntos) y rasgos desde el punto de vista del que
// mueve. Devuelve el número de acciones. feats debe tener 128 * NF floats.
API int game_afterstates(void *h, int *ids, double *rewards, float *feats) {
  Game &g = *(Game *) h;
  if (g.over) return 0;
  S s0 = to_search(g);
  s0.sc[0] = g.scores[g.player]; s0.sc[1] = g.scores[1 - g.player];
  int n = 0;
  for (int id = 0; id < 128; id++) {
    if (!legal(g, id)) continue;
    S s = s0;
    if (id < 64) { int k = id >> 2, q = id & 3; s.codes[k] = rot(s.codes[k], q); }
    else {
      int p = (id - 64) >> 2, q = (id - 64) & 3;
      auto os = outcomes(s.b); int ex = insert_card(s.codes, p, rot(os[0].t * 4, q));
      s.b = os[0].b; s.b.known.push_back((int8_t) (ex >> 2)); s.usedInsert = true;
    }
    Res r = resolve_s(s);
    s.sc[0] += r.pts; s.catsWon[0] += r.cats;
    // después de la acción: si era la primera y no terminó, sigo yo con una acción; si no, mueve el rival
    bool done = s.toWin <= 0;
    s.actLeft = (!done && g.action == 1) ? 1 : 0;
    if (s.actLeft == 0 && !done) s.usedInsert = false;
    ids[n] = id; rewards[n] = r.pts; features_s(s, feats + (size_t) n * NF); n++;
  }
  return n;
}

// Aplica una acción sobre un estado de búsqueda (información pública) y resuelve las capturas con promedios
static bool apply_s(S &s, int id, bool mand) {
  if (id < 64) { int k = id >> 2, q = id & 3; bool ok = false; for (int i = 0; i < NRQ[s.codes[k]]; i++) if (RQ[s.codes[k]][i] == q) ok = true; if (!ok) return false; s.codes[k] = rot(s.codes[k], q); }
  else {
    if (mand && s.usedInsert) return false;
    auto os = outcomes(s.b); if (os.size() != 1) return false;
    int p = (id - 64) >> 2, q = (id - 64) & 3, t = os[0].t; bool ok = false;
    for (int i = 0; i < NDQ[t * 4]; i++) if (DQ[t * 4][i] == q) ok = true; if (!ok) return false;
    int ex = insert_card(s.codes, p, rot(t * 4, q)); s.b = os[0].b; s.b.known.push_back((int8_t) (ex >> 2)); s.usedInsert = true;
  }
  Res r = resolve_s(s); s.sc[0] += r.pts; s.catsWon[0] += r.cats;
  return true;
}

// Estados finales del turno completo (dos acciones) del jugador en turno, con información pública:
// primera acción, puntos acumulados en el turno y rasgos del estado al terminar el turno (le toca al rival).
// Los estados repetidos con la misma primera acción se cuentan una vez. Devuelve el número de entradas.
API int game_turn_ends(void *h, int *first_ids, double *rewards, float *feats, int max_n) {
  Game &g = *(Game *) h;
  if (g.over || g.action != 1) return 0;
  S s0 = to_search(g);
  std::unordered_map<std::string, int> seen;
  int n = 0;
  for (int id1 = 0; id1 < 128; id1++) {
    if (!legal(g, id1)) continue;
    S s1 = s0; if (!apply_s(s1, id1, g.mand)) continue;
    double g1 = s1.sc[0] - s0.sc[0];
    if (s1.toWin <= 0) {
      if (n >= max_n) return n;
      s1.actLeft = 0; first_ids[n] = id1; rewards[n] = g1; features_s(s1, feats + (size_t) n * NF); n++; continue;
    }
    for (int id2 = 0; id2 < 128; id2++) {
      S s2 = s1;
      if (!apply_s(s2, id2, g.mand)) continue;
      double g2 = s2.sc[0] - s0.sc[0];
      s2.actLeft = 0; s2.usedInsert = false;
      std::string key = std::to_string(id1) + "|" + end_key(s2);
      auto it = seen.find(key);
      if (it != seen.end()) { if (rewards[it->second] < g2) rewards[it->second] = g2; continue; }
      if (n >= max_n) return n;
      seen[key] = n; first_ids[n] = id1; rewards[n] = g2; features_s(s2, feats + (size_t) n * NF); n++;
    }
  }
  return n;
}

// Valor (nivel turno) de girar la celda k con q desde el estado actual; para pruebas
API double debug_rot_value(void *h, int k, int q, int left, int canIns) {
  Game &g = *(Game *) h; S s = to_search(g);
  std::vector<Cand> rv; rot_values(s, left, canIns != 0, g.mand, rv);
  for (auto &c : rv) if (c.id == k * 4 + q) return c.v;
  return NAN;
}
