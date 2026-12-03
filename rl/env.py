"""Entorno de "No sin mi gato" para aprendizaje por refuerzo.

Envuelve rl/engine.dll (motor y optimizador en C++) con ctypes. Una partida es un episodio
de dos jugadores: el agente y un rival. Las reglas son las de la web: mazo real de 36 cartas,
15 gatos (5 de 5, 5 de 4 y 5 de 3 puntos), dos inserciones permitidas por turno, giros de 90°
y las dos primeras cartas del mazo a la vista.

Acciones: id < 64 gira la celda id // 4 con q = id % 4 (1 derecha, 3 izquierda); id >= 64
inserta la carta de arriba del mazo por la posición (id - 64) // 4 con orientación (id - 64) % 4.
"""
import ctypes as C
import os
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB = None


def lib():
    global _LIB
    if _LIB is None:
        _LIB = C.CDLL(os.path.join(_DIR, os.environ.get("ENGINE_DLL", "engine_v4.dll")))
        L = _LIB
        L.fe_nf.restype = C.c_int
        L.fe_set_featset.restype = C.c_int
        L.fe_set_featset.argtypes = [C.c_int]
        L.fe_set_w_reach.argtypes = [C.c_double]
        L.fe_set_adaptive.argtypes = [C.c_int]
        L.game_new.restype = C.c_void_p
        L.game_new.argtypes = [C.c_uint64, C.c_int, C.c_int]
        L.game_free.argtypes = [C.c_void_p]
        L.game_clone.restype = C.c_void_p
        L.game_clone.argtypes = [C.c_void_p]
        L.game_info.argtypes = [C.c_void_p, C.POINTER(C.c_int), C.POINTER(C.c_double)]
        L.game_board.argtypes = [C.c_void_p, C.POINTER(C.c_int), C.POINTER(C.c_int), C.POINTER(C.c_double),
                                 C.POINTER(C.c_int), C.POINTER(C.c_double)]
        L.game_set.argtypes = [C.c_void_p, C.POINTER(C.c_int), C.POINTER(C.c_int), C.POINTER(C.c_double),
                               C.POINTER(C.c_int), C.c_int, C.c_int, C.POINTER(C.c_double), C.c_int,
                               C.POINTER(C.c_double), C.POINTER(C.c_int), C.c_int, C.c_int, C.c_int]
        L.game_legal.restype = C.c_int
        L.game_legal.argtypes = [C.c_void_p, C.POINTER(C.c_int)]
        L.game_apply.restype = C.c_int
        L.game_apply.argtypes = [C.c_void_p, C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_int)]
        L.opt_action.restype = C.c_int
        L.opt_action.argtypes = [C.c_void_p, C.c_int, C.c_int]
        L.game_features.argtypes = [C.c_void_p, C.c_int, C.POINTER(C.c_float)]
        L.game_afterstates.restype = C.c_int
        L.game_afterstates.argtypes = [C.c_void_p, C.POINTER(C.c_int), C.POINTER(C.c_double), C.POINTER(C.c_float)]
        L.game_turn_ends.restype = C.c_int
        L.game_turn_ends.argtypes = [C.c_void_p, C.POINTER(C.c_int), C.POINTER(C.c_double), C.POINTER(C.c_float), C.c_int]
        L.debug_rot_value.restype = C.c_double
        L.debug_rot_value.argtypes = [C.c_void_p, C.c_int, C.c_int, C.c_int, C.c_int]
    return _LIB


NF_MAX = 432


def n_features():
    return lib().fe_nf()


def set_featset(k):
    """Conjunto de rasgos: 1 base (302), 2 + conectividad del anillo (120), 3 + estilo de juego (6). Antes de crear partidas."""
    return lib().fe_set_featset(int(k))


# Niveles del optimizador (rival): 0 una acción a la vez, 1 turno completo, 2 piensa en la respuesta
LEVEL_ACCION, LEVEL_TURNO, LEVEL_RIVAL = 0, 1, 2


class Game:
    """Una partida. El estado vive en C++; aquí solo hay vistas numpy."""

    def __init__(self, seed=0, first=0, mand=False, _handle=None):
        self.L = lib()
        self.NF = self.L.fe_nf()
        self.h = _handle if _handle is not None else self.L.game_new(C.c_uint64(seed), first, 1 if mand else 0)
        self._info = (C.c_int * 20)()
        self._scores = (C.c_double * 4)()
        self._legal = (C.c_int * 128)()
        self._ids = (C.c_int * 128)()
        self._rew = (C.c_double * 128)()
        # búferes al tamaño máximo: el conjunto de rasgos activo puede cambiar entre decisiones
        self._feats = np.zeros(128 * NF_MAX, dtype=np.float32)
        self._f1 = np.zeros(NF_MAX, dtype=np.float32)

    def __del__(self):
        try:
            if self.h:
                self.L.game_free(self.h)
                self.h = None
        except Exception:
            pass

    def clone(self):
        return Game(_handle=self.L.game_clone(self.h))

    # ---- estado
    def info(self):
        self.L.game_info(self.h, self._info, self._scores)
        i = self._info
        return dict(player=i[0], action=i[1], turn=i[2], over=bool(i[3]), cats=(i[4], i[5]), cats_left=i[6],
                    deck_size=i[7], n_unknown=i[8], cat_idx=i[9], first=i[10], no_cap_turns=i[11],
                    acts=(i[12], i[13]), ins=(i[14], i[15]), turns=(i[16], i[17]), denies=(i[18], i[19]),
                    pts_by=(self._scores[2], self._scores[3]),
                    scores=(self._scores[0], self._scores[1]))

    @property
    def over(self):
        self.L.game_info(self.h, self._info, self._scores)
        return bool(self._info[3])

    @property
    def player(self):
        self.L.game_info(self.h, self._info, self._scores)
        return self._info[0]

    def scores(self):
        self.L.game_info(self.h, self._info, self._scores)
        return (self._scores[0], self._scores[1])

    def board(self):
        codes = (C.c_int * 16)(); ring = (C.c_int * 16)(); pts = (C.c_double * 16)()
        deck = (C.c_int * 20)(); cat_deck = (C.c_double * 15)()
        self.L.game_board(self.h, codes, ring, pts, deck, cat_deck)
        return dict(codes=list(codes), ring=list(ring), pts=list(pts), deck=[d for d in deck if d >= 0],
                    cat_deck=list(cat_deck))

    def set_position(self, codes, ring, pts, deck, n_unknown, cat_deck, cat_idx, scores, cats, player, action, turn):
        ci = (C.c_int * 16)(*codes); ri = (C.c_int * 16)(*ring); pi = (C.c_double * 16)(*pts)
        di = (C.c_int * len(deck))(*deck); cd = (C.c_double * 15)(*cat_deck)
        sc = (C.c_double * 2)(*scores); ca = (C.c_int * 2)(*cats)
        self.L.game_set(self.h, ci, ri, pi, di, len(deck), n_unknown, cd, cat_idx, sc, ca, player, action, turn)

    # ---- acciones
    def legal(self):
        n = self.L.game_legal(self.h, self._legal)
        return list(self._legal[:n])

    def apply(self, action):
        pts = C.c_double(); cats = C.c_int()
        ok = self.L.game_apply(self.h, int(action), C.byref(pts), C.byref(cats))
        if ok != 0:
            raise ValueError("acción ilegal: %d" % action)
        return pts.value, cats.value

    def opt_action(self, level=LEVEL_TURNO, param=60):
        return self.L.opt_action(self.h, level, param)

    # ---- rasgos
    def features(self, me):
        nf = self.L.fe_nf()
        self.L.game_features(self.h, me, self._f1.ctypes.data_as(C.POINTER(C.c_float)))
        return self._f1[:nf].copy()

    def afterstates(self):
        """ids, recompensas (puntos esperados de la acción) y rasgos de cada post-estado legal."""
        nf = self.L.fe_nf()
        n = self.L.game_afterstates(self.h, self._ids, self._rew, self._feats.ctypes.data_as(C.POINTER(C.c_float)))
        return np.array(self._ids[:n]), np.array(self._rew[:n]), self._feats[:n * nf].reshape(n, nf).copy()

    MAX_ENDS = 8000

    def turn_ends(self):
        """Estados finales del turno completo: primera acción, puntos del turno y rasgos (solo en la acción 1)."""
        if not hasattr(self, "_tf"):
            self._tids = (C.c_int * self.MAX_ENDS)(); self._trew = (C.c_double * self.MAX_ENDS)()
            self._tf = np.zeros(self.MAX_ENDS * NF_MAX, dtype=np.float32)
        nf = self.L.fe_nf()
        n = self.L.game_turn_ends(self.h, self._tids, self._trew, self._tf.ctypes.data_as(C.POINTER(C.c_float)), self.MAX_ENDS)
        return np.array(self._tids[:n]), np.array(self._trew[:n]), self._tf[:n * nf].reshape(n, nf)

    def debug_rot_value(self, k, q, left=2, can_ins=False):
        return self.L.debug_rot_value(self.h, k, q, left, 1 if can_ins else 0)


def describe_action(a):
    if a < 64:
        return "girar fila %d col %d %s" % (a // 16 + 1, (a // 4) % 4 + 1, "derecha" if a % 4 == 1 else "izquierda")
    p, q = (a - 64) // 4, (a - 64) % 4
    return "insertar pos %d orient %d" % (p + 1, q)
