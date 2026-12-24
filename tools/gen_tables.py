#!/usr/bin/env python3
"""Turn ERFA's own C coefficient tables into programs for the erfasm series engines.

Every series in ERFA is a sum of  A*sin(x) + B*cos(x)  over hundreds of angles x.  The original calls sin()
and cos() once per term.  Here a (cos x, sin x) pair is a "phasor": one 16-byte register.  If x = y + z, the
phasor of x is the complex product of the phasors of y and z, so one multiply replaces a sin and a cos.  This
tool searches for such sums and orders them so that four new phasors at a time share one factor.

  integer series (nut00a, nut00b, nut80, xy06, s00, s06): angles are whole-number mixes of a few fundamental
      arguments, so the sums are exact.
  real-frequency series (epv00, dtdb): frequencies are 13-digit decimals.  A product is used only where
      amplitude x (frequency mismatch) x time stays below a tolerance far under double rounding; the rest
      get a sin/cos of their own.

The output is data only (src/tables/*.inc); the engines in src/arm64 and src/x86_64 are written by hand.

Program format (16-bit words, every segment starts on a 16-byte boundary):
  header   op, groups of four, six unused words
  S ops    per group: b, a0, a1, a2, a3, 0, 0, 0      makes the next four phasors a*b (or a*conj(b))
  L ops    per group: a0, a1, a2, a3                  adds finished phasors again with other weights
  FLUSH    adds up the running sums, stores them in the next 64-byte slot, starts again from zero
Phasors are named by byte offset.  Weights are pairs that multiply (cos, sin) elementwise; a group's weights
are stored as [first pair of a0 a1 a2 a3] [second pair of a0 a1 a2 a3] ..., which suits any register width.
"""
import os, re, sys, time, struct
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from itertools import groupby
import numpy as np
from mpmath import mp, mpf
mp.prec = 160
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, '../vendor/erfa/src/'); OUT = os.path.join(HERE, '../src/tables/')
END, FLUSH2, FLUSH4, S2, S2C, S4, S4C, S8, S8C, L2, L4, L8 = range(12)
PAIRS = {S2: 1, S4: 2, S8: 4, L2: 1, L4: 2, L8: 4}                           # weight pairs per phasor

# ---------------------------------------------------------------- reading the C source
NUM = r'[-+]?\s*(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?'
def text(f): return re.sub(r'/\*.*?\*/', '', open(SRC + f).read(), flags=re.S)
def block(s, i):
    d, j = 1, i
    while d: d += {'{': 1, '}': -1}.get(s[j], 0); j += 1
    return s[i:j - 1]
def nums(s): return [x.replace(' ', '') for x in re.findall(NUM, s)]
def flat(f, name): s = text(f); m = re.search(r'\b' + name + r'\s*(\[[^\]]*\]\s*)*=\s*\{', s); return nums(block(s, m.end()))
def rows(f, name, n): v = flat(f, name); assert len(v) % n == 0, (f, name, len(v), n); return [v[i:i + n] for i in range(0, len(v), n)]

# ---------------------------------------------------------------- program under construction
def flip(K):
    """Weights for a node that holds the conjugate of its target: the sine changes sign."""
    return [-x if i & 1 else x for i, x in enumerate(K)]

class Prog:
    def __init__(self, first_free):
        self.code, self.K, self.next, self.segments, self.widest = [], [], first_free, 0, 0

    def _segment(self, op, index, K):
        self.code += [op, len(K) // (8 * PAIRS[op - (op in (S2C, S4C, S8C))])] + [0] * 6 + index + [0] * (-len(index) % 8)
        self.K += K; self.segments += 1

    def _weights(self, four, n):                                              # four lists of 2n numbers -> pair by pair
        self.widest = max(self.widest, n)
        return [x for j in range(n) for w in four for x in w[2 * j:2 * j + 2]]

    def products(self, groups, pos, value, weights, op=None):
        """Append scheduled groups.  pos: node -> position, extended here.  weights(node): for the positive angle.
        Without a fixed op, groups of plain terms carry one weight pair and the others two."""
        for (conj, two), run in groupby(groups, key=lambda g: g[:2]):
            index, K = [], []; o = op or (S4 if two else S2); n = PAIRS[o]
            for _, _, b, members in run:
                for k, (v, a) in enumerate(members): pos[v] = self.next + k
                index += ([16 * pos[b]] + [16 * pos[a] for _, a in members] + [0] * 8)[:8]
                four = [(flip(weights(v)) if value[v] < 0 else weights(v))[:2 * n] for v, _ in members]
                K += self._weights(four + [[0.0] * (2 * n)] * (4 - len(four)), n); self.next += 4
            self._segment(o + conj, index, K)

    def again(self, op, items):
        """Append a list of (position, weights) of finished phasors."""
        items = sorted(items); items += [(0, [0.0] * (2 * PAIRS[op]))] * (-len(items) % 4)
        if items: self._segment(op, [16 * p for p, _ in items], [x for i in range(0, len(items), 4) for x in self._weights([w for _, w in items[i:i + 4]], PAIRS[op])])

    def flush(self): self.code += [FLUSH4 if self.widest == 4 else FLUSH2] + [0] * 7; self.segments += 1; self.widest = 0
    def end(self): self.code += [END] + [0] * 7

# ---------------------------------------------------------------- integer-combination planner
class Lattice:
    """ids are |v . w| for random weights w; exact integer vectors are carried along and asserted."""
    def __init__(s, targets, have, parts):
        n = s.n = len(next(iter(targets))); s.w = np.random.default_rng(7).integers(2**48, 2**52, n)
        s.vec = {}
        def add(v): i = int(np.dot(np.array(v, dtype=np.int64), s.w)); i, v = (i, tuple(v)) if i >= 0 else (-i, tuple(-x for x in v)); assert s.vec.setdefault(i, v) == v; return i
        s.have = [add(v) for v in have]; s.tg = {add(v) for v in targets} - {0}
        aux = {add([v[k] if k in p else 0 for k in range(n)]) for v in targets for p in parts}
        if parts:
            for k in range(n):
                for m in range(2, max(abs(v[k]) for v in targets) + 1): aux.add(add([m * (i == k) for i in range(n)]))
        s.ids = np.array(sorted((s.tg | aux | set(s.have)) - {0}), dtype=np.int64); s.ix = {int(x): i for i, x in enumerate(s.ids)}; N = s.N = len(s.ids); tr = []
        for sg, X in ((0, s.ids[:, None] + s.ids[None, :]), (1, np.abs(s.ids[:, None] - s.ids[None, :]))):
            j = np.searchsorted(s.ids, X); j[j == N] = 0; a, b = np.nonzero(s.ids[j] == X); tr.append(np.stack([j[a, b], a, b, np.full(len(a), sg)]))
        t = np.concatenate(tr, 1); s.isH = np.zeros(N, bool); s.isH[[s.ix[u] for u in s.have]] = True; s.isT = np.zeros(N, bool); s.isT[[s.ix[u] for u in s.tg]] = True
        s.t = t[:, ~s.isH[t[0]]]
    def closure(s, alive):
        v, a, b, _ = s.t; k = alive[v] & alive[a] & alive[b]; v, a, b = v[k], a[k], b[k]; c = s.isH.copy()
        while True:
            d = c.copy(); d[v[c[a] & c[b]]] = True
            if (d == c).all(): return c
            c = d
    def prune(s, seed):
        rng = np.random.default_rng(seed); alive = s.closure(np.ones(s.N, bool)); assert alive[s.isT].all(); size = 64
        while size:
            cand = np.nonzero(alive & ~s.isT & ~s.isH)[0]; rng.shuffle(cand)
            for i in range(0, len(cand), size):
                t = alive.copy(); t[cand[i:i + size]] = False; c = s.closure(t)
                if c[s.isT].all(): alive = c
            size //= 2
        return alive
    def best(s, runs): return min((s.prune(r) for r in range(runs)), key=lambda a: a.sum()) if (~s.isT & ~s.isH).any() else np.ones(s.N, bool)

# ---------------------------------------------------------------- scheduler, shared by both kinds of series
GROUP = {1: 3.7, 2: 4.9, 4: 7.4}; SWITCH = 3.0; DIRECT = 4.0                  # measured cycles: group, change of segment, one sin/cos
AGE, LATE = 8, 4.0                                                            # a phasor read back sooner than AGE groups after it was made stalls
STAY = 10.0                                                                   # preference for staying in the same segment

def schedule(target, slack, two, have, seed, wide=0, own=0.0, cap=60000):
    """Order the targets into groups of four new phasors that share one factor.

    target  the angles wanted, as positive whole numbers in a unit where sums are exact
    slack   how far each may be missed (0 for whole-number combinations of arguments)
    two     1 where a term needs two weight pairs, 0 where one is enough (wide: pairs in every group, if fixed)
    have    signed values of the phasors on hand; nodes are numbered have first, then targets
    own     cost of giving a target its own sin/cos, or 0 if that is not possible

    Greedy with a random tie-break; callers run it several times and keep the cheapest.
    Returns (cost, groups, signed value of every node, nodes with their own sin/cos, longest chain of products);
    a group is (conjugate b?, two pairs?, b, [(new node, a), ...]).
    """
    assert (np.asarray(target) > 0).all()
    rng = np.random.default_rng(seed); n0, n = len(have), len(target); N = n0 + n; far = -10**6
    value = np.concatenate([np.asarray(have, np.int64), np.zeros(n, np.int64)]); made = np.arange(N) < n0
    born = np.full(N, far); depth = np.zeros(N, int); need = np.concatenate([np.zeros(n0, int), two])
    order = np.argsort(target); tv = target[order]; groups, direct, last = [], [], (0, 0)

    def ways_from(new):                                                       # every (target, a, b, conj) that uses a new node
        old = np.nonzero(made)[0]; out = [np.zeros((4, 0), np.int64)]
        for conj in (0, 1):
            x = np.abs(value[new][:, None] + (1 - 2 * conj) * value[old][None, :]); j = np.searchsorted(tv, x)
            for jj in (np.minimum(j, n - 1), np.maximum(j - 1, 0)):
                q, c = np.nonzero((np.abs(tv[jj] - x) <= slack[order[jj]]) & ~made[n0 + order[jj]] & (x > 0))
                v = n0 + order[jj[q, c]]; m = np.full(len(q), conj); out += [np.stack([v, new[q], old[c], m]), np.stack([v, old[c], new[q], m])]
        w = np.concatenate(out, 1)
        return w if w.shape[1] <= cap else w[:, rng.random(w.shape[1]) < cap / w.shape[1]]

    def best_group():
        v, a, b, conj = ways; late = np.maximum(AGE - len(groups) + np.maximum(born[a], born[b]), 0) / AGE; rare = 1.0 / np.maximum(np.bincount(v, minlength=N), 1)
        key = b * 4 + conj * 2 + need[v]; r = np.lexsort((late, key, v)); v, a, late, key = v[r], a[r], late[r], key[r]
        one = np.r_[True, (key[1:] != key[:-1]) | (v[1:] != v[:-1])]; v, a, late, key = v[one], a[one], late[one], key[one]
        rank = rare[v] + 0.25 * rng.random(len(v)) - LATE * late; r = np.lexsort((-rank, key)); v, a, rank, key = v[r], a[r], rank[r], key[r]
        at = np.nonzero(np.r_[True, key[1:] != key[:-1]])[0]; size = np.diff(np.r_[at, len(key)]); g = np.repeat(np.arange(len(at)), size)
        top = np.arange(len(key)) - np.repeat(at, size) < 4; k = key[at]
        score = np.bincount(g[top], 10.0 + rank[top]) + STAY * ((k >> 1 & 1) == last[0]) + STAY * ((k & 1) == last[1])
        i = int(score.argmax()); m = np.nonzero((g == i) & top)[0]
        return int(k[i]) >> 1 & 1, int(k[i]) & 1, int(k[i]) >> 2, list(zip(v[m].tolist(), a[m].tolist()))

    def most_useful():                                                        # missing target that would unlock the most others
        u = np.nonzero(~made)[0]; t, sl = target[u - n0], slack[u - n0]; gain = 1e6 * (sl < 1.0) + rng.random(len(u))
        if made.any():
            known = np.sort(np.abs(value[made]))
            for sign in (1, -1):
                d = np.abs(t[:, None] + sign * t[None, :]); j = np.searchsorted(known, d)
                miss = np.minimum(np.abs(known[np.minimum(j, len(known) - 1)] - d), np.abs(known[np.maximum(j - 1, 0)] - d))
                gain += ((miss <= sl[:, None]) & ~np.eye(len(u), dtype=bool)).sum(0)
        return int(u[gain.argmax()])

    ways = ways_from(np.arange(n0)) if n0 else np.zeros((4, 0), np.int64)
    while not made.all():
        ways = ways[:, ~made[ways[0]]]; g = best_group() if ways.shape[1] else None
        if g is None or (own and own * len(g[3]) < GROUP[wide or 1 + g[1]]):
            if not own: return None
            new = [most_useful()] if g is None else [v for v, _ in g[3]]
            for v in new: value[v] = target[v - n0]; direct.append(v)
        else:
            conj, two_, b, members = g; new = [v for v, _ in members]; last = (conj, two_)
            for v, a in members: value[v] = value[a] + (1 - 2 * conj) * value[b]; born[v] = len(groups); depth[v] = 1 + max(depth[a], depth[b])
            groups.append(g)
        made[new] = True
        if not made.all(): ways = np.concatenate([ways, ways_from(np.array(new))], 1)
    assert (np.abs(np.abs(value[n0:]) - target) <= slack).all()
    cost = sum(GROUP[wide or 1 + g[1]] for g in groups) + SWITCH * len(list(groupby(groups, key=lambda g: g[:2]))) + own * len(direct)
    return cost, groups, value, direct, int(depth.max())

def cheapest(runs): return min((r for r in runs if r), key=lambda r: r[0])

def emit_lattice(L, alive, pr, where, kfun, op=None, trials=12):
    """Make every living node of the lattice.  where: id -> (position, conjugated?); kfun(vector): weights for that exact vector."""
    todo = [int(i) for i, a in zip(L.ids, alive) if a and int(i) not in where]; have = list(where); n0 = len(have)
    K = [kfun(L.vec[i]) for i in todo]; two = np.array([int(not op and len(k) > 2 and any(k[2:])) for k in K])
    _, groups, value, _, depth = cheapest(schedule(np.array(todo, np.int64), np.zeros(len(todo)), two, [-i if where[i][1] else i for i in have], r, PAIRS.get(op, 0)) for r in range(trials))
    pos = {j: where[i][0] for j, i in enumerate(have)}; pr.products(groups, pos, value, lambda v: K[v - n0], op); pr.depth = max(getattr(pr, 'depth', 0), depth)
    for j, i in enumerate(todo): where[i] = (pos[n0 + j], bool(value[n0 + j] < 0)); assert abs(int(np.dot(np.array(L.vec[i], dtype=np.int64), L.w))) == i
    return where

def solve_real(freq, slack, stages, op, trials):
    """Schedule each stage in turn (later ones may use everything before them) and keep the cheapest of several runs.
    freq, slack: scaled integers.  Returns the frequencies that need a sin/cos and, per stage, (nodes, groups, value)."""
    freq = np.array(freq, np.int64); slack = np.array(slack); add = GROUP[PAIRS[op]] / 4; best = None
    for seed in range(trials):
        value, direct, plans, total, deep = {}, [], [], 0.0, 0
        for stage in stages:
            have = list(value); todo = [i for i in stage if i not in value]; ids = have + todo
            c, groups, val, own, depth = schedule(freq[todo], slack[todo], np.zeros(len(todo), int), [value[i] for i in have], seed, PAIRS[op], DIRECT + add)
            value.update((i, int(val[j])) for j, i in enumerate(ids)); direct += [ids[j] for j in own]; total += c; deep = max(deep, depth)
            plans.append([(cj, tw, ids[b], [(ids[v], ids[a]) for v, a in m]) for cj, tw, b, m in groups])
        if best is None or total < best[0]: best = total, direct, plans, value, deep
    return best[1:]

# ---------------------------------------------------------------- output
def q(x): return '0x%016x' % struct.unpack('<Q', struct.pack('<d', float(x)))[0]
def write(name, pre, pr, extra=()):
    pr.end()
    with open(OUT + name + '.inc', 'w') as fo:
        fo.write('/* Generated by tools/gen_tables.py from ERFA %s.c. Do not edit. */\n' % name)
        for lab, vals in list(pre) + [('K', pr.K)] + list(extra):
            fo.write('    .p2align 6\nTABLE erfasm_%s_%s\n' % (name, lab))
            for i in range(0, len(vals), 4): fo.write('    .quad ' + ', '.join(map(q, vals[i:i + 4])) + '\n')
        fo.write('    .p2align 6\nTABLE erfasm_%s_prog\n' % name)
        for i in range(0, len(pr.code), 16): fo.write('    .short ' + ', '.join(map(str, pr.code[i:i + 16])) + '\n')
    np.savez(OUT + '../../build/' + name + '.npz', K=np.array(pr.K), code=np.array(pr.code), np_=pr.next, **{l: np.array([float(x) for x in v]) for l, v in list(pre) + list(extra)})
    return '%-7s phasors %4d  segments %3d  longest chain %2d  tables %5.1f KB' % (name, pr.next, pr.segments, pr.depth, (len(pr.K) * 8 + len(pr.code) * 2) / 1024)

# ---------------------------------------------------------------- fundamental arguments
def split(x): hi = float(x); return hi, float(x - mpf(hi))                    # a constant to about 32 digits
QUARTER = {'arcsec': (324000.0, 0.0), 'rad': (float.fromhex('0x1.921fb54p+0'), float.fromhex('0x1.10b4611a62633p-30'))}      # quarter turn; the first part times 2^20 is exact
def arg(unit, *c):
    """An angle c0 + c1 t + c2 t^2 ... as the engine wants it: c4 c3 c2 c1(low digits) c0 | c1 | 1/quarter, -quarter, -its low digits, to radians.
    The engine takes whole quarter turns off c1*t without rounding, so the angle stays good to 1e-15 however large it is."""
    c = [mpf(x if isinstance(x, str) else repr(x)) for x in c] + [mpf(0)] * (5 - len(c)); hi, lo = QUARTER[unit]; turn = 4 * (mpf(hi) + mpf(lo))
    c1, c1low = split(c[1]); c0 = c[0] - turn * mp.nint(c[0] / turn)
    return [float(c[4]), float(c[3]), float(c[2]), c1low, float(c0), c1, float(4 / turn), -hi, -lo, float(mp.pi / 648000) if unit == 'arcsec' else 1.0]
def arc(*c): return arg('arcsec', *c)
def rad(*c): return arg('rad', *c)
FAL, FALP = arc(485868.249036, 1717915923.2178, 31.8792, 0.051635, -0.00024470), arc(1287104.793048, 129596581.0481, -0.5532, 0.000136, -0.00001149)
FAF, FAD = arc(335779.526232, 1739527262.8478, -12.7512, -0.001037, 0.00000417), arc(1072260.703692, 1602961601.2090, -6.3706, 0.006593, -0.00003169)
FAOM = arc(450160.398036, -6962890.5431, 7.4722, 0.007702, -0.00005939)
ME, VE, EA, MA = rad(4.402608842, 2608.7903141574), rad(3.176146697, 1021.3285546211), rad(1.753470314, 628.3075849991), rad(6.203480913, 334.0612426700)
JU, SA, UR, NE = rad(0.599546497, 52.9690962641), rad(0.874016757, 21.3299104960), rad(5.481293872, 7.4781598567), rad(5.311886287, 3.8133035638)
PA = rad(0, 0.024381750, 0.00000538691)
PRE = 4                                                                      # P[0..3] is the constant phasor (1, 0)
def pack(args): n = len(args[0]); args = args + [[0.0] * n] * (-len(args) % 4); return [args[g + j][k] for g in range(0, len(args), 4) for k in range(n) for j in range(4)], PRE + len(args)
def unit(n, k): return tuple(int(i == k) for i in range(n))
def collect(terms):
    d = {}
    for v, K in terms:
        v = tuple(v)
        if v < tuple(-x for x in v): v, K = tuple(-x for x in v), flip(K)
        d[v] = [x + y for x, y in zip(d.get(v, [0.0] * len(K)), K)]
    return d
def getter(d, lo, hi):
    z = [0.0] * (hi - lo)
    def g(v):
        if v in d: return d[v][lo:hi]
        w = tuple(-x for x in v); return flip(d[w][lo:hi]) if w in d else z
    return g
def lattice_list(L, where, d, lo, hi):
    g = getter(d, lo, hi); out = []
    for i, (p, m) in where.items():
        k = g(L.vec[i])
        if any(k): out.append((p, flip(k) if m else k))
    return sorted(out)
def start(L, first, n): w = {}; [w.__setitem__(L.have[k], (first + k, False)) for k in range(n)]; return w

def nut00a():
    pre, n0 = pack([FAL, arc(1287104.79305, 129596581.0481, -0.5532, 0.000136, -0.00001149), FAF, arc(1072260.70369, 1602961601.2090, -6.3706, 0.006593, -0.00003169), FAOM,
        rad(2.35555598, 8328.6914269554), rad(1.627905234, 8433.466158131), rad(5.198466741, 7771.3771468121), rad(2.18243920, -33.757045), ME, VE, EA, MA, JU, SA, UR, rad(5.321159000, 3.8127774000), PA])
    pr = Prog(n0); r = [list(map(float, x)) for x in rows('nut00a.c', 'xls', 11)]; assert len(r) == 678
    d = collect((map(int, x[:5]), [x[8], x[5], x[7], x[10], x[9], x[6]]) for x in r)                     # (ce sp)(cp se)(cet spt)
    L = Lattice(list(d), [unit(5, k) for k in range(5)], []); w = start(L, PRE, 5)
    pr.again(L4, lattice_list(L, w, d, 0, 4)); emit_lattice(L, L.best(1), pr, w, getter(d, 0, 4)); pr.flush(); pr.again(L2, lattice_list(L, w, d, 4, 6)); pr.flush()
    r = [list(map(float, x)) for x in rows('nut00a.c', 'xpl', 17)]; assert len(r) == 687
    d = collect((map(int, x[:13]), [x[16], x[13], x[14], x[15]]) for x in r)
    L = Lattice(list(d), [unit(13, k) for k in range(13)], [range(4), range(4, 12), [4, 5, 6], [5, 6], [6, 7], [7, 8, 9], [0, 1, 2, 3, 12], [8, 9, 10, 11]]); w = start(L, PRE + 5, 13)
    pr.again(L4, lattice_list(L, w, d, 0, 4)); emit_lattice(L, L.best(24), pr, w, getter(d, 0, 4)); pr.flush()
    return write('nut00a', [('args', pre)], pr)

def nut00b():
    pre, n0 = pack([arc(485868.249036, 1717915923.2178), arc(1287104.79305, 129596581.0481), arc(335779.526232, 1739527262.8478), arc(1072260.70369, 1602961601.2090), arc(450160.398036, -6962890.5431)])
    pr = Prog(n0); r = [list(map(float, x)) for x in rows('nut00b.c', 'x', 11)]; assert len(r) == 77
    d = collect((map(int, x[:5]), [x[8], x[5], x[7], x[10], x[9], x[6]]) for x in r); L = Lattice(list(d), [unit(5, k) for k in range(5)], [range(4), [2, 3, 4], [0, 3]]); w = start(L, PRE, 5)
    pr.again(L4, lattice_list(L, w, d, 0, 4)); emit_lattice(L, L.best(8), pr, w, getter(d, 0, 4)); pr.flush(); pr.again(L2, lattice_list(L, w, d, 4, 6)); pr.flush()
    return write('nut00b', [('args', pre)], pr)

def nut80():
    def turns(c1, n): return str(Decimal(c1) + n * 1296000)                   # the source keeps whole turns apart
    pre, n0 = pack([arc(485866.733, turns('715922.633', 1325), 31.310, 0.064), arc(1287099.804, turns('1292581.224', 99), -0.577, -0.012), arc(335778.877, turns('295263.137', 1342), -13.257, 0.011),
        arc(1072261.307, turns('1105601.328', 1236), -6.891, 0.019), arc(450160.280, turns('-482890.539', -5), 7.455, 0.008)])
    pr = Prog(n0); r = [list(map(float, x)) for x in rows('nut80.c', 'x', 9)]; assert len(r) == 106
    d = collect((map(int, x[:5]), [x[7], x[5], x[8], x[6]]) for x in r); L = Lattice(list(d), [unit(5, k) for k in range(5)], [range(4), [2, 3, 4], [0, 3]]); w = start(L, PRE, 5)
    pr.again(L2, lattice_list(L, w, d, 0, 2)); emit_lattice(L, L.best(8), pr, w, getter(d, 0, 2), S2); pr.flush(); pr.again(L2, lattice_list(L, w, d, 2, 4)); pr.flush()
    return write('nut80', [('args', pre)], pr)

def xy06():
    pre, n0 = pack([FAL, FALP, FAF, FAD, FAOM, ME, VE, EA, MA, JU, SA, UR, NE, PA]); pr = Prog(n0)
    ls = [tuple(map(int, x)) for x in rows('xy06.c', 'mfals', 5)]; pl = [tuple(map(int, x)) for x in rows('xy06.c', 'mfapl', 14)]; nc = list(map(int, flat('xy06.c', 'nc'))); a = list(map(float, flat('xy06.c', 'a')))
    assert (len(ls), len(pl), len(nc), len(a)) == (653, 656, 1309, 4755); nc.append(len(a) + 1)
    xy, sc, pt = [0, 1] * 10, [0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0], [0] * 4 + [1] * 4 + [2] * 4 + [3] * 4 + [4] * 4
    terms = []
    for i, v in enumerate([x + (0,) * 9 for x in ls] + pl):
        K = [0.0] * 20                                                                                    # per power: (Yc Xs)(Xc Ys)
        for j in range(nc[i + 1] - nc[i]): K[4 * pt[j] + {(0, 0): 1, (1, 1): 0, (0, 1): 2, (1, 0): 3}[(xy[j], sc[j])]] = a[nc[i] - 1 + j]
        terms.append((v, K))
    dl = collect((v[:5], K) for v, K in terms[:653]); L = Lattice(list(dl), [unit(5, k) for k in range(5)], []); w = start(L, PRE, 5)
    pr.again(L4, lattice_list(L, w, dl, 0, 4)); emit_lattice(L, L.best(1), pr, w, getter(dl, 0, 4))
    dp = collect(terms[653:]); wide = {L.vec[i] + (0,) * 9: pm for i, pm in w.items()}; have = [unit(14, k) for k in range(5, 14)] + list(wide)
    M = Lattice(list(dp), have, [range(5), range(5, 13), [5, 6, 7], [6, 7], [7, 8], [8, 9, 10], [0, 1, 2, 3, 4, 13], [9, 10, 11, 12]])
    v = {}
    for k in range(9): v[M.have[k]] = (PRE + 5 + k, False)
    for k, x in enumerate(wide): i = M.have[9 + k]; p, m = wide[x]; v[i] = (p, m ^ (M.vec[i] != x))
    r = {i: pm for i, pm in v.items() if M.vec[i] in dp or tuple(-y for y in M.vec[i]) in dp}; pr.again(L4, lattice_list(M, r, dp, 0, 4))
    emit_lattice(M, M.best(6), pr, v, getter(dp, 0, 4)); pr.flush()
    for p in range(1, 5): pr.again(L4, sorted(lattice_list(L, w, dl, 4 * p, 4 * p + 4) + lattice_list(M, v, dp, 4 * p, 4 * p + 4))); pr.flush()
    return write('xy06', [('args', pre)], pr)

def cio(name):
    pre, n0 = pack([FAL, FALP, FAF, FAD, FAOM, VE, EA, PA]); pr = Prog(n0); terms = []
    for p in range(5):
        for x in rows(name + '.c', 's%d' % p, 10): K = [0.0] * 10; K[2 * p], K[2 * p + 1] = float(x[9]), float(x[8]); terms.append((map(int, x[:8]), K))
    d = collect(terms); L = Lattice(list(d), [unit(8, k) for k in range(8)], [range(5), [2, 3, 4], [2, 3], [0, 2, 3], [0, 2], [5, 6], [0, 3]]); w = start(L, PRE, 8)
    pr.again(L2, lattice_list(L, w, d, 0, 2)); emit_lattice(L, L.best(8), pr, w, getter(d, 0, 2), S2); pr.flush(); pr.again(L8, lattice_list(L, w, d, 2, 10)); pr.flush()
    return write(name, [('args', pre)], pr, [('sp', [float(x) for x in flat(name + '.c', 'sp')])])
def s06(): return cio('s06')
def s00(): return cio('s00')

def cs(a, b): return mpf(a) * mp.cos(mpf(b)), mpf(a) * mp.sin(mpf(b))
def direct_table(fr, direct, SC):
    """Frequencies that get their own sin/cos, in rows of four: the constants, then their low digits."""
    c = [split(mpf(fr[i]) / SC) for i in direct]; c += [(0.0, 0.0)] * (-len(c) % 4)
    return [c[g + j][k] for g in range(0, len(c), 4) for k in (0, 1) for j in range(4)], {i: PRE + k for k, i in enumerate(direct)}, PRE + len(c)

def epv00():
    SC, F = 10**15, {}
    for n in [e + p + x for e in 'es' for p in '012' for x in 'xyz']:
        for A, B, C in rows('epv00.c', n, 3): F.setdefault(int(Decimal(C) * SC), {})[n] = (A, B)
    fr = sorted(k for k in F if k); amp = [max(abs(float(A)) * 100.0**int(n[1]) for n, (A, B) in F[k].items()) * max(1.0, k / SC / 6.283) for k in fr]
    lim = [min(1e-17 / (x * 100.0), 3e-10) * SC for x in amp]; isE = [any(n[0] == 'e' for n in F[k]) for k in fr]
    direct, plans, value, depth = solve_real(fr, lim, [[i for i in range(len(fr)) if isE[i]], list(range(len(fr)))], S8, 10)
    pre, where, n0 = direct_table(fr, direct, SC); pr = Prog(n0); pr.depth = depth; where[-1] = 0; value[-1] = 0
    def kv(i, n):                                                                                        # position and velocity weights for one series
        k = 0 if i < 0 else fr[i]
        if n not in F.get(k, {}): return [0.0] * 4
        c, s = cs(*F[k][n]); w = mpf(k) / SC; return [float(c), float(-s), float(-w * s), float(-w * c)]
    def lst(op, names, only=None):
        out = []
        for i, p in where.items():
            if only is not None and i not in only: continue
            K = [x for n in names for x in kv(i, n)]
            if any(K): out.append((p, flip(K) if value[i] < 0 else K))
        pr.again(op, out)
    for e, groups in zip('es', plans):
        pr.products(groups, where, value, lambda i: kv(i, e + '0x') + kv(i, e + '0y'), S8); made = {v for g in groups for v, _ in g[3]}
        lst(L8, [e + '0x', e + '0y'], set(where) - made); pr.flush(); lst(L4, [e + '0z']); pr.flush()
        for p in '12': lst(L8, [e + p + 'x', e + p + 'y']); pr.flush(); lst(L4, [e + p + 'z']); pr.flush()
    return write('epv00', [('freq', pre)], pr) + '  direct sin/cos %d of %d' % (len(direct), len(fr))

def dtdb():
    SC, F = 10**12, {}; r = rows('dtdb.c', 'fairhd', 3); assert len(r) == 787
    r = [(A, B, C, 0 if j < 474 else 1 if j < 679 else 2 if j < 764 else 3 if j < 784 else 4) for j, (A, B, C) in enumerate(r)]
    r += [('0.00065e-6', '6069.776754', '4.021194', 0), ('0.00033e-6', '213.299095', '5.543132', 0), ('-0.00196e-6', '6208.294251', '5.696701', 0), ('-0.00173e-6', '74.781599', '2.435900', 0)]
    for A, B, C, p in r:
        c, s = cs(A, C); k = int(Decimal(B) * SC); K = F.setdefault(abs(k), [mpf(0)] * 10); K[2 * p] += s; K[2 * p + 1] += c if k >= 0 else -c   # sin(-x) = -sin(x)
    fr = sorted(k for k in F if k); amp = [max(float(mp.hypot(F[k][2 * p], F[k][2 * p + 1])) * 0.1**p for p in range(5)) for k in fr]
    lim = [min(1e-19 / (x * 0.1), 3e-9) * SC for x in amp]; direct, (groups,), value, depth = solve_real(fr, lim, [list(range(len(fr)))], S2, 10)
    pre, where, n0 = direct_table(fr, direct, SC); pr = Prog(n0); pr.depth = depth; where[-1] = 0; value[-1] = 0
    def kk(i, lo, hi): return [float(x) for x in F.get(0 if i < 0 else fr[i], [0.0] * 10)[lo:hi]]
    def lst(op, lo, hi, only=None): pr.again(op, [(p, flip(kk(i, lo, hi)) if value[i] < 0 else kk(i, lo, hi)) for i, p in where.items() if (only is None or i in only) and any(kk(i, lo, hi))])
    pr.products(groups, where, value, lambda i: kk(i, 0, 2), S2); lst(L2, 0, 2, set(where) - {v for g in groups for v, _ in g[3]}); pr.flush()
    lst(L2, 2, 4); pr.flush(); lst(L2, 4, 6); pr.flush(); lst(L4, 6, 10); pr.flush()
    return write('dtdb', [('freq', pre)], pr) + '  direct sin/cos %d of %d' % (len(direct), len(fr))

def dtopo():
    """Topocentric part of dtdb: 10 terms in (local solar time, Sun, Sun anomaly, Moon elongation, Jupiter, Saturn)."""
    def deg(c0, c1): return arc(str(Decimal(c0) * 3600), c1)                   # degrees at t = 0, arcseconds per millennium
    pre, _ = pack([deg('280.46645683', 1296027711.03429), deg('357.52910918', 1295965810.481), deg('297.85019547', 16029616012.090), deg('34.35151874', 109306899.89453), deg('50.07744430', 44046398.47038)])
    T = [((1, 1, 0, 0, 0, -1), 0.00029e-10, 0), ((1, 0, -2, 0, 0, 0), 0.00100e-10, 0), ((1, 0, 0, -1, 0, 0), 0.00133e-10, 0), ((1, 1, 0, 0, -1, 0), 0.00133e-10, 0), ((1, 2, 1, 0, 0, 0), -0.00229e-10, 0),
         ((0, 1, 1, 0, 0, 0), 0, -0.02200e-10), ((1, 0, -1, 0, 0, 0), 0.05312e-10, 0), ((1, 2, 0, 0, 0, 0), -0.13677e-10, 0), ((0, 1, 0, 0, 0, 0), 0, -1.31840e-10), ((1, 0, 0, 0, 0, 0), 3.17679e-10, 0)]
    d = collect((v, [c, s_]) for v, s_, c in T); pr = Prog(PRE + 12); L = Lattice(list(d), [unit(6, k) for k in range(6)], [[0, 1], [1, 2], [0, 2]])
    w = {L.have[0]: (PRE, False)}; [w.__setitem__(L.have[1 + k], (PRE + 4 + k, False)) for k in range(5)]
    pr.again(L2, lattice_list(L, w, d, 0, 2)); emit_lattice(L, L.best(8), pr, w, getter(d, 0, 2), S2); pr.flush()
    return write('dtopo', [('args', pre)], pr)

ALL = [xy06, epv00, dtdb, dtopo, nut00a, nut00b, nut80, s06, s00]
def run(i): t = time.time(); r = ALL[i](); return '%s  (%.1fs)' % (r, time.time() - t)
if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True); os.makedirs(OUT + '../../build', exist_ok=True)
    pick = [i for i, f in enumerate(ALL) if len(sys.argv) < 2 or f.__name__ in sys.argv[1:]]
    with ProcessPoolExecutor(6) as ex:
        for x in ex.map(run, pick): print(x)
    with open(OUT + 'sizes.h', 'w') as fo:                                     # phasor counts, and groups of four direct frequencies
        fo.write('/* Generated by tools/gen_tables.py. Do not edit. */\n')
        for f in ALL:
            z = np.load(OUT + '../../build/' + f.__name__ + '.npz'); n = f.__name__.upper(); fo.write('#define %s_NP %d\n' % (n, z['np_']))
            if 'freq' in z: fo.write('#define %s_NF %d\n' % (n, len(z['freq']) // 8))
