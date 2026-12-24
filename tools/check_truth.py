#!/usr/bin/env python3
"""How far is each code from the exact answer?

Sums every series with 50-digit arithmetic, straight from the coefficients in ERFA's C source, and measures
the error of the original C and of the assembly at the same dates.  Usage: check_truth.py liberfa [dates]
"""
import ctypes, os, re, sys, random
from concurrent.futures import ProcessPoolExecutor
from mpmath import mp, mpf, cos, sin
mp.dps = 50
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../vendor/erfa/src/')
NUM = r'[-+]?\s*(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?'

def rows(f, name, n, conv=mpf):
    s = re.sub(r'/\*.*?\*/', '', open(SRC + f).read(), flags=re.S); m = re.search(r'\b' + name + r'\s*(\[[^\]]*\]\s*)*=\s*\{', s); i, d = m.end(), 1
    j = i
    while d: d += {'{': 1, '}': -1}.get(s[j], 0); j += 1
    v = [conv(x.replace(' ', '')) for x in re.findall(NUM, s[i:j - 1])]; assert len(v) % n == 0; return [v[k:k + n] for k in range(0, len(v), n)]

AS = mpf('4.848136811095359935899141e-6'); D2R = mpf('1.745329251994329576923691e-2'); TWOPI = mpf('6.283185307179586476925287')
def horner(t, *c):
    r = mpf(0)
    for x in reversed(c): r = r * t + mpf(x)
    return r
def arc(t, *c): return horner(t, *c) * AS
def fal(t): return arc(t, '485868.249036', '1717915923.2178', '31.8792', '0.051635', '-0.00024470')
def falp(t): return arc(t, '1287104.793048', '129596581.0481', '-0.5532', '0.000136', '-0.00001149')
def faf(t): return arc(t, '335779.526232', '1739527262.8478', '-12.7512', '-0.001037', '0.00000417')
def fad(t): return arc(t, '1072260.703692', '1602961601.2090', '-6.3706', '0.006593', '-0.00003169')
def faom(t): return arc(t, '450160.398036', '-6962890.5431', '7.4722', '0.007702', '-0.00005939')
def planets(t): return [horner(t, *c) for c in (('4.402608842', '2608.7903141574'), ('3.176146697', '1021.3285546211'), ('1.753470314', '628.3075849991'), ('6.203480913', '334.0612426700'),
    ('0.599546497', '52.9690962641'), ('0.874016757', '21.3299104960'), ('5.481293872', '7.4781598567'), ('5.311886287', '3.8133035638'), ('0', '0.024381750', '0.00000538691'))]
def dot(a, b): return sum((x * y for x, y in zip(a, b) if x), mpf(0))

def nut00a(t):
    L = [fal(t), arc(t, '1287104.79305', '129596581.0481', '-0.5532', '0.000136', '-0.00001149'), faf(t), arc(t, '1072260.70369', '1602961601.2090', '-6.3706', '0.006593', '-0.00003169'), faom(t)]
    dp = de = mpf(0)
    for *n, sp, spt, cp, ce, cet, se in rows('nut00a.c', 'xls', 11):
        x = dot(n, L); s, c = sin(x), cos(x); dp += (sp + spt * t) * s + cp * c; de += (ce + cet * t) * c + se * s
    P = planets(t); A = [horner(t, *c) for c in (('2.35555598', '8328.6914269554'), ('1.627905234', '8433.466158131'), ('5.198466741', '7771.3771468121'), ('2.18243920', '-33.757045'))] + P[:7] + [horner(t, '5.321159000', '3.8127774000')] + P[8:]
    for *n, sp, cp, se, ce in rows('nut00a.c', 'xpl', 17): x = dot(n, A); s, c = sin(x), cos(x); dp += sp * s + cp * c; de += se * s + ce * c
    return [dp * AS / 10**7, de * AS / 10**7]
def nut00b(t):
    L = [arc(t, *c) for c in (('485868.249036', '1717915923.2178'), ('1287104.79305', '129596581.0481'), ('335779.526232', '1739527262.8478'), ('1072260.70369', '1602961601.2090'), ('450160.398036', '-6962890.5431'))]; dp = de = mpf(0)
    for *n, ps, pst, pc, ec, ect, es in rows('nut00b.c', 'x', 11): x = dot(n, L); s, c = sin(x), cos(x); dp += (ps + pst * t) * s + pc * c; de += (ec + ect * t) * c + es * s
    return [dp * AS / 10**7 - mpf('0.135') / 1000 * AS, de * AS / 10**7 + mpf('0.388') / 1000 * AS]
def nut80(t):
    T = 1296000
    L = [arc(t, '485866.733', mpf('715922.633') + 1325 * T, '31.310', '0.064'), arc(t, '1287099.804', mpf('1292581.224') + 99 * T, '-0.577', '-0.012'), arc(t, '335778.877', mpf('295263.137') + 1342 * T, '-13.257', '0.011'),
         arc(t, '1072261.307', mpf('1105601.328') + 1236 * T, '-6.891', '0.019'), arc(t, '450160.280', mpf('-482890.539') - 5 * T, '7.455', '0.008')]; dp = de = mpf(0)
    for *n, sp, spt, ce, cet in rows('nut80.c', 'x', 9): x = dot(n, L); dp += (sp + spt * t) * sin(x); de += (ce + cet * t) * cos(x)
    return [dp * AS / 10**4, de * AS / 10**4]
def xy06(t):
    A = [fal(t), falp(t), faf(t), fad(t), faom(t)] + planets(t); ls = rows('xy06.c', 'mfals', 5); pl = rows('xy06.c', 'mfapl', 14); nc = [int(x[0]) for x in rows('xy06.c', 'nc', 1)]; a = [x[0] for x in rows('xy06.c', 'a', 1)]; nc.append(len(a) + 1)
    xy, sc, pt = [0, 1] * 10, [0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0], [p for p in range(5) for _ in range(4)]; r = [mpf(0)] * 2
    for i, n in enumerate(ls + pl):
        x = dot(n, A); f = (sin(x), cos(x))
        for j in range(nc[i + 1] - nc[i]): r[xy[j]] += a[nc[i] - 1 + j] * f[sc[j]] * t**pt[j]
    return [(horner(t, *c) + s / 10**6) * AS for c, s in zip((('-0.016617', '2004.191898', '-0.4297829', '-0.19861834', '0.000007578', '0.0000059285'), ('-0.006951', '-0.025896', '-22.4072747', '0.00190059', '0.001112526', '0.0000001358')), r)]
def cio(name, t):
    P = planets(t); A = [fal(t), falp(t), faf(t), fad(t), faom(t), P[1], P[2], P[8]]; w = [x[0] for x in rows(name + '.c', 'sp', 1)]
    for p in range(5):
        for *n, s, c in rows(name + '.c', 's%d' % p, 10): x = dot(n, A); w[p] += s * sin(x) + c * cos(x)
    return [horner(t, *w) * AS]
def s06(t): return cio('s06', t)
def s00(t): return cio('s00', t)
def epv00(t):
    r = {}
    for b in 'es':
        for k in 'xyz':
            p = v = mpf(0)
            for n in range(3):
                for A, B, C in rows('epv00.c', b + str(n) + k, 3):
                    x = B + C * t; c, s = cos(x), sin(x); p += A * t**n * c; v += A * ((n * t**(n - 1) if n else 0) * c - t**n * C * s)
            r[b + k] = p, v / mpf('365.25')
    M = [[mpf(1), mpf('0.000000211284'), mpf('-0.000000091603')], [mpf('-0.000000230286'), mpf('0.917482137087'), mpf('-0.397776982902')], [mpf(0), mpf('0.397776982902'), mpf('0.917482137087')]]; out = []
    for add in (0, 1):
        for d in (0, 1): q = [r['e' + k][d] + add * r['s' + k][d] for k in 'xyz']; out += [dot(row, q) for row in M]
    return out
UT, EL, U, V = 0.3, 1.2, 5000.0, 3000.0
def dtdb(t):
    w = t / 3600; ts = mpf(UT) * TWOPI + mpf(EL); L, M, D, J, S = [(mpf(a) + mpf(b) * w) * D2R for a, b in (('280.46645683', '1296027711.03429'), ('357.52910918', '1295965810.481'), ('297.85019547', '16029616012.090'), ('34.35151874', '109306899.89453'), ('50.07744430', '44046398.47038'))]
    r = sum(mpf(c) * V * cos(x) for c, x in (('-0.02200e-10', L + M), ('-1.31840e-10', L))) + sum(mpf(c) * U * sin(x) for c, x in (('0.00029e-10', ts + L - S), ('0.00100e-10', ts - 2 * M), ('0.00133e-10', ts - D),
        ('0.00133e-10', ts + L - J), ('-0.00229e-10', ts + 2 * L + M), ('0.05312e-10', ts - M), ('-0.13677e-10', ts + 2 * L), ('3.17679e-10', ts)))
    for j, (A, B, C) in enumerate(rows('dtdb.c', 'fairhd', 3)): r += A * sin(B * t + C) * t**(0 if j < 474 else 1 if j < 679 else 2 if j < 764 else 3 if j < 784 else 4)
    for A, B, C in (('0.00065e-6', '6069.776754', '4.021194'), ('0.00033e-6', '213.299095', '5.543132'), ('-0.00196e-6', '6208.294251', '5.696701'), ('-0.00173e-6', '74.781599', '2.435900')): r += mpf(A) * sin(mpf(B) * t + mpf(C))
    return [r + mpf('0.03638e-6') * t * t]

FUN = {'nut00a': (nut00a, 36525.0, 'rad'), 'nut00b': (nut00b, 36525.0, 'rad'), 'nut80': (nut80, 36525.0, 'rad'), 'xy06': (xy06, 36525.0, 'rad'), 's06': (s06, 36525.0, 'rad'), 's00': (s00, 36525.0, 'rad'), 'epv00': (epv00, 365.25, 'au, au/d'), 'dtdb': (dtdb, 365250.0, 's')}
D = ctypes.c_double
def call(lib, name, suffix, d):
    f = getattr(lib, 'era' + name[0].upper() + name[1:] + suffix)
    if name in ('nut00a', 'nut00b', 'nut80', 'xy06'): a, b = D(), D(); f.argtypes = [D, D, ctypes.c_void_p, ctypes.c_void_p]; f(2451545.0, d, ctypes.byref(a), ctypes.byref(b)); return [a.value, b.value]
    if name in ('s06', 's00'): f.restype = D; f.argtypes = [D] * 4; return [f(2451545.0, d, 0.0, 0.0)]
    if name == 'dtdb': f.restype = D; f.argtypes = [D] * 6; return [f(2451545.0, d, UT, EL, U, V)]
    h, b = (D * 6)(), (D * 6)(); f.argtypes = [D, D, ctypes.c_void_p, ctypes.c_void_p]; f(2451545.0, d, h, b); return list(h) + list(b)
def one(job):
    path, name, d = job; lib = ctypes.CDLL(path); fn, unit, _ = FUN[name]; true = fn(mpf(d / unit))              # the same rounded t both codes compute
    return name, [[float(abs(mpf(x) - y)) for x, y in zip(call(lib, name, s, d), true)] for s in ('_c', '')]
if __name__ == '__main__':
    path = os.path.abspath(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 40; rng = random.Random(5); bad = 0
    jobs = [(path, f, rng.uniform(-36525, 36525)) for f in FUN for _ in range(n)]; got = {f: ([], []) for f in FUN}
    with ProcessPoolExecutor(8) as ex:
        for name, (c, a) in ex.map(one, jobs, chunksize=4): got[name][0].append(c); got[name][1].append(a)
    print('largest error over %d random dates within 100 years of 2000, against 50-digit arithmetic\n%-9s %14s %14s   %s' % (n, 'function', 'original C', 'assembly', 'unit'))
    for f, (c, a) in got.items():
        parts = [(f, slice(None))] if f != 'epv00' else [('epv00 pos', [0, 1, 2, 6, 7, 8]), ('epv00 vel', [3, 4, 5, 9, 10, 11])]
        for label, idx in parts:
            pick = lambda q: max(max(r[i] for i in (range(len(r)) if isinstance(idx, slice) else idx)) for r in q); ec, ea = pick(c), pick(a); bad += ea > 1.5 * ec
            print('%-9s %14.1e %14.1e   %s%s' % (label, ec, ea, FUN[f][2], '' if ea <= 1.5 * ec else '   LESS ACCURATE'))
    sys.exit(bad != 0)
