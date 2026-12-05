#!/usr/bin/env python3
"""
One state at every length  (Part F of 05oz/certify: mps-certificates/object.json)

The matrix-product state  psi_L(s_1..s_L) = Tr(A^{s_1} ... A^{s_L})  with
A0 = [[1,0],[0,-1]], A1 = [[-2,-1],[1,0]]  exists at every chain length L.

COMPUTED (layout).  A configuration of a periodic chain is a word s_1..s_L; read as
a binary number k (s_1 most significant) it is put at angle 2*pi*k/(2^L - 1).
Shifting the chain by one site doubles the angle, so every length lives on the same
circle and translation invariance is invariance under angle doubling.  The all-ones
word would land on angle 0 with the all-zeros word; it is put at the end of the
circle, just below 2*pi, so both are drawn.

COMPUTED (heights).  Every amplitude for L = 1..LMAX, exact integers.  The stick
at a word goes from 0 to asinh(amplitude / 2^(L/2)): up if positive, down if not.

CHECKED here, in exact integer arithmetic (the script stops if one fails):
  - the certificate identity (6) of the note, 16 equations (the matrix-product-
    ansatz mechanism of Derrida, Evans, Hakim and Pasquier, 1993, in the
    eigenstate form of Gehrmann and Essler, arXiv:2605.03020, Eq. (10); the
    technique is theirs, not this program's);
  - E = A0(x)A0 + A1(x)A1 satisfies E^3 = 4 E^2, Tr E = 4, Tr E^2 = 16, hence
    sum of amplitude^2 = Tr E^L = 4^L at EVERY L >= 1 (the note reports L = 3..9);
  - for L <= LMAX directly: sum of squares = 4^L, every amplitude even, unchanged
    by a one-site shift (angle doubling) and by reversing the chain;
  - the Born weight of the first n sites is the same at every L >= n+2, i.e. the
    total squared amplitude on any arc between neighbouring multiples of 2*pi/2^n
    is the same fraction of 4^L at every such length;
  - H psi_L = 0 by dense integer substitution for L = 3..14;
  - the vectorised amplitudes against a plain-Python recomputation for L <= 10.
The proof that H psi_L = 0 at every L is the note's, not this script's.

CHOSEN.  asinh for the height; the ring radius (1.734 x the tallest stick); the camera
(40 degrees above the ring, angle 0 nearest); colours (gold = short chains to
cyan = long); every length carries the same total light (a stick at length L
weighs 2^-L); brightness is logarithmic in the summed weight and the hue is the
weighted mix; a stick's tip weighs 3 extra.  Pictures are floating point; the
integers are exact.

Writes  pieces/doubling.png  doubling_flat.png  doubling.svg  doubling.mp4
        doubling.html  doubling.txt
Needs python3 + numpy; ffmpeg for the film.
"""
import argparse, math, os, shutil, struct, subprocess, sys, time, zlib
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--lmax', type=int, default=20)
ap.add_argument('--size', type=int, default=2400, help='still, pixels')
ap.add_argument('--film-size', type=int, default=1080)
ap.add_argument('--page-lmax', type=int, default=18)
ap.add_argument('--no-film', action='store_true')
args = ap.parse_args()
LMAX = max(4, min(22, args.lmax))

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, '..', 'pieces'))
os.makedirs(OUT, exist_ok=True)

def shown(path):
    return os.path.relpath(path, os.path.dirname(OUT))

T0 = time.time()
LOG = []

def say(s=''):
    print(s, flush=True)
    LOG.append(s)

def check(name, ok):
    say(('[ok]   ' if ok else '[FAIL] ') + name)
    if not ok:
        sys.exit('check failed: ' + name)

# ----------------------------------------------------------------- exact part
I2 = np.array([[1, 0], [0, 1]], dtype=np.int64)
X = np.array([[0, 1], [1, 0]], dtype=np.int64)
Z = np.array([[1, 0], [0, -1]], dtype=np.int64)
A = (np.array([[1, 0], [0, -1]], dtype=np.int64), np.array([[-2, -1], [1, 0]], dtype=np.int64))
C = (np.array([[-2, 1], [1, -2]], dtype=np.int64), np.array([[3, 2], [0, -1]], dtype=np.int64))
hb = -np.kron(I2 + X, X + Z)                      # bond operator, rows/cols |00>,|01>,|10>,|11>

say('One state at every length: exact checks')
ok = True
for u in (0, 1):
    for v in (0, 1):
        lhs = np.zeros((2, 2), dtype=np.int64)
        for s in (0, 1):
            for t in (0, 1):
                lhs += hb[2 * u + v, 2 * s + t] * (A[s] @ A[t])
        ok &= np.array_equal(lhs, C[u] @ A[v] - A[u] @ C[v])
check('certificate identity (6): sum h A A = C A - A C, 16 equations', bool(ok))

E = np.kron(A[0], A[0]) + np.kron(A[1], A[1])
E2 = E @ E
check('E^3 = 4 E^2, Tr E = 4, Tr E^2 = 16  =>  sum of amplitude^2 = 4^L at every L >= 1',
      np.array_equal(E2 @ E, 4 * E2) and int(np.trace(E)) == 4 and int(np.trace(E2)) == 16)
say('       rank of E^2 = %d' % np.linalg.matrix_rank(E2.astype(float)))

def amplitudes(lmax):
    M = np.array([[1, 0, 0, 1]], dtype=np.int64)  # all products for words of length n: m00 m01 m10 m11
    out = [None]
    for L in range(1, lmax + 1):
        N = np.empty((2 * len(M), 4), dtype=np.int64)
        for s in (0, 1):
            (a, b), (c, d) = A[s].tolist()
            N[s::2, 0] = M[:, 0] * a + M[:, 1] * c
            N[s::2, 1] = M[:, 0] * b + M[:, 1] * d
            N[s::2, 2] = M[:, 2] * a + M[:, 3] * c
            N[s::2, 3] = M[:, 2] * b + M[:, 3] * d
        M = N
        out.append(M[:, 0] + M[:, 3])
    return out

amps = amplitudes(LMAX)

def direct(L):                                    # independent path: plain Python integers
    out = []
    for k in range(1 << L):
        m = (1, 0, 0, 1)
        for i in range(L):
            (a, b), (c, d) = A[(k >> (L - 1 - i)) & 1].tolist()
            m = (m[0] * a + m[1] * c, m[0] * b + m[1] * d, m[2] * a + m[3] * c, m[2] * b + m[3] * d)
        out.append(m[0] + m[3])
    return out

check('amplitudes agree with a plain-Python recomputation, L = 1..10',
      all(amps[L].tolist() == direct(L) for L in range(1, 11)))

def bitrev(L):
    k = np.arange(1 << L, dtype=np.int64)
    r = np.zeros_like(k)
    for i in range(L):
        r |= ((k >> i) & 1) << (L - 1 - i)
    return r

ok_norm = ok_even = ok_shift = ok_rev = True
for L in range(1, LMAX + 1):
    a = amps[L]
    ok_norm &= int((a * a).sum()) == 4 ** L
    ok_even &= not bool((a & 1).any())
    mod = (1 << L) - 1
    k = np.arange(mod, dtype=np.int64)
    ok_shift &= np.array_equal(a[:mod], a[(2 * k) % mod])
    ok_rev &= np.array_equal(a, a[bitrev(L)])
check('sum of amplitude^2 = 4^L, L = 1..%d' % LMAX, bool(ok_norm))
check('every amplitude is even, L = 1..%d' % LMAX, bool(ok_even))
check('amplitudes unchanged by a one-site shift = angle doubling, L = 1..%d' % LMAX, bool(ok_shift))
check('amplitudes unchanged by reversing the chain, L = 1..%d' % LMAX, bool(ok_rev))

ok = True
NARC = min(LMAX - 3, 10)
for n in range(1, NARC + 1):
    base = (amps[n + 2] ** 2).reshape(1 << n, -1).sum(axis=1)
    for L in range(n + 3, LMAX + 1):
        ok &= np.array_equal((amps[L] ** 2).reshape(1 << n, -1).sum(axis=1), base * 4 ** (L - n - 2))
check('weight of each of the 2^n dyadic arcs is the same fraction of 4^L at every L >= n+2 '
      '(n = 1..%d, L <= %d)' % (NARC, LMAX), bool(ok))

def H_psi(a, L):
    psi = a.reshape((2,) * L)
    out = np.zeros_like(psi)
    for i in range(L):
        j = (i + 1) % L
        T = np.moveaxis(psi, (i, j), (0, 1)).reshape(4, -1)
        out += np.moveaxis((hb @ T).reshape((2, 2) + (2,) * (L - 2)), (0, 1), (i, j))
    return out

LH = min(14, LMAX)
check('H psi_L = 0 by dense integer substitution, L = 3..%d' % LH,
      all(not H_psi(amps[L], L).any() for L in range(3, LH + 1)))

say('')
say('  L       words     zeros   max|a|  max|a|^(1/L)  max|a|/2^(L/2)  median|a|/2^(L/2)  a word with max|a|')
for L in range(1, LMAX + 1):
    a = np.abs(amps[L])
    km = int(a.argmax())
    say('%3d %11d %9d %8d  %12.5f  %14.4f  %17.4f  %s' % (
        L, a.size, int((a == 0).sum()), int(a[km]), float(a[km]) ** (1.0 / L),
        a[km] / 2 ** (L / 2), float(np.median(a)) / 2 ** (L / 2), format(km, '0%db' % L)))
say('  (golden ratio = 1.61803, sqrt 2 = 1.41421)')
NTOT = 2 ** (LMAX + 1) - 2
say('  %d amplitudes in all' % NTOT)

# ------------------------------------------------------------- the sticks
STOPS = np.array([[1.00, 0.72, 0.25], [1.00, 0.38, 0.22], [0.85, 0.25, 0.65],
                  [0.50, 0.35, 1.00], [0.20, 0.62, 1.00], [0.35, 0.95, 0.85]])
TIPW, KAPPA, GAMMA = 3.0, 4.0, 1.3
VREF = 2.0 ** (LMAX - 2)

def pal(t):
    x = t * (len(STOPS) - 1)
    i = min(int(x), len(STOPS) - 2)
    return STOPS[i] * (1 - (x - i)) + STOPS[i + 1] * (x - i)

off = [0, 0]
TH, ZF, W = [], [], []
for L in range(1, LMAX + 1):
    n = 1 << L
    th = np.arange(n, dtype=np.float64) / max(n - 1, 1)
    th[-1] = 1.0 - 1e-9                           # the all-ones word: end of the circle
    TH.append(th)
    ZF.append(np.arcsinh(amps[L] / 2.0 ** (L / 2)))
    W.append(np.tile(pal((L - 1) / (LMAX - 1)) * 2.0 ** (LMAX - L), (n, 1)))
    off.append(off[-1] + n)
TH = np.concatenate(TH); ZF = np.concatenate(ZF); W = np.concatenate(W)
ZMAX = 1.02 * float(np.abs(ZF).max())
ZF /= ZMAX
RAD = 1.7 * ZMAX
say('  tallest stick asinh = %.4f; ring radius %.4f' % (ZMAX / 1.02, RAD))

def rows_of(NZ):
    half = (NZ - 1) // 2
    return np.rint(ZF * half).astype(np.int64) + half

def texture(th, zr, w, q, NZ, NB):
    """Unrolled ring, NZ heights x NB angles: summed weight of the sticks through each
    cell (+TIPW at tips), with every angle multiplied by q."""
    half = (NZ - 1) // 2
    tb = np.floor(((th * q) % 1.0) * NB).astype(np.int64)
    np.minimum(tb, NB - 1, out=tb)
    idx = zr * NB + tb
    tex = np.empty((NZ, NB, 3), dtype=np.float32)
    for c in range(3):
        T = np.bincount(idx, weights=w[:, c], minlength=NZ * NB).reshape(NZ, NB)
        S = np.empty_like(T)
        S[half:] = np.cumsum(T[half:][::-1], axis=0)[::-1]
        S[:half] = np.cumsum(T[:half], axis=0)
        S[half] = T.sum(axis=0)
        tex[:, :, c] = S + TIPW * T
    return tex

def display(acc):
    """(n,3) summed light -> display values, in place: log in the brightest channel, hue kept."""
    lum = acc.max(axis=1)
    d = np.log1p(KAPPA * lum) / math.log1p(KAPPA * VREF)
    np.clip(d, 0.0, 1.0, out=d)
    d **= 1.0 / GAMMA
    d /= np.maximum(lum, 1e-30)
    acc *= d[:, None]
    return acc

class View:
    """Pinhole camera looking at the ring; each pixel's ray meets the cylinder twice."""
    def __init__(self, H, ss, NZ, elev=40.0):
        self.H, self.ss, self.Hi = H, ss, H * ss
        Hi = self.Hi
        half = (NZ - 1) // 2
        self.se, self.ce = math.sin(math.radians(elev)), math.cos(math.radians(elev))
        se, ce = self.se, self.ce
        self.d = 6.0 * RAD
        cy, cz = self.d * se, self.d * ce
        ps = np.linspace(0, 2 * np.pi, 721)
        m = 0.0
        for y in (-ZMAX, ZMAX):
            dep = self.d - y * se - RAD * np.cos(ps) * ce
            m = max(m, float(np.abs(RAD * np.sin(ps) / dep).max()),
                    float(np.abs((y * ce - RAD * np.cos(ps) * se) / dep).max()))
        self.F = F = 0.47 * Hi / m
        xs = np.arange(Hi) + 0.5 - Hi / 2
        cols = np.arange(Hi, dtype=np.int64)[None, :]
        hits = ([], [])
        for r0 in range(0, Hi, 240):
            rows = np.arange(r0, min(Hi, r0 + 240))
            ys = (Hi / 2 - (rows + 0.5))[:, None]
            Dy = -F * se + ys * ce
            Dz = -F * ce - ys * se
            a = xs[None, :] ** 2 + Dz ** 2
            b = cz * Dz
            disc = b * b - a * (cz * cz - RAD * RAD)
            okd = disc > 0
            sq = np.sqrt(np.where(okd, disc, 0.0))
            flat = rows[:, None].astype(np.int64) * Hi + cols
            for n, sgn in enumerate((-1.0, 1.0)):
                t = (-b + sgn * sq) / a
                Py = cy + t * Dy
                msk = okd & (np.abs(Py) <= ZMAX)
                Px = (t * xs[None, :])[msk]
                Pz = (cz + t * Dz)[msk]
                u = (np.arctan2(Px, Pz) / (2 * np.pi)) % 1.0
                zr = np.rint(Py[msk] / ZMAX * half).astype(np.int32) + half
                hits[n].append((flat[msk].astype(np.int32), u.astype(np.float32), zr))
        self.hits = [tuple(np.concatenate([h[i] for h in hs]) for i in range(3)) for hs in hits]

    def project(self, P):
        x, y, z = P
        dep = self.d - y * self.se - z * self.ce
        f = self.F / self.ss
        return self.H / 2 + f * x / dep, self.H / 2 - f * (y * self.ce - z * self.se) / dep

    def render(self, tex, alpha=0.0):
        NB = tex.shape[1]
        acc = np.zeros((self.Hi * self.Hi, 3), dtype=np.float32)
        for pix, u, zr in self.hits:
            tb = (((u + np.float32(alpha)) % np.float32(1.0)) * NB).astype(np.int32)
            np.minimum(tb, NB - 1, out=tb)
            acc[pix] += tex[zr, tb]
        display(acc)
        H, ss = self.H, self.ss
        img = acc.reshape(H, ss, H, ss, 3).mean(axis=(1, 3))
        return (img * 255.0 + 0.5).astype(np.uint8)

def write_png(path, img):
    h, w, _ = img.shape
    raw = np.zeros((h, w * 3 + 1), dtype=np.uint8)
    raw[:, 1:] = img.reshape(h, w * 3)
    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0))
                + chunk(b'IDAT', zlib.compress(raw.tobytes(), 6)) + chunk(b'IEND', b''))
    say('wrote %s  (%d x %d)' % (shown(path), w, h))

# ------------------------------------------------------------------ the still
S = args.size
NZs, NBs = 1281, 8192
say('')
say('still: casting %d x %d rays ...' % (2 * S, 2 * S))
view = View(S, 2, NZs)
tex = texture(TH, rows_of(NZs), W, 1.0, NZs, NBs)
write_png(os.path.join(OUT, 'doubling.png'), view.render(tex))

# the same data unrolled: angle left to right, height up
flat = display(tex[:1280].reshape(-1, 3).copy()).reshape(640, 2, NBs // 2, 2, 3).mean(axis=(1, 3))
write_png(os.path.join(OUT, 'doubling_flat.png'), (flat[::-1] * 255.0 + 0.5).astype(np.uint8))
del tex, flat

# labels over the still
LAB = [(0, 1, '0 · 000… and 111…'), (1, 3, '1/3 · 01'), (2, 3, '2/3 · 10'), (1, 7, '1/7 · 001'),
       (2, 7, '2/7 · 010'), (4, 7, '4/7 · 100'), (3, 7, '3/7 · 011'), (6, 7, '6/7 · 110'), (5, 7, '5/7 · 101')]
fs = S / 75.0
svg = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
       'viewBox="0 0 %d %d" font-family="Helvetica, Arial, sans-serif">' % (S, S),
       '<rect width="%d" height="%d" fill="#000"/>' % (S, S),
       '<image href="doubling.png" xlink:href="doubling.png" width="%d" height="%d"/>' % (S, S),
       '<g fill="#fff" stroke="#000" stroke-width="%.1f" paint-order="stroke" font-size="%.1f" '
       'text-anchor="middle">' % (fs / 5, fs)]
for p, q, txt in LAB:
    ps = 2 * math.pi * p / q
    x0, y0 = view.project((RAD * math.sin(ps), 0.0, RAD * math.cos(ps)))
    x1, y1 = view.project((RAD * math.sin(ps), 1.04 * ZMAX, RAD * math.cos(ps)))
    svg.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#fff" stroke-opacity="0.35" '
               'stroke-width="%.1f"/>' % (x0, y0, x1, y1, fs / 12))
    svg.append('<text x="%.1f" y="%.1f">%s</text>' % (x1, y1 - fs * 0.4, txt))
svg.append('</g><g fill="#fff" font-size="%.1f">' % fs)
for i, line in enumerate([
        'One state at every length',
        'every amplitude Tr(A^s1 … A^sL) of the Part F state, L = 1 … %d: %s integers' % (LMAX, format(NTOT, ',')),
        'angle 2πk/(2^L − 1), k = the word in binary (labels: angle/2π · the word that repeats)',
        'height asinh(amplitude / 2^(L/2)), positive up; gold = short chains, cyan = long']):
    svg.append('<text x="%.1f" y="%.1f"%s>%s</text>' % (
        fs * 1.5, S - fs * (5.4 - 1.5 * i), ' font-size="%.1f" font-weight="bold"' % (fs * 1.3) if i == 0 else '', line))
svg.append('</g></svg>')
with open(os.path.join(OUT, 'doubling.svg'), 'w', encoding='utf-8') as f:
    f.write('\n'.join(svg))
say('wrote pieces/doubling.svg')
del view

# ------------------------------------------------------------------- the film
def smooth(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)

def film(path):
    if args.no_film:
        return
    if not shutil.which('ffmpeg'):
        say('ffmpeg not found: no film')
        return
    Hf, NZ, NB = args.film_size - args.film_size % 2, 769, 4096
    say('film: casting %d x %d rays ...' % (2 * Hf, 2 * Hf))
    v = View(Hf, 2, NZ)
    zr = rows_of(NZ)
    p = subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24',
                          '-s', '%dx%d' % (Hf, Hf), '-r', '30', '-i', '-', '-an', '-c:v', 'libx264',
                          '-preset', 'slow', '-crf', '16', '-pix_fmt', 'yuv420p',
                          '-movflags', '+faststart', path], stdin=subprocess.PIPE)
    count = [0]
    def put(img, times=1):
        b = img.tobytes()
        for _ in range(times):
            p.stdin.write(b)
        count[0] += times
        if count[0] % 60 < times:
            print('  frame %d  (%.0f s)' % (count[0], time.time() - T0), flush=True)
    # 1. one length at a time
    tex = np.zeros((NZ, NB, 3), dtype=np.float32)
    for L in range(1, LMAX + 1):
        sl = slice(off[L], off[L + 1])
        add = texture(TH[sl], zr[sl], W[sl], 1.0, NZ, NB)
        for i in range(18):
            put(v.render(tex + np.float32(smooth((i + 1) / 18)) * add))
        tex += add
    del tex
    # 2. every angle doubled: the ring is stretched to twice round and lands on itself
    full = texture(TH, zr, W, 1.0, NZ, NB)
    rest = v.render(full)
    put(rest, 45)
    for i in range(240):
        put(v.render(texture(TH, zr, W, 1.0 + smooth(i / 239), NZ, NB)))
    put(rest, 45)
    # 3. once round
    for i in range(270):
        x = i / 270
        put(v.render(full, alpha=x * x * x * (x * (6 * x - 15) + 10)))
    p.stdin.close()
    if p.wait() != 0:
        sys.exit('ffmpeg failed: no film')
    say('wrote %s  (%d frames, 30 fps)' % (shown(path), count[0]))

film(os.path.join(OUT, 'doubling.mp4'))

# ------------------------------------------------------------------- the page
PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>One state at every length</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<style>
html,body{margin:0;height:100%;background:#000;color:#ccd;font:13px/1.5 -apple-system,Helvetica,Arial,sans-serif;overflow:hidden}
canvas{display:block}
#hud{position:fixed;left:16px;top:12px;max-width:470px;pointer-events:none}
#hud h1{font-size:17px;font-weight:600;margin:0 0 6px;color:#fff}
#msg{color:#9bd;margin-top:6px}
#ctl{position:fixed;left:16px;right:16px;bottom:14px;display:flex;gap:12px;align-items:center}
#ctl input{flex:1;max-width:420px}
button{background:#111;color:#ddd;border:1px solid #556;border-radius:4px;padding:4px 10px;font:inherit;cursor:pointer}
</style></head><body>
<div id="hud"><h1>One state at every length</h1>
<div>A periodic chain of L spins in configuration s<sub>1</sub>…s<sub>L</sub> sits at angle 2πk/(2<sup>L</sup>−1),
k the word read in binary; shifting the chain one site doubles the angle, so all lengths share this circle.
The stick there is asinh(Tr(A<sup>s<sub>1</sub></sup>⋯A<sup>s<sub>L</sub></sup>)/2<sup>L/2</sup>), up if positive.
Gold: short chains; cyan: long. Computed in this page from A<sup>0</sup> = [[1,0],[0,−1]], A<sup>1</sup> = [[−2,−1],[1,0]]
(Part F of github.com/05oz/certify). Drag to turn.</div>
<div id="msg">computing…</div></div>
<div id="ctl"><button id="play">add the lengths again</button>
<input id="len" type="range" min="0" max="1" step="0.01" value="0"><span id="lab"></span>
<button id="dbl">double every angle</button></div>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.module.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.180.0/examples/jsm/"}}</script>
<script type="module">
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const A = [[1,0,0,-1],[-2,-1,1,0]];                       // A0, A1, row-major
const LQ = parseInt(new URLSearchParams(location.search).get('L'), 10);
const LM = Number.isFinite(LQ) ? Math.max(3, Math.min(20, LQ)) : __LM__;

// every amplitude, L = 1..LM, exact (integers far below 2^53)
const amps = [null], chk = {norm:true, even:true, shift:true};
let M = new Float64Array([1,0,0,1]);
for (let L = 1; L <= LM; L++) {
  const n = M.length/4, N = new Float64Array(8*n);
  for (let k = 0; k < n; k++) {
    const a = M[4*k], b = M[4*k+1], c = M[4*k+2], d = M[4*k+3];
    for (let s = 0; s < 2; s++) { const B = A[s], o = 4*(2*k+s);
      N[o] = a*B[0]+b*B[2]; N[o+1] = a*B[1]+b*B[3]; N[o+2] = c*B[0]+d*B[2]; N[o+3] = c*B[1]+d*B[3]; }
  }
  M = N;
  const m = 2*n, v = new Float64Array(m); let ss = 0;
  for (let k = 0; k < m; k++) { v[k] = M[4*k]+M[4*k+3]; ss += v[k]*v[k]; if (v[k] % 2 !== 0) chk.even = false; }
  if (ss !== Math.pow(4, L)) chk.norm = false;
  for (let k = 0; k < m-1; k++) if (v[k] !== v[(2*k) % (m-1)]) chk.shift = false;
  amps.push(v);
}
M = null;
let zmax = 0;
for (let L = 1; L <= LM; L++) { const s = Math.pow(2, -L/2), v = amps[L];
  for (let k = 0; k < v.length; k++) zmax = Math.max(zmax, Math.asinh(Math.abs(v[k])*s)); }
const R = 1.7*1.02*zmax, total = Math.pow(2, LM+1) - 2;

// position = (angle/2pi, height, L); the shader puts it on the ring
const lp = new Float32Array(total*6), pp = new Float32Array(total*3), off = [0, 0];
let i = 0;
for (let L = 1; L <= LM; L++) { const s = Math.pow(2, -L/2), v = amps[L], m = v.length;
  for (let k = 0; k < m; k++, i++) {
    const th = (k === m-1) ? 1 - 1e-7 : k/(m-1), y = Math.asinh(v[k]*s);
    lp[6*i] = th; lp[6*i+1] = 0; lp[6*i+2] = L; lp[6*i+3] = th; lp[6*i+4] = y; lp[6*i+5] = L;
    pp[3*i] = th; pp[3*i+1] = y; pp[3*i+2] = L;
  }
  off.push(i);
}

const renderer = new THREE.WebGLRenderer({antialias:false});
const pr = Math.min(window.devicePixelRatio || 1, 2);
renderer.setPixelRatio(pr);
document.body.appendChild(renderer.domElement);
const fl = renderer.extensions.has('EXT_color_buffer_float') && renderer.extensions.has('EXT_float_blend');
const rt = new THREE.WebGLRenderTarget(4, 4, {type: fl ? THREE.FloatType : THREE.HalfFloatType,
  minFilter: THREE.NearestFilter, magFilter: THREE.NearestFilter, depthBuffer: false});

const U = {uQ:{value:1}, uShow:{value:0}, uR:{value:R}, uLM:{value:LM}, uCap:{value: fl ? 1e30 : 3e4}, uPt:{value:2*pr}};
const vsh = `
uniform float uQ, uR, uShow, uLM, uCap, uPt, uW; varying vec3 vC;
const vec3 P[6] = vec3[6](vec3(1.00,0.72,0.25), vec3(1.00,0.38,0.22), vec3(0.85,0.25,0.65),
                          vec3(0.50,0.35,1.00), vec3(0.20,0.62,1.00), vec3(0.35,0.95,0.85));
void main(){
  float L = position.z, a = position.x*uQ*6.283185307179586;
  float x = 5.0*(L-1.0)/(uLM-1.0); int j = int(min(floor(x), 4.0));
  float g = min(exp2(uLM-L), uCap)*clamp(uShow-(L-1.0), 0.0, 1.0);
  vC = mix(P[j], P[j+1], x-float(j))*g*uW;
  gl_Position = projectionMatrix*modelViewMatrix*vec4(uR*sin(a), position.y, uR*cos(a), 1.0);
  gl_PointSize = uPt;
}`;
const fsh = `varying vec3 vC; void main(){ gl_FragColor = vec4(vC, 1.0); }`;
const mk = w => new THREE.ShaderMaterial({uniforms:{...U, uW:{value:w}}, vertexShader:vsh, fragmentShader:fsh,
  blending:THREE.AdditiveBlending, depthTest:false, depthWrite:false, transparent:true});
const gl_ = new THREE.BufferGeometry(); gl_.setAttribute('position', new THREE.BufferAttribute(lp, 3));
const gp_ = new THREE.BufferGeometry(); gp_.setAttribute('position', new THREE.BufferAttribute(pp, 3));
const lines = new THREE.LineSegments(gl_, mk(1)), tips = new THREE.Points(gp_, mk(3));
lines.frustumCulled = tips.frustumCulled = false;
const scene = new THREE.Scene(); scene.add(lines, tips);

const camera = new THREE.PerspectiveCamera(24, 1, 0.1, 1000);
const el = 40*Math.PI/180;
camera.position.set(0, 6*R*Math.sin(el), 6*R*Math.cos(el));
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true; controls.autoRotate = true; controls.autoRotateSpeed = 0.35;

// brightness: log of the summed weight in the brightest channel, hue kept (as in the still)
const post = new THREE.ShaderMaterial({uniforms:{tD:{value:rt.texture}, uV:{value:Math.pow(2, LM-2)}},
  vertexShader:`varying vec2 vUv; void main(){ vUv = uv; gl_Position = vec4(position.xy, 0.0, 1.0); }`,
  fragmentShader:`uniform sampler2D tD; uniform float uV; varying vec2 vUv;
    void main(){ vec3 c = texture2D(tD, vUv).rgb; float l = max(c.r, max(c.g, c.b));
      float d = clamp(log(1.0+4.0*l)/log(1.0+4.0*uV), 0.0, 1.0);
      gl_FragColor = vec4(l > 0.0 ? c/l*pow(d, 1.0/1.3) : vec3(0.0), 1.0); }`,
  depthTest:false, depthWrite:false});
const quad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), post); quad.frustumCulled = false;
const pscene = new THREE.Scene(); pscene.add(quad); const pcam = new THREE.Camera();

function resize(){
  const w = innerWidth, h = innerHeight;
  renderer.setSize(w, h); rt.setSize(Math.round(w*pr), Math.round(h*pr));
  camera.aspect = w/h; camera.fov = w >= h ? 24 : 24*h/w; camera.updateProjectionMatrix();
}
addEventListener('resize', resize); resize();

const yes = b => b ? 'yes' : 'NO';
document.getElementById('msg').textContent = total.toLocaleString() + ' amplitudes, L = 1…' + LM +
  ' (add ?L=20 to the address for more). Checked in this page: squares add to 4^L at each length: ' + yes(chk.norm) +
  '; every amplitude even: ' + yes(chk.even) + '; unchanged when the angle is doubled: ' + yes(chk.shift) + '.';
const slider = document.getElementById('len'), lab = document.getElementById('lab');
slider.max = LM;
let show = 0, playing = true, dbl = -1, last = performance.now();
slider.oninput = () => { show = parseFloat(slider.value); playing = false; };
document.getElementById('play').onclick = () => { show = 0; playing = true; };
document.getElementById('dbl').onclick = () => { if (dbl < 0) dbl = 0; };

function frame(now){
  const dt = Math.min(0.1, (now-last)/1000); last = now;
  if (playing) { show += dt/0.6; if (show >= LM) { show = LM; playing = false; } slider.value = show; }
  if (dbl >= 0) { dbl += dt; const x = Math.min(dbl/8, 1); U.uQ.value = 1 + x*x*(3-2*x);
    if (dbl > 9.5) { U.uQ.value = 1; dbl = -1; } }       // at 2 the picture is the one at 1
  controls.autoRotate = dbl < 0;
  U.uShow.value = show;
  const n = off[Math.min(LM, Math.ceil(show)) + 1];
  gl_.setDrawRange(0, 2*n); gp_.setDrawRange(0, n);
  lab.textContent = 'lengths 1–' + Math.min(LM, Math.ceil(show)) + ' · ' + n.toLocaleString() + ' words';
  controls.update();
  renderer.setRenderTarget(rt); renderer.setClearColor(0x000000, 0); renderer.clear();
  renderer.render(scene, camera);
  renderer.setRenderTarget(null); renderer.render(pscene, pcam);
  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
</script></body></html>
"""
with open(os.path.join(OUT, 'doubling.html'), 'w', encoding='utf-8') as f:
    f.write(PAGE.replace('__LM__', str(max(3, min(20, args.page_lmax)))))
say('wrote pieces/doubling.html')
say('done in %.0f s' % (time.time() - T0))
with open(os.path.join(OUT, 'doubling.txt'), 'w', encoding='utf-8') as f:
    f.write('\n'.join(LOG) + '\n')
