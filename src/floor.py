#!/usr/bin/env python3
"""floor.py -- "Nothing below zero".

Art from Certify Part R (the 16-spin certificate cert_b33m.json of the Shastry-Sutherland note).

The object drawn is the cluster operator of the proof, followed along the whole proven range:

    K(alpha) = sum_{dimers d of C} x_d (S.S + 3/4)  +  (alpha/alpha*) sum_{other pairs} x_ij S_i.S_j

with the certificate's 72 rational weights x.  K(alpha*) = H_C - E_C (the operator both exact
checkers certify >= 0), K(0) >= 0 because every dimer weight is positive, K is affine in alpha,
and the translates of K(alpha) sum to H(alpha) - E_D.  So for 0 <= alpha <= alpha* no level of
K(alpha) is below zero, and the level at zero is the dimer singlet state.

All 2^16 levels are computed (floating point, numpy) at evenly spaced alpha from 0 through
alpha* = 1217/2000 and a little past it, split by total spin S = 0..8 with the ballot
(valence-bond) highest-weight basis that checker2.py uses, orthonormalised by QR.

Outputs (folder out/):
    floor.png   3600 x 3600 still: every level, alpha left to right, energy up, colour = S
    floor.svg   the still with labels (references floor.png)
    floor.html  three.js r180: the same strands as nine sheets in depth, one per total spin
    floor.mp4   8 s loop: the front view opening into the nine sheets (needs ffmpeg)

The drawing is floating point and is not a proof.  Before drawing, this script re-checks in exact
arithmetic the covering identity (C1), the eigenvector condition (C2) and E_C = -3/2, and it
stops if its floating-point numbers disagree with the certified statement or with the note.
Standard library + numpy.  No network.  Writes only inside the output folder.
"""
import argparse
import base64
import hashlib
import html
import json
import math
import os
import struct
import subprocess
import sys
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import numpy as np

T0 = time.time()
NOTE_SHA256 = 'e502703d79599eec82b6488038aba85e3fd65f4ff89aaca5442ee46363d33a30'
NOTE_GAP = 0.00209194          # note.md section 4, floating point, not certified
DOI = '10.5281/zenodo.24807564'

# ---- cert_b33m.json, copied: sites, alpha, couplings (i j x_ij) -------------------------------
SITES = [(0, 0), (1, 1), (2, -1), (1, 0), (2, -2), (3, -1), (2, 1), (1, 2),
         (2, 0), (3, 1), (4, -1), (3, 0), (2, 2), (3, 3), (4, 1), (3, 2)]
ALPHA = '1217/2000'
COUPLINGS = """
0 1 59133/524288
0 2 -9997/1048576
0 3 10107781/65536000
0 6 997/1048576
0 7 -19337/524288
1 2 459/65536
1 3 22383187/131072000
1 6 7281453/32768000
1 7 24166937/131072000
2 3 167551/524288
2 4 3281953/32768000
2 5 852457/8192000
2 6 3719/131072
2 7 151/262144
2 8 107651/256000
2 9 2351/1048576
2 10 -54795/1048576
2 11 -7249/524288
3 4 -1575/262144
3 5 -69/32768
3 6 5169/1048576
3 7 -23979/1048576
3 8 59585187/131072000
3 9 19047/524288
3 10 3473/524288
3 11 47243/1048576
4 5 18197/262144
4 8 4061/524288
4 9 5623/1048576
4 10 -20055/524288
4 11 -3381/524288
5 8 -8833/1048576
5 9 -2833/262144
5 10 75583/1048576
5 11 108931/1048576
6 7 98081/262144
6 8 133259/262144
6 9 33059/65536
6 12 385/2048
6 13 -2351/1048576
6 14 54795/1048576
6 15 7249/524288
7 8 1575/262144
7 9 69/32768
7 12 161377/1048576
7 13 -19047/524288
7 14 -3473/524288
7 15 -47243/1048576
8 9 396159/524288
8 10 4729/262144
8 11 98947/262144
8 12 -4061/524288
8 13 -5623/1048576
8 14 39113/1048576
8 15 11359/262144
9 10 6427/1048576
9 11 383299/1048576
9 12 8833/1048576
9 13 2833/262144
9 14 329469/1048576
9 15 20987/65536
10 11 139347/1048576
10 14 -3719/131072
10 15 -151/262144
11 14 -5169/1048576
11 15 23979/1048576
12 13 16301/262144
12 14 -8919/1048576
12 15 40273/524288
13 14 -13771/1048576
13 15 37847/524288
14 15 181803/1048576
"""

# ---- look ---------------------------------------------------------------------------------------
COLORS = ['#ffc94d', '#ff8d40', '#fa5c59', '#e6478c', '#b84dc7',
          '#8061eb', '#5285fa', '#40b8f2', '#59ebd9']          # total spin S = 0 .. 8
BG_HEX = '#07080c'


def hex_rgb(h):
    return np.array([int(h[i:i + 2], 16) / 255.0 for i in (1, 3, 5)], dtype=np.float32)


RGB = [hex_rgb(c) for c in COLORS]
BG = hex_rgb(BG_HEX)


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


def die(msg):
    print('STOP: ' + msg, flush=True)
    sys.exit(1)


# ---- certificate: load, compare, exact checks --------------------------------------------------
def parse_embedded():
    x = {}
    for line in COUPLINGS.strip().splitlines():
        i, j, v = line.split()
        i, j = int(i), int(j)
        x[(min(i, j), max(i, j))] = Fraction(v)
    return list(SITES), x, Fraction(ALPHA)


def parse_file(path):
    with open(path, 'rb') as f:
        raw = f.read()
    cert = json.loads(raw.decode('utf-8'))
    sites = [tuple(int(c) for c in p) for p in cert['sites']]
    x = {}
    for i, j, v in cert['couplings']:
        i, j = int(i), int(j)
        x[(min(i, j), max(i, j))] = Fraction(v)
    return sites, x, Fraction(cert['alpha']), hashlib.sha256(raw).hexdigest()


def find_cert(arg):
    if arg:
        if not os.path.isfile(arg):
            die('no such file: %s' % arg)
        return arg
    here = os.path.dirname(os.path.abspath(__file__))
    rels = ['cert_b33m.json', 'certificates/cert_b33m.json', 'ssm/certificates/cert_b33m.json',
            'inputs/cert_b33m.json', 'inputs/ssm/certificates/cert_b33m.json',
            'certify/ssm/certificates/cert_b33m.json', '../certify/ssm/certificates/cert_b33m.json']
    for base in (os.getcwd(), here):
        for r in rels:
            p = os.path.join(base, r)
            if os.path.isfile(p):
                return p
    return None


def partner(p):
    # dimer plaquettes [x,x+1]x[y,y+1], x+y even; diagonal if x even, anti-diagonal if x odd
    x, y = p
    hits = []
    for sx, sy in ((x, y), (x - 1, y - 1), (x - 1, y), (x, y - 1)):
        if (sx + sy) % 2 != 0:
            continue
        if sx % 2 == 0:
            a, b = (sx, sy), (sx + 1, sy + 1)
        else:
            a, b = (sx + 1, sy), (sx, sy + 1)
        if p == a:
            hits.append(b)
        elif p == b:
            hits.append(a)
    if len(hits) != 1:
        die('lattice definition error at %s' % (p,))
    return hits[0]


def pair_class(p, q):
    c1 = ((p[0] % 2, p[1] % 2), (q[0] - p[0], q[1] - p[1]))
    c2 = ((q[0] % 2, q[1] % 2), (p[0] - q[0], p[1] - q[1]))
    return min(c1, c2)


def exact_checks(sites, x, alpha):
    """(C1), (C2), E_C = -3/2 and positive dimer weights, in Fractions.  Returns the dimers."""
    n = len(sites)
    index = {p: i for i, p in enumerate(sites)}
    if len(index) != n:
        die('repeated site')
    dimers = []
    for i, p in enumerate(sites):
        q = partner(p)
        if q not in index:
            die('site %s has its partner outside the cluster' % (p,))
        if i < index[q]:
            dimers.append((i, index[q]))
    kind, sums = {}, {}
    other_pairs = 0
    for (i, j), v in x.items():
        p, q = sites[i], sites[j]
        if partner(p) == q:
            t = 'dimer'
        elif abs(p[0] - q[0]) + abs(p[1] - q[1]) == 1:
            t = 'nn'
        else:
            t = 'other'
            if v != 0:
                other_pairs += 1
        k = pair_class(p, q)
        kind[k] = t
        sums[k] = sums.get(k, Fraction(0)) + v
    want = {'dimer': Fraction(1), 'nn': alpha, 'other': Fraction(0)}
    for k, t in kind.items():
        if sums[k] != want[t]:
            die('covering identity (C1) fails for class %s' % (k,))
    if sum(1 for t in kind.values() if t == 'dimer') != 2 or sum(1 for t in kind.values() if t == 'nn') != 8:
        die('the cluster does not meet all 10 coupling classes of H')
    EC = Fraction(-3, 4) * sum(x.get(d, Fraction(0)) for d in dimers)
    if EC != Fraction(-3, 2):
        die('E_C = %s, not -3/2' % EC)

    def g(i, j):
        return x.get((min(i, j), max(i, j)), Fraction(0))
    for s in range(len(dimers)):
        for t in range(s + 1, len(dimers)):
            a, b = dimers[s]
            c, e = dimers[t]
            if g(a, c) + g(b, e) != g(a, e) + g(b, c):
                die('eigenvector condition (C2) fails for dimers %s, %s' % (dimers[s], dimers[t]))
    if any(x.get(d, Fraction(0)) <= 0 for d in dimers):
        die('a dimer weight is not positive; the path K(alpha) used here needs them positive')
    other_classes = sum(1 for t in kind.values() if t == 'other')
    return dimers, other_pairs, other_classes


# ---- total-spin sectors -------------------------------------------------------------------------
def ballot_strings(n, S):
    nu, nd = n // 2 + S, n // 2 - S
    out = []

    def rec(prefix, u, d):
        if u == nu and d == nd:
            out.append(prefix)
            return
        if u < nu:
            rec(prefix + 'u', u + 1, d)
        if d < nd and d < u:
            rec(prefix + 'd', u, d + 1)
    rec('', 0, 0)
    return out


def sector(n, S, pop, dimer_terms, inter_terms):
    """Orthonormal basis Q of HW_S = {S^z = S, S^+ v = 0}; returns A = Q^T A Q, B = Q^T B Q where
    A = sum_d x_d (S.S + 3/4) and B = sum_{other pairs} x_ij S_i.S_j, so K(alpha) = A + (alpha/alpha*) B."""
    cfgs = np.nonzero(pop == n // 2 + S)[0].astype(np.int64)     # bit i set = spin up at site i
    N = len(cfgs)
    idx = np.full(1 << n, -1, dtype=np.int64)
    idx[cfgs] = np.arange(N, dtype=np.int64)
    strings = ballot_strings(n, S)
    d = len(strings)
    expect = math.comb(n, n // 2 - S) - (math.comb(n, n // 2 - S - 1) if S < n // 2 else 0)
    if d != expect:
        die('ballot count %d != %d in sector S = %d' % (d, expect, S))
    nd = n // 2 - S
    sel = [((np.arange(1 << nd) >> k) & 1).astype(bool) for k in range(nd)]
    Bas = np.zeros((N, d))
    for col, s in enumerate(strings):
        stack, arcs = [], []
        for p, ch in enumerate(s):
            if ch == 'u':
                stack.append(p)
            else:
                arcs.append((stack.pop(), p))
        base = 0
        for f in stack:
            base |= 1 << f
        cfg = np.full(1 << nd, base, dtype=np.int64)
        sgn = np.ones(1 << nd)
        for k, (a, b) in enumerate(arcs):          # singlet on (a,b): |up_a dn_b> - |dn_a up_b>
            cfg += np.where(sel[k], 1 << a, 1 << b)
            sgn = np.where(sel[k], sgn, -sgn)
        rows = idx[cfg]
        if rows.min() < 0:
            die('basis vector leaves its S^z sector (S = %d)' % S)
        Bas[rows, col] = sgn
    Q, R = np.linalg.qr(Bas)
    del Bas
    dg = np.abs(np.diag(R))
    if dg.min() <= 1e-9 * dg.max():
        die('highest-weight basis numerically dependent in sector S = %d' % S)
    del R
    ar = np.arange(N, dtype=np.int64)

    def perm(i, j):                                # P_ij on configurations; S_i.S_j = P_ij/2 - 1/4
        differ = ((cfgs >> i) ^ (cfgs >> j)) & 1
        return np.where(differ == 1, idx[cfgs ^ ((1 << i) | (1 << j))], ar)

    sd = sum(v for _, _, v in dimer_terms)
    si = sum(v for _, _, v in inter_terms)
    AQ = (0.5 * sd) * Q                            # x_d (S.S + 3/4) = x_d (P + 1)/2
    for i, j, v in dimer_terms:
        t = Q[perm(i, j)]
        t *= 0.5 * v
        AQ += t
    BQ = (-0.25 * si) * Q
    for i, j, v in inter_terms:
        t = Q[perm(i, j)]
        t *= 0.5 * v
        BQ += t
    del t
    A = Q.T @ AQ
    Bm = Q.T @ BQ
    AQ += BQ                                       # K(alpha*) Q
    del BQ
    den = float(np.linalg.norm(AQ))
    AQ -= Q @ (A + Bm)
    resid = float(np.linalg.norm(AQ)) / max(den, 1e-300)
    del AQ, Q
    A = 0.5 * (A + A.T)
    Bm = 0.5 * (Bm + Bm.T)
    return A, Bm, resid, N, d


def compute_spectra(n, dimer_terms, inter_terms, N, NS):
    pop = np.zeros(1 << n, dtype=np.int64)
    for b in range(n):
        pop += (np.arange(1 << n, dtype=np.int64) >> b) & 1
    lev = []
    tr = 0.0
    total = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        for S in range(n // 2 + 1):
            t = time.time()
            A, Bm, resid, Ncfg, d = sector(n, S, pop, dimer_terms, inter_terms)
            if resid > 1e-6:
                die('sector S = %d: basis is not invariant under K (residual %.2e); bug, nothing drawn' % (S, resid))
            tr += (2 * S + 1) * float(np.trace(A) + np.trace(Bm))
            total += (2 * S + 1) * d
            t1 = time.time()
            ev = list(pool.map(lambda k: np.linalg.eigvalsh(A + (k / N) * Bm), range(NS)))
            lev.append(np.array(ev))
            log('S = %d: %5d multiplets (S^z = %d space %5d), invariance residual %.1e; '
                'basis %.0f s, %d spectra %.0f s' % (S, d, S, Ncfg, resid, t1 - t, NS, time.time() - t1))
            del A, Bm
    if total != 1 << n:
        die('sector dimensions do not add up to 2^%d' % n)
    if abs(tr - 1.5 * (1 << n)) > 1e-6 * (1 << n):
        die('trace check failed: sum (2S+1) tr K_S = %.6f, expected %.1f' % (tr, 1.5 * (1 << n)))
    log('trace check: sum over sectors of (2S+1) tr K(alpha*) = %.6f = 3/2 * 2^%d' % (tr, n))
    return lev


# ---- drawing --------------------------------------------------------------------------------------
def splat(E, W, H, cx0, cx1, py0, py1, ylo, yhi, chunk=256):
    """Density image of the strands E[k, j] (k = alpha sample, j = level): every strand adds total
    weight 1 to every pixel column it passes, split between the two nearest rows."""
    NS, d = E.shape
    dens = np.zeros((H, W), dtype=np.float32)
    ncol = cx1 - cx0 + 1
    for c0 in range(0, ncol, chunk):
        c1 = min(ncol, c0 + chunk)
        nc = c1 - c0
        u = np.arange(c0, c1, dtype=np.float64) * ((NS - 1) / (ncol - 1))
        k0 = np.minimum(np.floor(u).astype(np.int64), NS - 2)
        f = (u - k0)[:, None]
        Ec = E[k0] * (1.0 - f) + E[k0 + 1] * f
        yp = py1 - (Ec - ylo) * ((py1 - py0) / (yhi - ylo))
        iy = np.floor(yp).astype(np.int64)
        fy = yp - iy
        np.clip(iy, 0, H - 2, out=iy)
        flat = iy * nc + np.arange(nc, dtype=np.int64)[:, None]
        part = np.bincount(flat.ravel(), weights=(1.0 - fy).ravel(), minlength=H * nc)
        part += np.bincount((flat + nc).ravel(), weights=fy.ravel(), minlength=H * nc)
        dens[:, cx0 + c0:cx0 + c1] += part.reshape(H, nc).astype(np.float32)
    return dens


def tone(acc, k):
    t = acc * np.float32(k)
    t /= (1.0 + t)
    out = BG + (1.0 - BG) * t
    return np.clip(out * 255.0 + 0.5, 0, 255).astype(np.uint8)


def write_png(path, rgb):
    h, w, _ = rgb.shape
    raw = np.empty((h, 1 + 3 * w), dtype=np.uint8)
    raw[:, 0] = 0
    raw[:, 1:] = rgb.reshape(h, 3 * w)

    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n')
        f.write(chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0)))
        f.write(chunk(b'IDAT', zlib.compress(raw.tobytes(), 6)))
        f.write(chunk(b'IEND', b''))


STILL = dict(W=3600, H=3600, cx0=280, cx1=3320, py0=260, py1=3340)


def render_still(lev, path, N, NS, ylo, yhi):
    g = STILL
    acc = np.zeros((g['H'], g['W'], 3), dtype=np.float32)
    for S, E in enumerate(lev):
        d = splat(E, g['W'], g['H'], g['cx0'], g['cx1'], g['py0'], g['py1'], ylo, yhi)
        for ch in range(3):
            acc[:, :, ch] += d * RGB[S][ch]
    xs = g['cx0'] + int(round((g['cx1'] - g['cx0']) * N / (NS - 1)))     # the wall at alpha*
    acc[g['py0']:g['py1'] + 1, xs:xs + 2, :] += 0.55
    write_png(path, tone(acc, 0.45))


def write_svg(path, alpha, amax, ylo, yhi, nstr, n):
    g = STILL
    W, H, cx0, cx1, py0, py1 = g['W'], g['H'], g['cx0'], g['cx1'], g['py0'], g['py1']

    def X(a):
        return cx0 + (cx1 - cx0) * a / amax

    def Y(e):
        return py1 - (e - ylo) / (yhi - ylo) * (py1 - py0)
    o = []
    o.append('<?xml version="1.0" encoding="UTF-8"?>')
    o.append('<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
             'viewBox="0 0 %d %d" width="1200" height="1200">' % (W, H))
    o.append('<rect width="%d" height="%d" fill="%s"/>' % (W, H, BG_HEX))
    o.append('<image href="floor.png" xlink:href="floor.png" x="0" y="0" width="%d" height="%d"/>' % (W, H))
    o.append('<g font-family="Georgia, \'Times New Roman\', serif">')
    o.append('<text x="%d" y="130" font-size="78" fill="#e4e6eb">Nothing below zero</text>' % cx0)
    o.append('<text x="%d" y="196" font-size="36" fill="#8d93a0">All %s levels of a cluster operator built from the '
             '%d-spin certificate, from J&#8242;/J = 0 to %s and past it</text>' % (cx0, format(1 << n, ','), n, alpha))
    ticks = [(0.0, '0'), (0.5, '1/2'), (float(alpha), str(alpha))]
    for a, lab in ticks:
        o.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#8d93a0" stroke-width="3"/>'
                 % (X(a), py1 + 18, X(a), py1 + 48))
        o.append('<text x="%.1f" y="%d" font-size="46" fill="#c9cdd6" text-anchor="middle">%s</text>'
                 % (X(a), py1 + 105, lab))
    o.append('<text x="%d" y="%d" font-size="46" fill="#8d93a0" text-anchor="end" font-style="italic">'
             'J&#8242;/J</text>' % (cx1, py1 + 105))
    e = 0
    while e <= yhi:
        o.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#8d93a0" stroke-width="3"/>'
                 % (cx0 - 48, Y(e), cx0 - 18, Y(e)))
        o.append('<text x="%d" y="%.1f" font-size="46" fill="#c9cdd6" text-anchor="end">%d</text>'
                 % (cx0 - 64, Y(e) + 16, e))
        e += 1
    o.append('<text x="%d" y="%d" font-size="32" fill="#8d93a0">total spin S</text>' % (cx0, H - 62))
    for S, c in enumerate(COLORS):
        x0 = cx0 + 200 + 48 * S
        o.append('<rect x="%d" y="%d" width="40" height="40" rx="3" fill="%s"/>' % (x0, H - 94, c))
        o.append('<text x="%d" y="%d" font-size="28" fill="%s" text-anchor="middle">%d</text>'
                 % (x0 + 20, H - 64, BG_HEX, S))
    o.append('<text x="%d" y="%d" font-size="30" fill="#6f7582" text-anchor="end">%s strands, one per spin multiplet; '
             'drawn in floating point; certified exactly: no level below zero at J&#8242;/J = %s &#183; doi:%s</text>'
             % (cx1, H - 62, format(nstr, ','), alpha, DOI))
    o.append('</g></svg>')
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(o) + '\n')


def make_film(lev, path, N, NS, ylo, yhi):
    Wf, Hf = 1920, 1080
    cx0, cx1, py0, py1 = 240, 1680, 70, 1010
    nsec = len(lev)
    dens = [splat(E, Wf, Hf, cx0, cx1, py0, py1, ylo, yhi) for E in lev]
    xc = 0.5 * (cx0 + cx1)
    dz = 120.0 * 8.0 / max(1, nsec - 1)
    xstar = cx0 + (cx1 - cx0) * N / (NS - 1)
    yz = int(round(py1 - (0.0 - ylo) / (yhi - ylo) * (py1 - py0)))
    X = np.arange(Wf, dtype=np.float64)
    nframes, thmax, kexp = 240, 1.0, 0.25

    def frame(i):
        th = thmax * 0.5 * (1.0 - math.cos(2.0 * math.pi * i / nframes))
        c, s = math.cos(th), math.sin(th)
        acc = np.zeros((Hf, Wf, 3), dtype=np.float32)
        for S in range(nsec):
            z = (S - 0.5 * (nsec - 1)) * dz
            src = xc + (X - xc - z * s) / c            # orthographic turn about the energy axis
            i0 = np.floor(src)
            f = (src - i0).astype(np.float32)
            i0 = np.clip(i0.astype(np.int64), 0, Wf - 2)
            img = dens[S][:, i0] * (1.0 - f) + dens[S][:, i0 + 1] * f
            for ch in range(3):
                acc[:, :, ch] += img * RGB[S][ch]
            xw = int(round(xc + (xstar - xc) * c + z * s))
            if 0 <= xw < Wf:
                acc[py0:py1 + 1, xw, :] += 0.8      # the wall alpha = alpha*, one line per sheet
            xa = int(round(xc + (cx0 - xc) * c + z * s))
            xb = int(round(xc + (cx1 - xc) * c + z * s))
            xa, xb = max(0, min(xa, xb)), min(Wf - 1, max(xa, xb))
            if 0 <= yz < Hf and xb >= xa:
                acc[yz, xa:xb + 1, :] += 0.12        # the floor, energy 0, seen edge-on
        return tone(acc, kexp)

    encoders = [['-c:v', 'libx264', '-preset', 'medium', '-crf', '17'],
                ['-c:v', 'h264_videotoolbox', '-b:v', '12M'],
                []]
    for enc in encoders:
        cmd = (['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24',
                '-s', '%dx%d' % (Wf, Hf), '-r', '30', '-i', '-', '-an'] + enc +
               ['-pix_fmt', 'yuv420p', '-movflags', '+faststart', path])
        try:
            p = subprocess.Popen(cmd, stdin=subprocess.PIPE)
        except OSError:
            log('film: ffmpeg not found; skipped')
            return False
        try:
            for i in range(nframes):
                p.stdin.write(frame(i).tobytes())
        except (BrokenPipeError, OSError):
            pass
        try:
            p.stdin.close()
        except (BrokenPipeError, OSError):
            pass
        if p.wait() == 0 and os.path.isfile(path) and os.path.getsize(path) > 0:
            return True
        log('film: encoder %s failed, trying the next' % (' '.join(enc) or '(ffmpeg default)'))
    return False


HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>Nothing below zero</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
html,body{margin:0;height:100%;background:#07080c;color:#d9dce3;font-family:Georgia,'Times New Roman',serif}
body{display:flex;overflow:hidden}
canvas{display:block}
#stage{position:relative;flex:1 1 auto;min-width:0;overflow:hidden}
#stage canvas{position:absolute;left:0;top:0}
#side{flex:none;width:clamp(300px,25vw,380px);overflow-y:auto;padding:24px 26px 20px 24px;border-left:1px solid #1c2029}
#t h1{font-weight:normal;font-size:27px;line-height:1.15;margin:0 0 6px 0;letter-spacing:.01em}
#t p{margin:0;font-size:14px;line-height:1.4;color:#9aa0ad}
#r{margin:18px 0 20px 0;font-size:12.5px;color:#9aa0ad}
#r span.s{display:inline-block;width:20px;text-align:center;padding:2px 0;margin-left:2px;color:#07080c;border-radius:2px}
#c{font-size:13px;line-height:1.55;color:#9aa0ad}
#c p{margin:0 0 10px 0}
button,input{font:inherit}
button{background:none;border:1px solid #3a3f4b;color:#c9cdd6;padding:3px 10px;border-radius:3px;cursor:pointer}
#err{position:absolute;z-index:1;left:24px;top:20px;color:#ff9a8a;font-size:14px;max-width:620px}
@media (max-width:820px){
html,body{height:auto}
body{display:block;overflow:auto}
#stage{height:62vh;min-height:320px}
#side{width:auto;overflow:visible;border-left:0;border-top:1px solid #1c2029;padding:20px 20px 28px}
}
</style></head><body>
<div id="stage"><div id="err">Loading three.js r180 from cdn.jsdelivr.net (this page needs the network) &hellip;</div></div>
<div id="side"><div id="t"><h1>Nothing below zero</h1><p id="sub"></p></div>
<div id="r"><div id="leg"></div>
<div style="margin-top:10px">light <input id="exp" type="range" min="0.03" max="1" step="0.01" value="0.2" style="width:110px;vertical-align:middle">
<button id="front">front</button> <button id="turn">turn</button></div>
<div style="margin-top:6px;color:#6f7582">drag to turn &middot; scroll to zoom</div></div>
<div id="c"></div></div>
<script type="application/octet-stream" id="levels">@@DATA@@</script>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.module.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.180.0/examples/jsm/"}}</script>
<script type="module">
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

const META = @@META@@;
const err = document.getElementById('err');
err.textContent = '';
document.getElementById('sub').innerHTML = META.sub;
document.getElementById('c').innerHTML = META.caption;
document.getElementById('leg').innerHTML = 'total spin S ' +
  META.colors.map((c, S) => '<span class="s" style="background:' + c + '">' + S + '</span>').join('');

function decode(b64) {
  const bin = atob(b64);
  const u8 = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) u8[i] = bin.charCodeAt(i);
  return new Float32Array(u8.buffer);
}
const lev = decode(document.getElementById('levels').textContent.replace(/\s+/g, ''));
const NS = META.NS, dims = META.dims, nsec = dims.length;
let expect = 0;
for (const d of dims) expect += NS * d;
if (lev.length !== expect) err.textContent = 'level data has the wrong length (' + lev.length + ' vs ' + expect + ')';

// world box: x = J'/J, y = energy above the dimer state, z = total spin (S = 0 in front)
const XW = 10, YH = 7.6, DZ = 0.85;
const X = k => -XW / 2 + XW * k / (NS - 1);
const XA = a => -XW / 2 + XW * a / META.alphaMax;
const Y = e => -YH / 2 + YH * (e - META.ylo) / (META.yhi - META.ylo);
const Z = S => ((nsec - 1) / 2 - S) * DZ;

const stage = document.getElementById('stage');
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
renderer.setClearColor(0x07080c, 1);
stage.appendChild(renderer.domElement);
const scene = new THREE.Scene();
const RCAM = 60;
const camera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.1, 200);
camera.position.set(0, 0, RCAM);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.target.set(0, 0, 0);

const mats = [];
let off = 0;
for (let S = 0; S < nsec; S++) {
  const d = dims[S], z = Z(S);
  const pos = new Float32Array(NS * d * 3);
  for (let k = 0; k < NS; k++) {
    const x = X(k);
    for (let j = 0; j < d; j++) {
      const p = 3 * (k * d + j);
      pos[p] = x; pos[p + 1] = Y(lev[off + k * d + j]); pos[p + 2] = z;
    }
  }
  const idx = new Uint32Array(2 * (NS - 1) * d);
  let q = 0;
  for (let k = 0; k < NS - 1; k++) for (let j = 0; j < d; j++) { idx[q++] = k * d + j; idx[q++] = (k + 1) * d + j; }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setIndex(new THREE.BufferAttribute(idx, 1));
  const m = new THREE.LineBasicMaterial({ color: META.colors[S], transparent: true, opacity: 0.2,
    blending: THREE.AdditiveBlending, depthTest: false, depthWrite: false });
  mats.push(m);
  const ls = new THREE.LineSegments(g, m);
  ls.frustumCulled = false;
  scene.add(ls);
  off += NS * d;
}

// the wall at alpha* and the floor at energy 0
const zf = Z(0) + 0.4, zb = Z(nsec - 1) - 0.4, xs = X(META.N), y0 = Y(0), yb = Y(META.ylo), yt = Y(META.yhi);
function outline(pts, op) {
  const g = new THREE.BufferGeometry().setFromPoints(pts.map(p => new THREE.Vector3(p[0], p[1], p[2])));
  scene.add(new THREE.LineLoop(g, new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: op, depthTest: false })));
}
function sheet(w, h, op) {
  return new THREE.Mesh(new THREE.PlaneGeometry(w, h), new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true,
    opacity: op, side: THREE.DoubleSide, depthTest: false, depthWrite: false }));
}
outline([[xs, yb, zf], [xs, yt, zf], [xs, yt, zb], [xs, yb, zb]], 0.55);
outline([[X(0), y0, zf], [X(NS - 1), y0, zf], [X(NS - 1), y0, zb], [X(0), y0, zb]], 0.3);
const wall = sheet(zf - zb, yt - yb, 0.04);
wall.rotation.y = Math.PI / 2; wall.position.set(xs, (yb + yt) / 2, (zf + zb) / 2); scene.add(wall);
const floor = sheet(XW, zf - zb, 0.03);
floor.rotation.x = -Math.PI / 2; floor.position.set(0, y0, (zf + zb) / 2); scene.add(floor);

function label(text, x, y, z, color) {
  const c = document.createElement('canvas');
  let ctx = c.getContext('2d');
  const fs = 64, font = fs + 'px Georgia, serif';
  ctx.font = font;
  c.width = Math.ceil(ctx.measureText(text).width) + 20;
  c.height = fs + 28;
  ctx = c.getContext('2d');
  ctx.font = font; ctx.fillStyle = color || '#c9cdd6'; ctx.textBaseline = 'middle';
  ctx.fillText(text, 10, c.height / 2);
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  const sp = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, transparent: true, depthTest: false }));
  const h = 0.36;
  sp.scale.set(h * c.width / c.height, h, 1);
  sp.position.set(x, y, z);
  scene.add(sp);
}
label('0', XA(0), yb - 0.32, zf);
label('1/2', XA(0.5), yb - 0.32, zf);
label(META.alphaText, xs, yb - 0.32, zf, '#ffffff');
label("J\u2032/J", XA(META.alphaMax) + 0.55, yb - 0.32, zf, '#8d93a0');
for (let e = 0; e <= META.yhi; e++) label(String(e), X(0) - 0.4, Y(e), zf);

function resize() {    // the drawing fills the stage; the words sit in their own column beside it
  const w = Math.max(1, stage.clientWidth), h = Math.max(1, stage.clientHeight), a = w / h;
  renderer.setSize(w, h);
  const vh = Math.max(10.4, 15.5 / a);
  camera.left = -vh * a / 2; camera.right = vh * a / 2; camera.top = vh / 2; camera.bottom = -vh / 2;
  camera.updateProjectionMatrix();
}
const stageObserver = new ResizeObserver(resize);
stageObserver.observe(stage);
resize();

let auto = true, t0 = performance.now();
controls.addEventListener('start', () => { auto = false; });
document.getElementById('exp').addEventListener('input', ev => { const v = parseFloat(ev.target.value); for (const m of mats) m.opacity = v; });
document.getElementById('front').addEventListener('click', () => {
  auto = false; camera.position.set(0, 0, RCAM); camera.zoom = 1; camera.updateProjectionMatrix();
  controls.target.set(0, 0, 0); controls.update();
});
document.getElementById('turn').addEventListener('click', () => { auto = true; t0 = performance.now(); camera.zoom = 1; camera.updateProjectionMatrix(); controls.target.set(0, 0, 0); });

function tick(now) {
  requestAnimationFrame(tick);
  if (auto) {   // front view (nine sheets on top of each other) opening into depth and closing again
    const u = (1 - Math.cos(2 * Math.PI * (now - t0) / 18000)) / 2;
    const th = 1.0 * u, ph = 0.32 * u;
    camera.position.set(RCAM * Math.sin(th) * Math.cos(ph), RCAM * Math.sin(ph), RCAM * Math.cos(th) * Math.cos(ph));
    camera.lookAt(0, 0, 0);
  } else {
    controls.update();
  }
  renderer.render(scene, camera);
}
requestAnimationFrame(tick);
</script>
</body></html>
'''


def write_html(path, lev, meta):
    data = np.concatenate([E.astype('<f4').ravel() for E in lev]).tobytes()
    page = HTML.replace('@@META@@', json.dumps(meta)).replace('@@DATA@@', base64.b64encode(data).decode('ascii'))
    with open(path, 'w', encoding='utf-8') as f:
        f.write(page)


# ---- main -----------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description='Nothing below zero: art from Certify Part R')
    ap.add_argument('--cert', default=None, help='path to cert_b33m.json (optional; compared with the embedded copy)')
    ap.add_argument('--out', default='out', help='output folder (default: out)')
    ap.add_argument('--n', type=int, default=64, help='alpha steps between 0 and alpha* (default 64)')
    ap.add_argument('--no-film', action='store_true', help='skip floor.mp4')
    ap.add_argument('--fresh', action='store_true', help='ignore cached spectra')
    args = ap.parse_args()
    N = args.n
    if N < 8 or N > 400:
        die('--n must be between 8 and 400')
    NS = N + max(2, int(round(0.156 * N))) + 1
    os.makedirs(args.out, exist_ok=True)

    # certificate
    sites, x, alpha = parse_embedded()
    prov = 'the copy embedded in floor.py (no certificate file was found beside it, so it was not compared with the released file)'
    path = find_cert(args.cert)
    if path:
        try:
            fs, fx, fa, sha = parse_file(path)
        except Exception as e:      # unreadable file: say so, draw from the embedded copy
            fs = None
            log('could not read %s (%s); using the embedded copy' % (path, e))
        if fs is not None:
            name = html.escape(os.path.basename(path))
            same = (fs == sites and fx == x and fa == alpha)
            pinned = (sha == NOTE_SHA256)
            if same and pinned:
                prov = 'identical to %s, whose sha256 is the one pinned in the note (%s&hellip;)' % (name, sha[:12])
            elif same:
                prov = ('identical in content to %s (its sha256 %s&hellip; is not the one pinned in the note)'
                        % (name, sha[:12]))
            elif pinned:
                sites, x, alpha = fs, fx, fa
                prov = ('read from %s (sha256 pinned in the note, %s&hellip;); the copy embedded in floor.py differed '
                        'and was discarded' % (name, sha[:12]))
            else:
                prov = ('the copy embedded in floor.py; %s was found but is neither the pinned file nor equal to '
                        'the copy, and was ignored' % name)
    log('couplings: ' + html.unescape(prov))
    n = len(sites)
    if n != 16:
        die('this piece is written for the 16-spin certificate b33m (got %d sites)' % n)
    dimers, other_pairs, other_classes = exact_checks(sites, x, alpha)
    nz = sum(1 for v in x.values() if v != 0)
    log('exact checks passed: (C1) on every class, (C2) on all %d dimer pairs, E_C = -3/2, dimer weights > 0; '
        '%d nonzero weights, %d of them on pairs that are not bonds of H (%d classes)'
        % (len(dimers) * (len(dimers) - 1) // 2, nz, other_pairs, other_classes))
    dset = set(dimers)
    dimer_terms = [(i, j, float(v)) for (i, j), v in sorted(x.items()) if (i, j) in dset]
    inter_terms = [(i, j, float(v)) for (i, j), v in sorted(x.items()) if (i, j) not in dset and v != 0]
    alpha_f = float(alpha)
    amax = alpha_f * (NS - 1) / N

    # spectra (cached)
    key = hashlib.sha256(repr((sorted((k, str(v)) for k, v in x.items()), str(alpha), N, NS)).encode()).hexdigest()
    cache = os.path.join(args.out, 'floor_spectra.npz')
    lev = None
    if os.path.isfile(cache) and not args.fresh:
        try:
            z = np.load(cache)
            if z['key'].item() == key:
                lev = [z['S%d' % S] for S in range(n // 2 + 1)]
                log('spectra read from %s' % cache)
        except Exception:
            lev = None
    if lev is None:
        log('computing all 2^%d levels of K(alpha) at %d values of alpha in [0, %.4f] ...' % (n, NS, amax))
        lev = compute_spectra(n, dimer_terms, inter_terms, N, NS)
        try:
            np.savez(cache, key=np.array(key), **{'S%d' % S: lev[S] for S in range(len(lev))})
        except Exception as e:
            log('could not write the cache (%s); continuing' % e)
    nsec = len(lev)
    dims = [int(E.shape[1]) for E in lev]
    nstr = sum(dims)
    if any(E.shape[0] != NS for E in lev) or sum((2 * S + 1) * dims[S] for S in range(nsec)) != 1 << n:
        die('spectra have the wrong shape')

    # what the numbers say, and refusal to draw if they contradict the certified statement
    low = np.empty(NS)          # lowest level other than the dimer state's
    zero_err = 0.0
    for k in range(NS):
        e0 = lev[0][k]
        jD = int(np.argmin(np.abs(e0)))
        zero_err = max(zero_err, abs(float(e0[jD])))
        cands = [float(np.delete(e0, jD).min())] + [float(lev[S][k].min()) for S in range(1, nsec)]
        low[k] = min(cands)
        if k == N:
            gapS = int(np.argmin(cands))
    gap = float(low[N])
    if zero_err > 1e-8:
        die('the dimer state is not a zero level for every alpha (error %.2e); bug, nothing drawn' % zero_err)
    if float(low[:N + 1].min()) < -1e-8:
        die('a level below zero at alpha <= alpha* (%.3e): this contradicts the certified inequality, '
            'so this script is wrong; nothing drawn' % float(low[:N + 1].min()))
    if abs(gap - NOTE_GAP) > 1e-5:
        die('lowest level above zero at alpha* is %.8f, the note gives %.8f; they should agree; nothing drawn'
            % (gap, NOTE_GAP))
    log('at alpha*: dimer level %.1e; lowest other level %.8f in sector S = %d (note: %.8f, floating point)'
        % (zero_err, gap, gapS, NOTE_GAP))
    kc = None
    for k in range(N + 1, NS):
        if low[k] < 0:
            kc = k
            break
    if kc is None:
        cross_txt = ('the theorem says nothing, and in this window no strand of this path goes below zero '
                     '(floating point)')
        log('no level below zero up to alpha = %.4f' % amax)
    else:
        a0, a1 = alpha_f * (kc - 1) / N, alpha_f * kc / N
        cross_txt = ('strands of this decomposition go below zero; the first is seen between &alpha; = %.4f '
                     'and %.4f (floating point)' % (a0, a1))
        log('past alpha*: first level below zero between alpha = %.4f and %.4f; lowest level at alpha = %.4f is %.5f'
            % (a0, a1, amax, float(low[-1])))
    emin = min(float(E.min()) for E in lev)
    emax = max(float(E.max()) for E in lev)
    span = emax - min(emin, 0.0)
    ylo = min(emin, 0.0) - 0.035 * span
    yhi = emax + 0.02 * span

    # still
    png = os.path.join(args.out, 'floor.png')
    render_still(lev, png, N, NS, ylo, yhi)
    write_svg(os.path.join(args.out, 'floor.svg'), alpha, amax, ylo, yhi, nstr, n)
    log('wrote %s and floor.svg' % png)

    # interactive
    caption = (
        '<p>Each strand is one energy level of the cluster operator '
        'K(&alpha;) = &Sigma;<sub>dimers</sub> x<sub>d</sub>(S&middot;S + &frac34;) + '
        '(&alpha;/&alpha;*) &Sigma;<sub>other pairs</sub> x<sub>ij</sub> S<sub>i</sub>&middot;S<sub>j</sub>, '
        'with the %d rational weights of cert_b33m.json (%d of them on pairs that are not bonds of H). '
        'Its translates sum to H(&alpha;) &minus; E<sub>D</sub>.</p>'
        '<p>Across: &alpha; = J&prime;/J from 0 to %.3f. Up: energy above the dimer state. In depth: total spin '
        'S = 0&hellip;%d, S = 0 in front; %s strands, a strand in sheet S standing for 2S+1 levels, %s in all. '
        'The flat strand at zero is the dimer singlet state.</p>'
        '<p>The theorem is the wall at &alpha;* = %s: K(&alpha;*) &ge; 0 is what the two exact checkers certify, '
        'K(0) &ge; 0 because every dimer weight is positive, and K is affine in &alpha;, so no strand is below zero '
        'anywhere left of the wall. Right of the wall %s. That is where this certificate stops, not where the '
        'dimer phase does.</p>'
        '<p>Drawn in floating point: numpy eigenvalues at %d values of &alpha;, straight segments between. '
        'Lowest strand above zero at &alpha;*: %.8f (the note gives %.8f, also floating point, not certified). '
        'Sharing the dimer terms over translates by the certificate\'s own dimer weights is a choice of this drawing. '
        'Couplings: %s. The picture is not the proof. doi:%s</p>'
        % (nz, other_pairs, amax, nsec - 1, format(nstr, ','), format(1 << n, ','), alpha, cross_txt,
           NS, gap, NOTE_GAP, prov, DOI))
    meta = {
        'N': N, 'NS': NS, 'dims': dims, 'ylo': ylo, 'yhi': yhi, 'alphaMax': amax, 'alphaStar': alpha_f,
        'alphaText': str(alpha), 'colors': COLORS[:nsec],
        'sub': 'All %s levels of the %d-spin certificate, from J&prime;/J = 0 to %s and past it'
               % (format(1 << n, ','), n, alpha),
        'caption': caption,
    }
    hpath = os.path.join(args.out, 'floor.html')
    write_html(hpath, lev, meta)
    log('wrote %s (%.1f MB)' % (hpath, os.path.getsize(hpath) / 1e6))

    # film
    if not args.no_film:
        mp4 = os.path.join(args.out, 'floor.mp4')
        try:
            ok = make_film(lev, mp4, N, NS, ylo, yhi)
        except Exception as e:      # the film is a bonus; never lose the still and the page over it
            ok = False
            log('film failed: %s: %s' % (type(e).__name__, e))
        log('wrote %s' % mp4 if ok else 'no film written')
    log('done.  open %s' % hpath)


if __name__ == '__main__':
    main()
