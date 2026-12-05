#!/usr/bin/env python3
"""Every syndrome, once.

The complete lookup (coset-leader) decoder of the Part K certificates of
05oz/certify, one pixel per syndrome.  For distance 5: 24 detectors,
2^24 = 16,777,216 syndromes, a 4096 x 4096 image.  x = detectors 0..11 read
as a binary number, y = detectors 12..23.

The lookup-table decoder is Tomita and Svore's (Phys. Rev. A 90 (2014),
062320).  The detector error models were produced with Stim (Craig Gidney),
used as an untrusted generator.  The character sum by which Part K computes
the exact P_L has a classical coset-enumerator lineage (Jurrius and
Pellikaan).  Part K's note credits all three.

Exact (integers):
  * the decoder table, by the certificate's FIFO breadth-first search
    (mechanisms in canonical order, first assignment wins);
  * for every syndrome the weight of the lightest fault set of each of the
    two logical answers (a breadth-first search over F_2^(n+1));
  * checks against the certificate: mechanism-list hash, spanning, circuit
    distance, the uncorrectable counts A_w at low weight (d=5: w <= 5 by
    enumeration; d=3: the whole A_w and N_w spectra over all 2^23 fault sets).
Floating point:
  * the joint distribution of (syndrome, observable) under the certificate's
    independent-mechanism model, by 77 convolutions; the per-syndrome failure
    probability; its sum is compared with the certificate's exact P_L.
The proof is the certificate; this script draws, it does not certify.

Writes into pieces/: syndromes.png (+ layers), syndromes_small.png,
syndromes_sheet.png, syndromes_d3.png, syndromes.mp4, syndromes.svg,
syndromes.html, syndromes.json, syndromes.md.

Usage: python3 src/syndromes.py [--certs DIR] [--out pieces] [--quick] [--no-film]
Needs numpy; ffmpeg for the film.  Python standard library otherwise.
"""
import argparse, hashlib, json, math, os, struct, subprocess, sys, time, zlib
import urllib.request
from fractions import Fraction
import numpy as np

COMMIT = "00f50ddc718a56408e164c7c9c89be7f6f2ff20c"
RAW = "https://raw.githubusercontent.com/05oz/certify/" + COMMIT + "/wedge2-certificates/"
D5A = "certificate_d5_r1_p1over1000_exact.json"
D5B = "certificate_d5_r1_p1over100_exact.json"
D3 = "certificate_d3_r1_p1over1000_exact.json"
RODDS = 6.0          # decades at which the odds palette saturates (chosen)
T0 = time.time()


def log(msg):
    print("[%6.1fs] %s" % (time.time() - T0, msg), flush=True)


def need(cond, msg):
    if not cond:
        print("CHECK FAIL: " + msg, flush=True)
        sys.exit(1)


# ---------------------------------------------------------------- input
def load(name, dirs):
    text = None
    for d in dirs:
        p = os.path.join(d, name)
        if os.path.isfile(p):
            text = open(p, encoding="utf-8").read()
            log("read " + p)
            break
    if text is None:
        log("not found locally, fetching " + RAW + name)
        text = urllib.request.urlopen(RAW + name, timeout=60).read().decode("utf-8")
    c = json.loads(text)
    mech = c["mechanisms"]
    lines = ["%d:%d:%d/%d" % (q["det"], q["obs"], q["p_num"], q["p_den"]) for q in mech]
    h = hashlib.sha256(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()
    need(h == c["mechanism_list_sha256"], "mechanism list hash mismatch in " + name)
    need(len(mech) == c["num_mechanisms"] and c["num_observables"] == 1, "bad counts in " + name)
    return {
        "cert": c, "name": name, "n": c["num_detectors"], "m": len(mech),
        "dets": np.array([q["det"] for q in mech], np.int64),
        "obs": np.array([q["obs"] for q in mech], np.int64),
        "p": np.array([q["p_num"] / q["p_den"] for q in mech], np.float64),
        "PL": Fraction(int(c["P_L_exact"]["num"]), int(c["P_L_exact"]["den"])),
        "plabel": c["model"]["p"], "tag": "p" + c["model"]["p"].split("/")[1],
        "dist": c["circuit_level_distance"],
    }


# ---------------------------------------------------------------- exact layer
def fifo_table(n, dets, obs):
    """The certificate's decoder: FIFO BFS, canonical order, first assignment wins.
    Vectorised: a new syndrome t takes the smallest key (position of parent in
    the frontier) * m + (mechanism index), which is the first assignment."""
    S = 1 << n
    m = len(dets)
    BIG = np.iinfo(np.int64).max
    depth = np.full(S, 255, np.uint8)
    pred = np.zeros(S, np.uint8)
    best = np.full(S, BIG, np.int64)
    depth[0] = 0
    F = np.zeros(1, np.int64)
    counts = [1]
    L = 0
    while True:
        key0 = np.arange(F.size, dtype=np.int64) * m
        for j in range(m):
            t = F ^ dets[j]
            un = depth[t] == 255
            if not un.any():
                continue
            t = t[un]
            k = key0[un] + j
            b = k < best[t]
            best[t[b]] = k[b]
        new = np.flatnonzero(best != BIG)
        if new.size == 0:
            break
        k = best[new]
        o = np.argsort(k, kind="stable")
        new = new[o]
        k = k[o]
        pred[new] = pred[F[k // m]] ^ obs[k % m].astype(np.uint8)
        L += 1
        depth[new] = L
        best[new] = BIG
        counts.append(int(new.size))
        F = new
        log("  decoder search: weight %d, %d syndromes" % (L, new.size))
    return depth, pred, counts


def class_dist(n, dets, obs):
    """dist[(b << n) | s] = least |F| with syndrome s and observable flip b."""
    v = dets | (obs << n)
    N = 2 << n
    dist = np.full(N, 255, np.uint8)
    dist[0] = 0
    F = np.zeros(1, np.int64)
    L = 0
    while F.size:
        for j in range(len(v)):
            t = F ^ v[j]
            t = t[dist[t] == 255]
            if t.size:
                dist[t] = L + 1
        L += 1
        F = np.flatnonzero(dist == L)
        if F.size:
            log("  both answers: weight %d, %d classes" % (L, F.size))
    return dist


def low_counts(n, v, pred, wmax):
    """Uncorrectable fault sets of weight 1..wmax by direct enumeration."""
    S = 1 << n
    m = len(v)
    last = np.arange(m)
    u = v.copy()
    out = {}
    for w in range(1, wmax + 1):
        if w > 1:
            pu, pl = [], []
            for j in range(1, m):
                x = u[last < j] ^ v[j]
                pu.append(x)
                pl.append(np.full(x.size, j, np.int16))
            u = np.concatenate(pu)
            last = np.concatenate(pl)
        out[w] = int(np.count_nonzero(pred[u & (S - 1)] != (u >> n)))
    return out


def all_sets(n, v):
    """(u, weight) for every one of the 2^m fault sets (small m only)."""
    u = np.zeros(1, np.int64)
    w = np.zeros(1, np.int64)
    for j in range(len(v)):
        u = np.concatenate([u, u ^ v[j]])
        w = np.concatenate([w, w + 1])
    return u, w


# ---------------------------------------------------------------- float layer
def joint(n, dets, obs, p):
    """P[(b << n) | s] under the independent-mechanism model, float64."""
    v = dets | (obs << n)
    N = 2 << n
    P = np.zeros(N)
    P[0] = 1.0
    idx = np.arange(N, dtype=np.int64)
    ix = np.empty_like(idx)
    tmp = np.empty_like(P)
    for j in range(len(v)):
        np.bitwise_xor(idx, v[j], out=ix)
        np.take(P, ix, out=tmp, mode="clip")
        tmp *= p[j]
        P *= 1.0 - p[j]
        P += tmp
    return P


# ---------------------------------------------------------------- palettes (chosen)
COOL = [(0, (236, 246, 255)), (0.45, (96, 170, 232)), (0.8, (36, 74, 160)), (1, (16, 26, 84))]
WARM = [(0, (255, 250, 214)), (0.45, (252, 176, 60)), (0.8, (214, 72, 40)), (1, (120, 22, 30))]
HOT = [(0, (0, 0, 4)), (0.25, (58, 16, 108)), (0.5, (164, 44, 96)), (0.75, (244, 126, 24)),
       (1, (252, 255, 166))]
ODDW = [(0, (6, 8, 14)), (0.5, (206, 44, 34)), (1, (255, 226, 110))]
ODDC = [(0, (6, 8, 14)), (0.5, (28, 96, 140)), (1, (150, 214, 236))]
BG = (7, 8, 12)


def ramp(anchors, t):
    t = np.atleast_1d(np.asarray(t, float))
    xs = [a[0] for a in anchors]
    return np.stack([np.interp(t, xs, [a[1][c] for a in anchors]) for c in range(3)], -1)


def pal_weight(maxd):
    P = np.zeros((256, 3))
    t = np.minimum(np.arange(32) / max(maxd, 1), 1.0)
    P[:32] = ramp(COOL, t)      # index = weight            (the two answers differ)
    P[32:64] = ramp(WARM, t)    # index = 32 + weight       (tie)
    return np.rint(P).astype(np.uint8)


def pal_margin(dist):
    P = np.zeros((256, 3))
    g = np.arange(dist + 1)
    P[:dist + 1] = ramp(HOT, 1.0 - 0.92 * g / dist)
    return np.rint(P).astype(np.uint8)


def pal_log():
    P = np.zeros((256, 3))
    P[0] = BG
    P[1:] = ramp(HOT, np.arange(255) / 254.0)
    return np.rint(P).astype(np.uint8)


def pal_odds():
    t = (np.arange(256) - 127.5) / 127.5
    P = np.where((t < 0)[:, None], ramp(ODDW, -t), ramp(ODDC, t))
    return np.rint(P).astype(np.uint8)


# ---------------------------------------------------------------- the table
def table(certs):
    c = certs[0]
    n, m, dets, obs = c["n"], c["m"], c["dets"], c["obs"]
    for cc in certs[1:]:
        need(cc["n"] == n and (cc["dets"] == dets).all() and (cc["obs"] == obs).all(),
             "the certificates do not share one mechanism structure")
    S = 1 << n
    h = n // 2
    lowm = (1 << h) - 1
    kinds = [int(np.count_nonzero((dets & ~lowm) == 0)), int(np.count_nonzero((dets & lowm) == 0))]
    kinds.append(m - kinds[0] - kinds[1])
    log("d=%d: %d detectors, %d mechanisms, %d syndromes" % (c["cert"]["model"]["distance"], n, m, S))
    log("  mechanisms within detectors 0..%d: %d; within %d..%d: %d; across: %d"
        % (h - 1, kinds[0], h, n - 1, kinds[1], kinds[2]))

    depth, pred, counts = fifo_table(n, dets, obs)
    need(bool((depth != 255).all()), "the masks do not span the syndrome space")
    dist = class_dist(n, dets, obs)
    need(bool((dist != 255).all()), "the (mask, observable) vectors do not span")
    s = np.arange(S, dtype=np.int64)
    pb = pred.astype(np.int64)
    own = dist[(pb << n) | s]
    oth = dist[((1 - pb) << n) | s]
    need(bool((own == depth).all()), "decoder answer is not a lightest explanation")
    need(bool((oth >= depth).all()), "other answer lighter than the decoder's")
    gap = oth - depth
    dmin = int(dist[S])
    need(dmin == c["dist"], "circuit distance %d, certificate says %d" % (dmin, c["dist"]))
    need(int(gap.max()) <= dmin, "margin exceeds the circuit distance")
    maxd = int(depth.max())
    need(maxd < 32, "weights above 31 need a larger palette")
    log("  circuit distance from the table: %d (certificate: %d)   heaviest lightest explanation: %d"
        % (dmin, c["dist"], maxd))

    v = dets | (obs << n)
    A, bu = {}, None
    if m <= 24:
        bu = all_sets(n, v)
        u, w = bu
        Aw = np.bincount(w[pred[u & (S - 1)] != (u >> n)], minlength=m + 1)
        Nw = np.bincount(w[u == S], minlength=m + 1)
        cert = c["cert"]
        need(all(int(Aw[k]) == int(cert["A_w_full_spectrum"][str(k)]) for k in range(m + 1)),
             "A_w spectrum of this table differs from the certificate")
        need(all(int(Nw[k]) == int(cert["N_w_logical_spectrum"][str(k)]) for k in range(m + 1)),
             "N_w spectrum differs from the certificate")
        mn = np.full(2 * S, 255, np.int64)
        np.minimum.at(mn, u, w)
        need(bool((mn == dist).all()), "class weights differ from full enumeration")
        A = {k: int(Aw[k]) for k in range(m + 1)}
        acheck = "all 2^%d fault sets enumerated: the whole A_w and N_w spectra equal the certificate's" % m
    else:
        wmax = max(k for k in range(1, 9) if math.comb(m, k) <= 3 * 10 ** 7)
        A = low_counts(n, v, pred, wmax)
        for k in range(1, wmax + 1):
            need(A[k] == int(c["cert"]["A_w_full_spectrum"][str(k)]),
                 "A_%d of this table is %d, certificate says %s"
                 % (k, A[k], c["cert"]["A_w_full_spectrum"][str(k)]))
        acheck = "A_w for w <= %d by enumeration equal the certificate's: %s" % (
            wmax, ", ".join("A_%d = %d" % (k, A[k]) for k in range(1, wmax + 1) if A[k]))
    log("  " + acheck)

    ties_by = np.bincount(depth[gap == 0], minlength=maxd + 1)
    by_margin = np.bincount(gap, minlength=dmin + 1)
    ties = int(ties_by.sum())
    log("  ties: %d of %d (%.3f%%)" % (ties, S, 100.0 * ties / S))
    log("  syndromes by margin 0..%d: %s" % (dmin, [int(x) for x in by_margin]))

    shape = (1 << (n - h), 1 << h)
    t = {"certs": certs, "n": n, "m": m, "S": S, "shape": shape, "maxd": maxd, "dist": dmin,
         "counts": counts, "ties_by": [int(x) for x in ties_by], "ties": ties,
         "by_margin": [int(x) for x in by_margin], "kinds": kinds, "acheck": acheck,
         "palw": pal_weight(maxd), "palm": pal_margin(dmin),
         "widx": (depth + 32 * (gap == 0)).astype(np.uint8).reshape(shape),
         "midx": gap.astype(np.uint8).reshape(shape), "ps": []}

    for cc in certs:
        log("  p = %s: joint distribution, %d convolutions (floating point)" % (cc["plabel"], m))
        P = joint(n, dets, obs, cc["p"])
        need(abs(float(P.sum()) - 1.0) < 1e-9, "joint distribution does not sum to 1")
        if bu is not None:
            pr = np.ones(1)
            for j in range(m):
                pr = np.concatenate([pr * (1.0 - cc["p"][j]), pr * cc["p"][j]])
            B = np.bincount(bu[0], weights=pr, minlength=2 * S)
            need(bool(np.allclose(B, P, rtol=1e-9, atol=0.0)), "joint distribution differs from enumeration")
        Pl = np.where(pred == 0, P[:S], P[S:])     # the table's answer is right
        Po = np.where(pred == 0, P[S:], P[:S])     # the table's answer is wrong
        del P
        PLf = float(Po.sum())
        PLc = float(cc["PL"])
        rel = abs(PLf - PLc) / PLc
        need(rel < 1e-9, "sum over the table %.15e, certificate %.15e" % (PLf, PLc))
        cs = np.cumsum(np.sort(Po)[::-1])
        ks = [int(np.searchsorted(cs, f * cs[-1]) + 1) for f in (0.5, 0.9, 0.99)]
        wrong = Po > Pl * (1.0 + 1e-9)
        und = int(np.count_nonzero(np.abs(Po - Pl) <= 1e-9 * np.maximum(Po, Pl)))
        PLbest = float(np.minimum(Pl, Po).sum())
        share = np.bincount(gap, weights=Po, minlength=dmin + 1) / PLf
        wrong_by = np.bincount(gap[wrong], minlength=dmin + 1)
        lf = np.log10(Po)
        lo, hi = float(lf.min()), float(lf.max())
        li = np.clip(1 + np.floor((lf - lo) * (254.0 / (hi - lo))), 1, 255).astype(np.uint8)
        r = np.log10(Pl) - lf
        oi = np.rint(127.5 + 127.5 * np.clip(r / RODDS, -1.0, 1.0)).astype(np.uint8)
        d = {"label": cc["plabel"], "tag": cc["tag"], "PL_float": PLf, "PL_cert": PLc,
             "PL_shadow": cc["cert"]["P_L_exact"]["decimal_shadow"], "rel": rel,
             "k50": ks[0], "k90": ks[1], "k99": ks[2], "wrong": int(np.count_nonzero(wrong)),
             "undecided": und, "PL_best": PLbest, "share_by_margin": [float(x) for x in share],
             "wrong_by_margin": [int(x) for x in wrong_by], "lo": lo, "hi": hi,
             "lidx": li.reshape(shape), "oidx": oi.reshape(shape)}
        t["ps"].append(d)
        log("    sum over the table %.12e   certificate %.12e   relative difference %.1e"
            % (PLf, PLc, rel))
        log("    half of P_L sits on %d syndromes, 90%% on %d, 99%% on %d" % tuple(ks))
        log("    share of P_L by margin 0..%d: %s" % (dmin, ["%.4f" % x for x in share]))
        log("    table's answer is the less likely one at %d syndromes (by margin: %s); "
            "%d undecided in floating point" % (d["wrong"], d["wrong_by_margin"], und))
        log("    a table that always gave the likelier answer: P_L ~ %.9e (floating point, not certified)"
            % PLbest)
    return t


# ---------------------------------------------------------------- output helpers
def write_png(path, arr, palette=None):
    arr = np.ascontiguousarray(arr, dtype=np.uint8)
    h, w = arr.shape[:2]
    raw = arr.reshape(h, -1)
    rows = np.zeros((h, raw.shape[1] + 1), np.uint8)
    rows[:, 1:] = raw

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n")
        f.write(chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2 if palette is None else 3, 0, 0, 0)))
        if palette is not None:
            f.write(chunk(b"PLTE", np.ascontiguousarray(palette, dtype=np.uint8).tobytes()))
        f.write(chunk(b"IDAT", zlib.compress(rows.tobytes(), 6)))
        f.write(chunk(b"IEND", b""))
    log("wrote %s (%d x %d, %.1f MB)" % (path, w, h, os.path.getsize(path) / 1e6))


def small_rgb(idx, pal, k):
    H, W = idx.shape[0] // k, idx.shape[1] // k
    out = np.zeros((H, W, 3), np.float32)
    for ch in range(3):
        out[..., ch] = pal[:, ch][idx].reshape(H, k, W, k).mean(axis=(1, 3), dtype=np.float32)
    return out


FONT = {
    "A": ".XXX. X...X X...X XXXXX X...X X...X X...X", "B": "XXXX. X...X X...X XXXX. X...X X...X XXXX.",
    "C": ".XXX. X...X X.... X.... X.... X...X .XXX.", "D": "XXXX. X...X X...X X...X X...X X...X XXXX.",
    "E": "XXXXX X.... X.... XXXX. X.... X.... XXXXX", "F": "XXXXX X.... X.... XXXX. X.... X.... X....",
    "G": ".XXX. X...X X.... X.XXX X...X X...X .XXXX", "H": "X...X X...X X...X XXXXX X...X X...X X...X",
    "I": ".XXX. ..X.. ..X.. ..X.. ..X.. ..X.. .XXX.", "J": "..XXX ...X. ...X. ...X. ...X. X..X. .XX..",
    "K": "X...X X..X. X.X.. XX... X.X.. X..X. X...X", "L": "X.... X.... X.... X.... X.... X.... XXXXX",
    "M": "X...X XX.XX X.X.X X.X.X X...X X...X X...X", "N": "X...X XX..X X.X.X X..XX X...X X...X X...X",
    "O": ".XXX. X...X X...X X...X X...X X...X .XXX.", "P": "XXXX. X...X X...X XXXX. X.... X.... X....",
    "Q": ".XXX. X...X X...X X...X X.X.X X..X. .XX.X", "R": "XXXX. X...X X...X XXXX. X.X.. X..X. X...X",
    "S": ".XXXX X.... X.... .XXX. ....X ....X XXXX.", "T": "XXXXX ..X.. ..X.. ..X.. ..X.. ..X.. ..X..",
    "U": "X...X X...X X...X X...X X...X X...X .XXX.", "V": "X...X X...X X...X X...X X...X .X.X. ..X..",
    "W": "X...X X...X X...X X.X.X X.X.X XX.XX X...X", "X": "X...X X...X .X.X. ..X.. .X.X. X...X X...X",
    "Y": "X...X X...X .X.X. ..X.. ..X.. ..X.. ..X..", "Z": "XXXXX ....X ...X. ..X.. .X... X.... XXXXX",
    "0": ".XXX. X...X X..XX X.X.X XX..X X...X .XXX.", "1": "..X.. .XX.. ..X.. ..X.. ..X.. ..X.. .XXX.",
    "2": ".XXX. X...X ....X ...X. ..X.. .X... XXXXX", "3": "XXXXX ...X. ..X.. ...X. ....X X...X .XXX.",
    "4": "...X. ..XX. .X.X. X..X. XXXXX ...X. ...X.", "5": "XXXXX X.... XXXX. ....X ....X X...X .XXX.",
    "6": "..XX. .X... X.... XXXX. X...X X...X .XXX.", "7": "XXXXX ....X ...X. ..X.. .X... .X... .X...",
    "8": ".XXX. X...X X...X .XXX. X...X X...X .XXX.", "9": ".XXX. X...X X...X .XXXX ....X ...X. .XX..",
    ",": "..... ..... ..... ..... .XX.. ..X.. .X...", ".": "..... ..... ..... ..... ..... .XX.. .XX..",
    "+": "..... ..X.. ..X.. XXXXX ..X.. ..X.. .....", "=": "..... ..... XXXXX ..... XXXXX ..... .....",
    "/": "....X ....X ...X. ..X.. .X... X.... X....", ":": "..... .XX.. .XX.. ..... .XX.. .XX.. .....",
    "_": "..... ..... ..... ..... ..... ..... XXXXX", "-": "..... ..... ..... XXXXX ..... ..... .....",
    "%": "XX..X XX..X ...X. ..X.. .X... X..XX X..XX",
}
STRIP = 56


def text_strip(lines, W, scale=3):
    st = np.zeros((STRIP, W, 3), np.uint8)
    st[:] = BG
    for i, line in enumerate(lines):
        y = 5 + i * (7 * scale + 5)
        x = 12
        for ch in line.upper():
            if x + 5 * scale > W:
                break
            g = FONT.get(ch)
            if g is not None:
                a = np.array([[q == "X" for q in row] for row in g.split()], bool)
                a = a.repeat(scale, 0).repeat(scale, 1)
                st[y:y + 7 * scale, x:x + 5 * scale][a] = (200, 205, 215)
            x += 6 * scale
    return st


def frames(t, smalls, k):
    S = t["S"]
    widx = t["widx"]
    palw = t["palw"].astype(np.float32)
    H, W = widx.shape[0] // k, widx.shape[1] // k
    cache = {}

    def out(img, cap):
        if cap not in cache:
            cache[cap] = text_strip(cap, W)
        fr = np.empty((H + STRIP, W, 3), np.uint8)
        fr[:H] = np.clip(img, 0, 255).astype(np.uint8)
        fr[H:] = cache[cap]
        return fr

    base = np.zeros((H, W, 3), np.float32)
    cum = 0
    for L in range(t["maxd"] + 1):
        cn = (widx == L).reshape(H, k, W, k).sum(axis=(1, 3)).astype(np.float32)
        ct = (widx == 32 + L).reshape(H, k, W, k).sum(axis=(1, 3)).astype(np.float32)
        C = (cn[..., None] * palw[L] + ct[..., None] * palw[32 + L]) / float(k * k)
        lit = (cn + ct) > 0
        fl = lit[..., None].astype(np.float32) * (255.0 * (1.0 - float(lit.mean())) ** 2)
        cum += t["counts"][L]
        cap = ("WEIGHT %d   +%s   %s OF %s" % (L, format(t["counts"][L], ","), format(cum, ","), format(S, ",")),
               "LIGHTEST EXPLANATION OF EACH SYNDROME   WARM = TIE")
        for f in range(10):
            x = (f + 1) / 10.0
            e = x * x * (3.0 - 2.0 * x)
            yield out(base + C * e + fl * (1.0 - x) ** 2, cap)
        base += C
        fr = out(base, cap)
        for f in range(20):
            yield fr
    for f in range(30):
        yield fr
    seq = [("margin", ("MARGIN: EXTRA FAULTS THE OTHER ANSWER NEEDS",
                       "BRIGHT = 0 = TIE   %s TIES" % format(t["ties"], ",")))]
    for d in t["ps"]:
        seq.append(("where_" + d["tag"], ("WHERE P_L SITS   P = %s   LOG SCALE" % d["label"],
                                          "HALF OF P_L ON %s SYNDROMES" % format(d["k50"], ","))))
    for d in t["ps"]:
        seq.append(("odds_" + d["tag"], ("ODDS THE TABLE IS RIGHT   P = %s" % d["label"],
                                         "BLUE = RIGHT  RED = WRONG MORE OFTEN   %s RED" % format(d["wrong"], ","))))
    seq.append(("weight", ("EVERY SYNDROME, ONCE   DISTANCE 5",
                           "DECODER: TOMITA AND SVORE  ERROR MODELS: STIM, C. GIDNEY")))
    prev = base
    for name, cap in seq:
        nxt = smalls[name]
        for f in range(6):
            x = (f + 1) / 6.0
            yield out(prev * (1.0 - x) + nxt * x, cap)
        fr = out(nxt, cap)
        for f in range(90):
            yield fr
        prev = nxt


def write_film(path, gen, W, H, fps=24):
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
           "-s", "%dx%d" % (W, H), "-r", str(fps), "-i", "-", "-c:v", "libx264", "-preset", "medium",
           "-crf", "22", "-pix_fmt", "yuv420p", "-movflags", "+faststart", path]
    try:
        pr = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    except OSError as e:
        log("film skipped: could not start ffmpeg (%s)" % e)
        return False
    nf = 0
    try:
        for fr in gen:
            pr.stdin.write(fr.tobytes())
            nf += 1
        pr.stdin.close()
    except (BrokenPipeError, OSError) as e:
        log("film: ffmpeg stopped reading (%s)" % e)
    ok = pr.wait() == 0
    if ok:
        log("wrote %s (%d frames, %.1f s, %.1f MB)" % (path, nf, nf / fps, os.path.getsize(path) / 1e6))
    else:
        log("film failed: ffmpeg returned an error")
    return ok


def write_svg(path, t):
    maxd, S = t["maxd"], t["S"]
    pw = t["palw"]
    o = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1024 1256" '
         'font-family="Menlo,Consolas,monospace" font-size="13" fill="#cfd3dc">',
         '<rect width="1024" height="1256" fill="#07080c"/>',
         '<image href="syndromes_small.png" x="0" y="0" width="1024" height="1024"/>',
         '<text x="12" y="1050" font-size="16" fill="#ffffff">Every syndrome, once</text>',
         '<text x="12" y="1070">The distance-5 lookup decoder of Part K: %s syndromes; each pixel here is '
         'the mean of 16.</text>' % format(S, ","),
         '<text x="12" y="1088">x: detectors 0 to 11 as a binary number. y: detectors 12 to 23. '
         'Syndrome 0 is the top left corner.</text>',
         '<text x="12" y="1118" fill="#9aa1ae">weight of the lightest explanation</text>']
    sw = 1000.0 / (maxd + 1)
    for d in range(maxd + 1):
        x = 12 + d * sw
        o.append('<text x="%.1f" y="1136" font-size="11">%d</text>' % (x + 2, d))
        o.append('<rect x="%.1f" y="1142" width="%.1f" height="16" fill="rgb(%d,%d,%d)"/>'
                 % (x, sw - 2, pw[d][0], pw[d][1], pw[d][2]))
        o.append('<rect x="%.1f" y="1160" width="%.1f" height="16" fill="rgb(%d,%d,%d)"/>'
                 % (x, sw - 2, pw[32 + d][0], pw[32 + d][1], pw[32 + d][2]))
        o.append('<text x="%.1f" y="1190" font-size="8">%d</text>' % (x + 2, t["counts"][d]))
        o.append('<text x="%.1f" y="1202" font-size="8" fill="#f0b060">%d</text>' % (x + 2, t["ties_by"][d]))
    o.append('<text x="12" y="1224" fill="#9aa1ae">upper row: one answer is lighter; lower row: tie, the '
             'search order decides. Counts: syndromes, of which ties (%s in all).</text>' % format(t["ties"], ","))
    o.append('<text x="12" y="1246" fill="#9aa1ae">The lookup-table decoder is Tomita and Svore\'s; the detector '
             'error models were produced with Stim (Craig Gidney).</text>')
    o.append('</svg>')
    open(path, "w", encoding="utf-8").write("\n".join(o) + "\n")
    log("wrote " + path)


def write_md(path, t5, t3):
    L = []
    if t5 is not None:
        S, pc = t5["S"], 100.0 * t5["ties"] / t5["S"]
        L += ["## Every syndrome, once", "", "![syndromes](pieces/syndromes_small.png)", "",
              "The whole lookup decoder of Part K's distance-5 certificates: %s syndromes, one pixel each in "
              "[`pieces/syndromes.png`](pieces/syndromes.png) (4096 x 4096; the image above is the mean of "
              "4 x 4 blocks). A syndrome's column is detectors 0 to 11 read as a binary number and its row is "
              "detectors 12 to 23. Blue, light to dark, is the number of faults in the lightest fault set that "
              "explains the syndrome, 0 to %d. A warm colour marks the %s syndromes (%.2f%%) at which the "
              "lightest explanations of the two logical answers weigh the same, so the answer is set by the "
              "order of the decoder's search." % (format(S, ","), t5["maxd"], format(t5["ties"], ","), pc), "",
              "The script rebuilds the table by the certificate's breadth-first search, in integers. "
              "Its table gives circuit distance %d, as certified; %s. The proof is the certificate."
              % (t5["dist"], t5["acheck"]), "",
              "The lookup-table decoder is Tomita and Svore's (Phys. Rev. A 90 (2014), 062320). The detector "
              "error models were produced with Stim (Craig Gidney), used as an untrusted generator. The "
              "character sum by which Part K computes the exact P_L has a classical coset-enumerator lineage "
              "(Jurrius and Pellikaan).", ""]
        for d in t5["ps"]:
            L += ["At p = %s (floating point): the per-syndrome failure probabilities sum to %.12e, against "
                  "the certificate's exact %s (relative difference %.0e). Half of P_L sits on %s syndromes, "
                  "90%% on %s. Ties carry %.2f%% of P_L. The table's answer is the less likely of the two at "
                  "%s syndromes; a table that always gave the likelier answer would have P_L ~ %.6e. "
                  "That last figure is not certified."
                  % (d["label"], d["PL_float"], d["PL_shadow"], d["rel"], format(d["k50"], ","),
                     format(d["k90"], ","), 100.0 * d["share_by_margin"][0], format(d["wrong"], ","),
                     d["PL_best"]), ""]
        L += ["Margin: [`pieces/syndromes_margin.png`](pieces/syndromes_margin.png) . where P_L sits: "
              "`pieces/syndromes_p1000.png`, `pieces/syndromes_p100.png` . odds the table is right: "
              "`pieces/syndromes_odds_p1000.png`, `pieces/syndromes_odds_p100.png` . labels: "
              "[`pieces/syndromes.svg`](pieces/syndromes.svg) . film: [`pieces/syndromes.mp4`](pieces/syndromes.mp4) "
              ". in a browser, from a local copy, with nothing to load: [`pieces/syndromes.html`](pieces/syndromes.html), "
              "which carries no table, only the mechanism lists, the stated distance, a 13-digit decimal of each "
              "P_L and the colours, and builds the table itself.", "",
              "Source: [`src/syndromes.py`](src/syndromes.py)", ""]
    L += ["### Computed, proved, chosen (for src/README.md)", "",
          "- Computed in integers: the decoder table (FIFO breadth-first search of the certificate's "
          "`decoder_spec`), the lightest weight of each logical answer at every syndrome, the tie set, "
          "the counts by weight.",
          "- Computed in floating point: the joint distribution of syndrome and observable, the "
          "per-syndrome failure probability, the odds, the count of syndromes where the table gives the "
          "less likely answer, and the P_L of the likelier-answer table. None of these is certified.",
          "- Proved: nothing by this script. The exact P_L, the spectra and the distance are the "
          "certificate's, checked by `check_wedge2.py`.",
          "- Given by the certificate: the detector numbering. Chosen: reading detectors 0-11 as x and "
          "12-23 as y in plain binary order (%s), all colours, the log scale and its range (the data's "
          "own minimum and maximum), the %g-decade saturation of the odds palette, the 4 x 4 block mean of "
          "the small image and the film, the white flash on blocks that receive a new syndrome in the film."
          % ("the mechanism list has %d mechanisms inside the first half, %d inside the second, %d across"
             % tuple((t5 or t3)["kinds"]), RODDS), ""]
    if t3 is not None:
        L += ["Distance 3 (`pieces/syndromes_d3.png`, 16 x 16 syndromes, each drawn 64 x 64): %s."
              % t3["acheck"], ""]
    open(path, "w", encoding="utf-8").write("\n".join(L))
    log("wrote " + path)


# ---------------------------------------------------------------- the page
def page_code(t, label):
    c = t["certs"][0]
    return {"label": label, "n": t["n"], "dist": c["dist"],
            "dets": [int(x) for x in c["dets"]], "obs": [int(x) for x in c["obs"]],
            "palw": t["palw"][:64].tolist(), "palm": t["palm"][:c["dist"] + 1].tolist(),
            "ps": [{"label": cc["plabel"], "p": [float(x) for x in cc["p"]],
                    "PL": cc["cert"]["P_L_exact"]["decimal_shadow"]} for cc in t["certs"]]}


HTML = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Every syndrome, once</title>
<style>
html,body{margin:0;height:100%;background:#07080c;color:#cfd3dc;font:12.5px/1.5 ui-monospace,Menlo,Consolas,monospace}
#wrap{display:flex;height:100%}
#view{flex:1;position:relative;overflow:hidden;cursor:crosshair;touch-action:none;min-width:0}
#cv{position:absolute;left:0;top:0;transform-origin:0 0}
#side{width:370px;box-sizing:border-box;padding:14px 16px;overflow:auto;border-left:1px solid #20242e}
h1{font-size:15px;margin:0 0 6px;color:#fff;font-weight:600}
p{margin:6px 0;color:#9aa1ae}b{color:#e8eaf0;font-weight:600}
label{display:block;margin:2px 0;cursor:pointer}
select,button{font:inherit;color:#e8eaf0;background:#141821;border:1px solid #2a3040;border-radius:3px;padding:2px 6px}
input[type=range]{width:100%}
hr{border:0;border-top:1px solid #20242e;margin:10px 0}
pre{margin:0;white-space:pre-wrap;color:#cfd3dc;font:inherit}
#status,#note{color:#f0b060}#status{min-height:1.5em}
@media(max-width:800px){#wrap{flex-direction:column}#side{width:auto;height:46%;border-left:0;border-top:1px solid #20242e}}
</style></head><body>
<div id="wrap"><div id="view"><canvas id="cv" width="16" height="16"></canvas></div>
<div id="side">
<h1>Every syndrome, once</h1>
<p>The lookup decoder of Part K of <b>05oz/certify</b>, whole: one pixel for each syndrome. Column: the first half
of the detectors read as a binary number; row: the second half. This page carries no table, only the certificates'
mechanism lists, their stated distance, a 13-digit decimal of each P_L and the colours, and builds the table here,
by the certificate's breadth-first search. Scroll to zoom, drag to move, point at a
pixel to read it. The probabilities are floating point; the proof is the certificate.</p>
<p>The lookup-table decoder is Tomita and Svore's (Phys. Rev. A 90, 062320, 2014). The detector error models were
produced with Stim (Craig Gidney). Part K's exact P_L comes from a character sum with a classical coset-enumerator
lineage (Jurrius and Pellikaan).</p>
<div id="note"></div><div id="status"></div>
<p>table <select id="code"></select></p>
<label><input type="radio" name="layer" value="weight" checked> weight of the lightest explanation (blue); warm = tie</label>
<label><input type="radio" name="layer" value="margin"> margin: extra faults the other answer needs (bright = 0)</label>
<label><input type="radio" name="layer" value="where"> where P_L sits (log scale)</label>
<label><input type="radio" name="layer" value="odds"> odds the table is right (blue) or wrong (red)</label>
<p>p <select id="psel"></select></p>
<p>weights up to <b id="wlab"></b> <button id="play">fill in by weight</button>
<input id="wmax" type="range" min="0" max="1" value="1"></p>
<hr><pre id="stats"></pre><hr><pre id="info">point at a syndrome</pre>
</div></div>
<script>
"use strict";
const DATA=__DATA__;
const $=id=>document.getElementById(id);
const tick=()=>new Promise(r=>setTimeout(r,0));
const fmt=x=>x.toLocaleString("en-US");
const view=$("view"),cv=$("cv"),ctx=cv.getContext("2d");
let T=null,layer="weight",maxW=255,busy=false,img=null,z=1,tx=0,ty=0;
function say(s){$("status").textContent=s;}
function pack(p){const a=new Uint32Array(p.length);for(let i=0;i<p.length;i++)a[i]=(0xff000000|(p[i][2]<<16)|(p[i][1]<<8)|p[i][0])>>>0;return a;}
const PLOG=pack(DATA.pall),PODD=pack(DATA.palo),BLACK=0xff0c0807;

async function build(key){
  const c=DATA.codes[key],n=c.n,S=1<<n,N=2*S,m=c.dets.length,side=1<<(n>>1);
  const dets=Int32Array.from(c.dets),obs=Uint8Array.from(c.obs);
  say("building the "+c.label+" table: "+fmt(S)+" syndromes");await tick();
  const depth=new Uint8Array(S).fill(255),pred=new Uint8Array(S),via=new Uint8Array(S);
  let q=new Int32Array(S),head=0,tail=1,next=1<<20;depth[0]=0;
  while(head<tail){
    const s=q[head++],ps=pred[s],dl=depth[s]+1;
    for(let j=0;j<m;j++){const t=s^dets[j];if(depth[t]===255){depth[t]=dl;pred[t]=ps^obs[j];via[t]=j;q[tail++]=t;}}
    if(head>=next){next+=1<<20;say("breadth-first search: "+fmt(head)+" of "+fmt(S));await tick();}
  }
  if(tail!==S)throw new Error("the masks do not span the syndrome space");
  q=null;
  let d2=new Uint8Array(N).fill(255);const v=new Int32Array(m);
  for(let j=0;j<m;j++)v[j]=dets[j]|(obs[j]<<n);
  d2[0]=0;let found=1;
  for(let L=0;found<N;L++){
    const before=found;
    for(let u=0;u<N;u++)if(d2[u]===L)for(let j=0;j<m;j++){const t=u^v[j];if(d2[t]===255){d2[t]=L+1;found++;}}
    if(found===before)throw new Error("the two answers do not span");
    say("lightest explanation of each answer: weight "+(L+1)+", "+fmt(found)+" of "+fmt(N));await tick();
  }
  const gap=new Uint8Array(S),hist=[],thist=[];let maxd=0,ties=0;
  for(let s=0;s<S;s++){
    const d=depth[s],own=d2[s|(pred[s]<<n)],oth=d2[s|((1-pred[s])<<n)];
    if(own!==d||oth<d)throw new Error("table inconsistent at syndrome "+s);
    const g=oth-d;gap[s]=g;if(d>maxd)maxd=d;hist[d]=(hist[d]||0)+1;if(!g){ties++;thist[d]=(thist[d]||0)+1;}
  }
  const dist=d2[S];d2=null;
  return {key,c,n,S,side,m,dets,obs,depth,pred,via,gap,maxd,ties,hist,thist,dist,P:null,pi:-1,
          pw:pack(c.palw),pm:pack(c.palm)};
}

async function loadP(i){
  const c=T.c,n=T.n,S=T.S,N=2*S,m=T.m,p=c.ps[i].p;
  if(!T.P)T.P=new Float64Array(N);
  const P=T.P;P.fill(0);P[0]=1;T.pi=-1;
  for(let j=0;j<m;j++){
    const vj=T.dets[j]|(T.obs[j]<<n),pj=p[j],qj=1-pj,hb=1<<(31-Math.clz32(vj));
    for(let u=0;u<N;u++){if(u&hb)continue;const t=u^vj,a=P[u],b=P[t];P[u]=qj*a+pj*b;P[t]=qj*b+pj*a;}
    if(j%4===3){say("p = "+c.ps[i].label+": mechanism "+(j+1)+" of "+m);await tick();}
  }
  let sum=0,comp=0,lo=Infinity,hi=-Infinity,dis=0;
  for(let s=0;s<S;s++){
    const a=P[s],b=P[S+s],f=T.pred[s]?a:b,g=a+b-f;
    const y=f-comp,t2=sum+y;comp=(t2-sum)-y;sum=t2;
    const lf=Math.log10(f);if(lf<lo)lo=lf;if(lf>hi)hi=lf;if(f>g*(1+1e-9))dis++;
  }
  T.pi=i;T.PL=sum;T.lo=lo;T.hi=hi;T.dis=dis;
}

function render(){
  if(!T||!img)return;
  const S=T.S,depth=T.depth,gap=T.gap,pred=T.pred,P=T.P,px=new Uint32Array(img.data.buffer);
  if(layer==="weight"){const pw=T.pw;for(let s=0;s<S;s++){const d=depth[s];px[s]=d>maxW?BLACK:pw[Math.min(d,31)+(gap[s]?0:32)];}}
  else if(layer==="margin"){const pm=T.pm;for(let s=0;s<S;s++)px[s]=depth[s]>maxW?BLACK:pm[Math.min(gap[s],pm.length-1)];}
  else if(T.pi<0){return;}
  else if(layer==="where"){const k=254/(T.hi-T.lo),lo=T.lo;
    for(let s=0;s<S;s++){const f=pred[s]?P[s]:P[S+s];let i=1+Math.floor((Math.log10(f)-lo)*k);px[s]=PLOG[i<1?1:i>255?255:i];}}
  else{const R=DATA.R;
    for(let s=0;s<S;s++){const a=P[s],b=P[S+s];let t=(pred[s]?Math.log10(b/a):Math.log10(a/b))/R;t=t<-1?-1:t>1?1:t;px[s]=PODD[Math.round(127.5+127.5*t)];}}
  ctx.putImageData(img,0,0);
}

function stats(){
  const c=T.c;let s=c.label+": "+c.n+" detectors, "+T.m+" mechanisms,\n"+fmt(T.S)+" syndromes\n";
  s+="circuit distance from the table: "+T.dist+" (certificate: "+c.dist+")\n";
  s+="ties: "+fmt(T.ties)+" ("+(100*T.ties/T.S).toFixed(2)+"%)\n\nweight    syndromes  of which ties\n";
  for(let d=0;d<=T.maxd;d++)s+=String(d).padStart(6)+fmt(T.hist[d]||0).padStart(13)+fmt(T.thist[d]||0).padStart(15)+"\n";
  if(T.pi>=0){const p=c.ps[T.pi];
    s+="\np = "+p.label+" (floating point)\nsum over the table: "+T.PL.toExponential(11)+"\ncertificate, rounded: "+p.PL+
       "\nthe table's answer is the less likely\none at "+fmt(T.dis)+" syndromes\n";}
  $("stats").textContent=s;
}

function info(s){
  const n=T.n,d=T.depth[s],g=T.gap[s],fired=[],chain=[];
  for(let b=0;b<n;b++)if(s>>b&1)fired.push(b);
  let t=s;while(t){const j=T.via[t],ds=[];for(let b=0;b<n;b++)if(T.dets[j]>>b&1)ds.push(b);chain.push("{"+ds.join(",")+"}"+(T.obs[j]?"*":""));t^=T.dets[j];}
  let o="syndrome "+s+"\ndetectors fired: "+(fired.join(" ")||"none")+"\nlightest explanation: "+d+" fault"+(d===1?"":"s")+"\n  "+(chain.join(" ")||"(none)")+
    "\n  (the detectors each fault flips;\n   * flips the observable)\ntable's answer: observable "+(T.pred[s]?"flipped":"not flipped")+
    "\nthe other answer needs "+(d+g)+" faults\n  "+(g?"margin "+g:"tie: the search order decides");
  if(T.pi>=0){const a=T.P[s],b=T.P[T.S+s],f=T.pred[s]?a:b;
    o+="\n\np = "+T.c.ps[T.pi].label+"\nP(this syndrome)          "+(a+b).toExponential(4)+"\nP(table wrong | syndrome) "+(f/(a+b)).toExponential(4)+"\nshare of P_L              "+(f/T.PL).toExponential(4);}
  $("info").textContent=o;
}

function place(){cv.style.transform="translate("+tx+"px,"+ty+"px) scale("+z+")";cv.style.imageRendering=z>=1?"pixelated":"auto";}
function fit(){const r=view.getBoundingClientRect();z=0.96*Math.min(r.width,r.height)/T.side;tx=(r.width-z*T.side)/2;ty=(r.height-z*T.side)/2;place();}
view.addEventListener("wheel",e=>{e.preventDefault();if(!T)return;
  const r=view.getBoundingClientRect(),mx=e.clientX-r.left,my=e.clientY-r.top;
  const z2=Math.min(200,Math.max(0.02,z*Math.exp(-e.deltaY*0.0015))),g=z2/z;
  tx=mx-(mx-tx)*g;ty=my-(my-ty)*g;z=z2;place();},{passive:false});
let drag=null;
view.addEventListener("pointerdown",e=>{drag=[e.clientX,e.clientY];try{view.setPointerCapture(e.pointerId);}catch(x){}});
view.addEventListener("pointerup",()=>{drag=null;});
view.addEventListener("pointercancel",()=>{drag=null;});
view.addEventListener("pointermove",e=>{if(!T)return;
  if(drag){tx+=e.clientX-drag[0];ty+=e.clientY-drag[1];drag=[e.clientX,e.clientY];place();}
  if(busy)return;
  const r=cv.getBoundingClientRect(),x=Math.floor((e.clientX-r.left)/r.width*T.side),y=Math.floor((e.clientY-r.top)/r.height*T.side);
  if(x>=0&&y>=0&&x<T.side&&y<T.side)info(y*T.side+x);});
window.addEventListener("resize",()=>{if(T)fit();});

async function refresh(){
  if(!T||busy)return;busy=true;
  try{
    if(layer==="where"||layer==="odds"){const i=+$("psel").value;if(T.pi!==i)await loadP(i);}
    render();stats();say("");
  }catch(e){say("could not build this layer here: "+e.message);}
  busy=false;
}
async function openTable(key){
  busy=true;T=null;img=null;
  try{T=await build(key);}
  catch(e){busy=false;
    if(key!=="d3"&&DATA.codes.d3){$("note").textContent="The "+DATA.codes[key].label+" table could not be built here ("+e.message+"); showing distance 3.";$("code").value="d3";return openTable("d3");}
    say("failed: "+e.message);return;}
  cv.width=cv.height=T.side;img=ctx.createImageData(T.side,T.side);
  const ps=$("psel");ps.innerHTML="";T.c.ps.forEach((p,i)=>{const o=document.createElement("option");o.value=i;o.textContent=p.label;ps.appendChild(o);});
  maxW=T.maxd;$("wmax").max=T.maxd;$("wmax").value=T.maxd;$("wlab").textContent=T.maxd;
  fit();busy=false;await refresh();
}
document.querySelectorAll("input[name=layer]").forEach(r=>{r.onchange=()=>{layer=r.value;refresh();};});
$("psel").onchange=refresh;
$("code").onchange=()=>{if(busy){$("code").value=T?T.key:$("code").value;return;}openTable($("code").value);};
$("wmax").oninput=e=>{maxW=+e.target.value;$("wlab").textContent=maxW;if(T&&!busy)render();};
$("play").onclick=async()=>{if(!T||busy)return;
  for(let w=0;w<=T.maxd;w++){maxW=w;$("wmax").value=w;$("wlab").textContent=w;render();await new Promise(r=>setTimeout(r,450));}};
for(const k in DATA.codes){const o=document.createElement("option");o.value=k;o.textContent=DATA.codes[k].label;$("code").appendChild(o);}
const small=(navigator.deviceMemory&&navigator.deviceMemory<4)||/Mobi|Android/i.test(navigator.userAgent);
const first=(!small&&DATA.codes.d5)?"d5":(DATA.codes.d3?"d3":"d5");
if(small&&DATA.codes.d5)$("note").textContent="Showing distance 3; the distance-5 table needs about 0.6 GB. Choose it above to try.";
$("code").value=first;openTable(first);
</script></body></html>
"""


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--certs", default=None, help="directory holding the three certificate JSONs")
    ap.add_argument("--out", default="pieces")
    ap.add_argument("--quick", action="store_true", help="distance 3 only (a few seconds)")
    ap.add_argument("--no-film", action="store_true")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    dirs = [d for d in [a.certs, ".", "inputs", "wedge2-certificates", "certify/wedge2-certificates",
                        "../certify/wedge2-certificates", os.path.join(here, "..", "inputs"),
                        os.path.join(here, "..", "..", "certify", "wedge2-certificates")] if d]
    os.makedirs(a.out, exist_ok=True)
    P = lambda name: os.path.join(a.out, name)
    pall, palo = pal_log(), pal_odds()
    nums, codes = {}, {}

    def record(key, t):
        nums[key] = {k: t[k] for k in ("n", "m", "S", "maxd", "dist", "counts", "ties_by", "ties",
                                       "by_margin", "kinds", "acheck")}
        nums[key]["p"] = [{k: v for k, v in d.items() if k not in ("lidx", "oidx")} for d in t["ps"]]

    # distance 3: the whole pipeline, checked against full enumeration
    t3 = table([load(D3, dirs)])
    record("d3", t3)
    write_png(P("syndromes_d3.png"), t3["widx"].repeat(64, 0).repeat(64, 1), t3["palw"])
    codes["d3"] = page_code(t3, "distance 3 (256 syndromes)")

    t5 = None
    if not a.quick:
        t5 = table([load(D5A, dirs), load(D5B, dirs)])
        record("d5", t5)
        layers = {"weight": (t5["widx"], t5["palw"], "syndromes.png"),
                  "margin": (t5["midx"], t5["palm"], "syndromes_margin.png")}
        for d in t5["ps"]:
            layers["where_" + d["tag"]] = (d["lidx"], pall, "syndromes_%s.png" % d["tag"])
            layers["odds_" + d["tag"]] = (d["oidx"], palo, "syndromes_odds_%s.png" % d["tag"])
        k = t5["shape"][0] // 1024
        smalls = {}
        for name, (idx, pal, fn) in layers.items():
            write_png(P(fn), idx, pal)
            smalls[name] = small_rgb(idx, pal, k)
        write_png(P("syndromes_small.png"), np.rint(smalls["weight"]).astype(np.uint8))
        tags = [d["tag"] for d in t5["ps"]]
        half = lambda x: x.reshape(512, 2, 512, 2, 3).mean(axis=(1, 3))
        rows = [np.concatenate([half(smalls[nm]) for nm in
                                [first] + [pre + tg for pre in ("where_", "odds_")]], axis=1)
                for first, tg in zip(("weight", "margin"), tags)]
        write_png(P("syndromes_sheet.png"), np.rint(np.concatenate(rows, axis=0)).astype(np.uint8))
        write_svg(P("syndromes.svg"), t5)
        codes = {"d5": page_code(t5, "distance 5 (16,777,216 syndromes)"), "d3": codes["d3"]}
        if not a.no_film:
            log("film: 1024 x %d, 24 frames a second" % (1024 + STRIP))
            need(write_film(P("syndromes.mp4"), frames(t5, smalls, k), 1024, 1024 + STRIP),
                 "the film was not written (--no-film skips it)")

    data = {"codes": codes, "pall": pall.tolist(), "palo": palo.tolist(), "R": RODDS}
    open(P("syndromes.html"), "w", encoding="utf-8").write(HTML.replace("__DATA__", json.dumps(data)))
    log("wrote %s (%.0f kB)" % (P("syndromes.html"), os.path.getsize(P("syndromes.html")) / 1e3))
    json.dump(nums, open(P("syndromes.json"), "w"), indent=1)
    log("wrote " + P("syndromes.json"))
    write_md(P("syndromes.md"), t5, t3)
    log("ALL CHECKS PASSED" + (" (distance 3 only)" if a.quick else ""))


if __name__ == "__main__":
    main()
