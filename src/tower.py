#!/usr/bin/env python3
"""One codeword at eight sizes.

The object is the codeword W13 of Certify Part P, a word of weight 13 of C(E[6],384), together
with its images under reduction modulo x^q + 1 for q = 192, 96, 48, 24, 12, 6 and 3. These are
the eight lifting sizes of set index 1 (note.md, section 2). Reduction modulo x^q + 1 is a ring
map from F2[x]/(x^2q + 1) to F2[x]/(x^q + 1) that sends x^(E mod 2q) to x^(E mod q) and adds
positions t and t + q of every block (note.md, section 3, argument (B), "folding"). The note uses
it for the 4-layer codes. This script does not rely on the argument: at every size it expands
the six checks from the exponents and tests them.

THE DRAWING. Round 1 (lifting.py) drew one lifting: position t at the angle t of 384, block j on
ring j, the six check rows on the six outer rings, and each bit joined to the checks it enters
by a line that turns forward by E_ij positions. Here that drawing is made at all eight sizes and
the sizes are stacked on a cone. The level of size q has radius and height proportional to q, so
one position has the same arc length at every size and each level is the level above at half the
scale. Position 0 of every size lies on one line through the apex.

Between two levels, the bit at position t of size 2q is joined to its image, position t mod q
of size q. The line stays on the cone of its block and turns forward by its own angle, t of 2q,
while the scale halves; so it arrives at the angle 2t of 2q, which is t mod q of q, and the two
positions t and t + q arrive at the same point. Where two bits of one block arrive together
their sum is zero; that point is drawn as an empty ring and no line leaves it.

Bright: the word and its seven reductions. Faint: the same lines for every cyclic shift x^k of
the word, at every size (the lace on each level, and the fold lines on the cones of the blocks
of the word), and all 34 * q positions of each level.

tower.svg is the object seen along the axis of the cone. tower.html is the object in space
(three.js r180 from cdn.jsdelivr.net): a slow dive from size 384 to size 3 and back.
Keys: 1-8 go to a size, space pauses or resumes, x multiplies the word by x once per step,
l f d b h toggle the shifts, the fold lines, the positions, the glow and the text.

WHERE THE EXPONENTS COME FROM. As in round 1. The word is read from certs/words.json at run
time. The table of the standard is not in the certify repository. The entries of rows 1 to 6 on
the ten blocks of this word are printed in note.md, section 4, "Rows 7 and 8, q = 384", and are
written out below as E_NOTE; a block of the word that a row does not list has no entry in that
row. If the environment variable BG1_TABLE names the table file written by
nr-ldpc-certificates/bg1tab.py, its SHA-256 is checked against words.json and E_NOTE is checked
against it on every block of the word. The pictures are the same with or without that file.

Checked before anything is written: the entry W13 is in C(E[6],384), q = 384, weight 13, 13
distinct bits, none in blocks 1 and 2; the sizes are a chain of halvings; at every size the
reduced word is not zero, folding step by step equals folding at once, every check position of
the six rows receives an even number of bits, and the same holds for every cyclic shift.
The weights of the reduced words are computed and printed, not assumed.

The reduced words are not entries of words.json and check_words.py does not test them. They are
tested here, from the exponents printed in the note.

Stated constants, not in the inputs: the ring radii (R_IN, R_OUT, GAP; R_IN is above R_OUT / 2
so that the sizes do not overlap when seen along the axis), the height of the cone, the choice
of radius and height proportional to q, the alignment of position 0, the colours, widths and
segment counts, the camera path, the glow, and the duration of a step.

Run from the repository root:  CERTIFY=../certify python3 src/tower.py
Writes tower.html and tower.svg beside this file.

doi:10.5281/zenodo.24737984
"""
import hashlib
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CERTIFY = os.environ.get("CERTIFY", "../certify")
WORDS = os.path.join(CERTIFY, "nr-ldpc-certificates", "certs", "words.json")
TABLE = os.environ.get("BG1_TABLE")     # optional: the 6 x 28 table file written by bg1tab.py

WORD_ID = "W13"
CODE = "C(E[6],384)"
Q = 384                                 # lifting size of the word (note.md, section 2)
QS = [384, 192, 96, 48, 24, 12, 6, 3]   # the lifting sizes of set index 1 (note.md, section 2)
LAYERS = 6                              # rows of E[6]
NBLOCKS = 28                            # E[j] has 22 + j columns (note.md, section 2)
PUNCTURED = 2                           # blocks 1 and 2 are not transmitted (note.md, section 2)

# Entries E_ij of the table on the blocks of the word; row i and block j numbered from 1.
# Transcribed from nr-ldpc-paper/note.md, section 4, "Rows 7 and 8, q = 384":
#   row 1:  E = 181, 216, 288, 17, 1, 0   in columns 6, 7, 11, 13, 23, 24
#   row 2:  E = 144, 331, 342, 0, 0, 0    in columns 6, 9, 13, 23, 24, 25
#   row 3:  E = 256, 161, 160, 129, 0, 0  in columns 6, 7, 9, 11, 25, 26
#   row 4:  E = 199, 56, 132, 231, 1, 0   in columns 7, 9, 11, 13, 23, 26
#   row 5:  "has no entry in any block of the word"
#   row 6:  E = 166, 157, 0               in columns 13, 23, 28
E_NOTE = {
    1: {6: 181, 7: 216, 11: 288, 13: 17, 23: 1, 24: 0},
    2: {6: 144, 9: 331, 13: 342, 23: 0, 24: 0, 25: 0},
    3: {6: 256, 7: 161, 9: 160, 11: 129, 25: 0, 26: 0},
    4: {7: 199, 9: 56, 11: 132, 13: 231, 23: 1, 26: 0},
    5: {},
    6: {13: 166, 23: 157, 28: 0},
}

# ---- stated constants (none of these is in the inputs) ----
# One level, in units in which its outermost check row has radius 1:
R_IN = 0.56             # radius of block 1
R_OUT = 1.0             # radius of check row 6
GAP = 2.5               # ring spacings between block 28 and check row 1
DR = (R_OUT - R_IN) / (NBLOCKS - 1 + GAP + LAYERS - 1)
CONE_HEIGHT = 1.5       # height of the level of size 384 above the apex, same units
TURN_SEG = 96           # straight pieces per full turn of a line from a bit to a check
FOLD_SEG = 44           # straight pieces per full turn of a fold line
TAU = 2.0 * math.pi

BG, GRID, ORBIT, BIT = "#080b11", "#2f3948", "#6c7a91", "#f3ecdd"

# tower.svg, lengths in units of the level
W = 1600
C = W / 2.0
S = 780.0               # pixels per unit at size 384
DOT_R = 0.00125
ORBIT_W, ORBIT_OPACITY = 0.00065, 0.12
FABRIC_W, FABRIC_OPACITY = 0.0006, 0.07
EDGE_W, EDGE_OPACITY = 0.0028, 0.9
STRAND_W, STRAND_OPACITY = 0.0016, 0.8
BIT_R, HALO_R = 0.0060, 0.0094
CHECK_R, CHECK_W = 0.0055, 0.0021

# tower.html
VIEW = {"out": 1.9, "up": 1.5, "look": 0.78,        # camera, in units of the level it looks at
        "tauMin": -0.1, "tauMax": 6.5,              # the dive, in levels
        "period": 150.0, "turn": 0.07}              # seconds down and back; radians per second
SIZE3D = {"dot": 0.006, "edge": 0.0020, "strand": 0.0013, "bit": 0.0064, "check": 0.0056}
OPACITY3D = {"lace": 0.14, "fabric": 0.06}
BLOOM = {"strength": 0.7, "radius": 0.6, "threshold": 0.25}
STEP_SECONDS = 0.25     # one multiplication by x


def need(ok, why):
    """A failed check stops the script in every interpreter mode, including python -O."""
    if not ok:
        raise SystemExit("refusing to draw: " + why)


def hsv(h, s, v):
    h = (h % 360) / 60.0
    i = int(h) % 6
    f = h - int(h)
    p, q, t = v * (1 - s), v * (1 - s * f), v * (1 - s * (1 - f))
    r, g, b = ((v, t, p), (q, v, p), (p, v, t), (p, q, v), (t, p, v), (v, p, q))[i]
    return "#%02x%02x%02x" % (int(r * 255), int(g * 255), int(b * 255))


def row_colour(i):
    """Row 1 teal, then 30 degrees of hue per row, to rose at row 6 (as in round 1)."""
    return hsv(190 + 30 * (i - 1), 0.55, 0.96)


def read():
    try:
        with open(WORDS, "rb") as f:
            return json.loads(f.read().decode("utf-8"))
    except (OSError, ValueError) as err:
        raise SystemExit("refusing to draw: cannot read %s (%s); set CERTIFY to a clone of "
                         "05oz/certify" % (WORDS, err))


def parse(word):
    """'j:t,u' means that block j is x^t + x^u (the 'about' field of words.json)."""
    bits = []
    for item in word.split():
        j, ts = item.split(":")
        for t in ts.split(","):
            bits.append((int(j), int(t)))
    return bits


def fold(bits, q):
    """Reduction modulo x^q + 1 of every block: positions are taken modulo q and added over F2.
    Returns the bits of the image, and the positions at which an even number of bits arrive."""
    count = {}
    for (j, t) in bits:
        key = (j, t % q)
        count[key] = count.get(key, 0) + 1
    kept = sorted(k for k, n in count.items() if n % 2 == 1)
    gone = sorted(k for k, n in count.items() if n % 2 == 0)
    return kept, gone


def syndrome(bits, q):
    """(row, position) -> the bits that enter that check, at lifting size q."""
    hit = {}
    for i in sorted(E_NOTE):
        for (j, t) in bits:
            if j in E_NOTE[i]:
                hit.setdefault((i, (t + E_NOTE[i][j]) % q), []).append((j, t))
    return hit


def check_table(doc, support):
    """If the table file is supplied: its hash, and E_NOTE against it on the word's blocks."""
    if not TABLE:
        return False
    try:
        raw = open(TABLE, "rb").read()
        lines = raw.decode("ascii").split("\n")
        nr, nc = (int(v) for v in lines[0].split())
        tab = [[int(v) for v in lines[1 + i].split()] for i in range(nr)]
    except (OSError, ValueError, IndexError) as err:
        raise SystemExit("refusing to draw: cannot read the table file %s (%s)" % (TABLE, err))
    need(hashlib.sha256(raw).hexdigest() == doc.get("table_sha256"),
         "the table file does not have the SHA-256 recorded in words.json")
    need(nr >= LAYERS and nc >= NBLOCKS and all(len(r) == nc for r in tab),
         "the table file is not 6 rows by 28 columns")
    for i in range(1, LAYERS + 1):
        for j in support:
            v, want = tab[i - 1][j - 1], E_NOTE[i].get(j)
            if want is None:
                need(v < 0, "row %d has an entry in block %d that the note does not print" % (i, j))
            else:
                need(v >= 0 and v % Q == want % Q,
                     "row %d, block %d: the table and the note differ" % (i, j))
    return True


def check(doc):
    """What the pictures and their caption rely on. Returns the eight levels."""
    entries = [e for e in doc.get("words", []) if e.get("id") == WORD_ID]
    need(len(entries) == 1, "words.json does not hold exactly one entry " + WORD_ID)
    e = entries[0]
    need(e.get("code") == CODE and e.get("layers") == LAYERS and e.get("q") == Q,
         "the entry is not a word of C(E[6],384)")
    try:
        bits = parse(e["word"])
    except (KeyError, ValueError) as err:
        raise SystemExit("refusing to draw: the word cannot be parsed (%s)" % err)
    need(len(bits) == len(set(bits)) == e.get("weight") == 13,
         "the word does not have 13 distinct bits")
    need(all(1 <= j <= NBLOCKS and 0 <= t < Q for j, t in bits), "a bit is outside the code")
    need(sum(1 for j, t in bits if j <= PUNCTURED) == e.get("bits_in_blocks_1_2") == 0,
         "the word has a bit in blocks 1 and 2")
    support = sorted(set(j for j, t in bits))
    need(sorted(E_NOTE) == list(range(1, LAYERS + 1))
         and all(set(E_NOTE[i]) <= set(support) for i in E_NOTE)
         and all(0 <= v < Q for i in E_NOTE for v in E_NOTE[i].values()),
         "the exponents written in this script do not fit the word")
    with_table = check_table(doc, support)
    need(QS[0] == Q and all(QS[n] == 2 * QS[n + 1] for n in range(len(QS) - 1)),
         "the lifting sizes are not a chain of halvings from 384")
    levels = []
    cur = sorted(bits)
    for n, q in enumerate(QS):
        if n == 0:
            kept, gone = cur, []
        else:
            kept, gone = fold(cur, q)
            need(kept == fold(bits, q)[0],
                 "folding step by step and folding at once differ at size %d" % q)
        need(len(kept) > 0, "the word reduces to zero at size %d" % q)
        hit = syndrome(kept, q)
        need(all(len(v) % 2 == 0 for v in hit.values()),
             "at size %d a check of the reduced word does not vanish" % q)
        for k in range(1, q):
            shifted = [(j, (t + k) % q) for j, t in kept]
            need(all(len(v) % 2 == 0 for v in syndrome(shifted, q).values()),
                 "at size %d a cyclic shift of the reduced word is not a codeword" % q)
        edges = [(i, j, t, E_NOTE[i][j] % q)
                 for i in sorted(E_NOTE) for (j, t) in kept if j in E_NOTE[i]]
        levels.append({"q": q, "bits": kept, "gone": gone, "hit": hit, "edges": edges,
                       "lost": len(cur) - len(kept)})
        cur = kept
    return levels, with_table


# ---- geometry shared by both pictures ----

def r_block(j):
    return R_IN + (j - 1) * DR


def r_check(i):
    return R_IN + (NBLOCKS - 1 + GAP + (i - 1)) * DR


def polar(r, a):
    """Seen along the axis: position 0 at the top, positions run clockwise (y points down)."""
    return r * math.sin(a), -r * math.cos(a)


def edge_points(q, i, j, t, e):
    """In units of the level: from bit x^t of block j to check position t + e of row i, e
    positions forward at a constant rate while the radius runs from ring to ring."""
    n = max(1, int(math.ceil(TURN_SEG * e / float(q))))
    pts = []
    for k in range(n + 1):
        u = k / float(n)
        pts.append(polar(r_block(j) + (r_check(i) - r_block(j)) * u, TAU * (t + e * u) / q))
    return pts


def fold_points(frac):
    """A fold line for ring radius 1 and upper scale 1, from the position at the fraction
    frac = t / 2q of the turn: the angle grows from a to 2a while the scale halves."""
    a = TAU * frac
    n = 4 + int(math.ceil(FOLD_SEG * frac))
    pts = []
    for k in range(n + 1):
        s = k / float(n)
        pts.append(polar(2.0 ** (-s), a * (1.0 + s)))
    return pts


def depth(t, last):
    """The number of halvings (at most last) after which position t of size 384 is still a
    position: the largest m <= last with 2^m dividing t."""
    m = 0
    while m < last and t % (2 << m) == 0:
        m += 1
    return m


def path(pts, fmt="%.5f %.5f"):
    return "M" + "L".join(fmt % p for p in pts)


# ---- tower.svg: the object seen along the axis ----

def svg(levels):
    top = levels[0]["q"]
    last = len(levels) - 1
    o = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
         'width="%d" height="%d" viewBox="0 0 %d %d">' % (W, W, W, W)]
    o.append('<rect width="%d" height="%d" fill="%s"/>' % (W, W, BG))
    o.append('<defs>')
    o.append('<g id="sp">')                          # one spoke: position 0 of every ring
    for j in range(1, NBLOCKS + 1):
        if j <= PUNCTURED:
            o.append('<circle cx="0" cy="%.5f" r="%.5f" fill="none" stroke="%s" '
                     'stroke-width="%.5f"/>' % (-r_block(j), DOT_R, GRID, 0.4 * DOT_R))
        else:
            o.append('<circle cx="0" cy="%.5f" r="%.5f" fill="%s"/>' % (-r_block(j), DOT_R, GRID))
    for i in range(1, LAYERS + 1):
        o.append('<rect x="%.5f" y="%.5f" width="%.5f" height="%.5f" fill="%s"/>'
                 % (-DOT_R, -r_check(i) - DOT_R, 2 * DOT_R, 2 * DOT_R, GRID))
    o.append('</g>')
    for L, lev in enumerate(levels):                 # the lines of the word at each size
        o.append('<g id="o%d">' % L)
        for n, (i, j, t, e) in enumerate(lev["edges"]):
            o.append('<path id="e%d_%d" d="%s"/>' % (L, n, path(edge_points(lev["q"], i, j, t, e))))
        o.append('</g>')
    # Fold lines of all positions of size 384, grouped by depth. The fold lines from size
    # 384 / 2^L are those of the positions divisible by 2^L, at the scale 1 / 2^L.
    for m in range(last, -1, -1):
        o.append('<g id="F%d">' % m)
        for t in range(top):
            if depth(t, last) == m:
                o.append('<path d="%s"/>' % path(fold_points(t / float(top))))
        if m < last:
            o.append('<use xlink:href="#F%d"/>' % (m + 1))
        o.append('</g>')
    o.append('</defs>')
    o.append('<g transform="translate(%g %g) scale(%g)">' % (C, C, S))
    # faint: fold lines of every shift, on the cones of the blocks of the word
    o.append('<g fill="none" stroke="%s" stroke-opacity="%g">' % (ORBIT, FABRIC_OPACITY))
    for L in range(last):
        sig = levels[L]["q"] / float(top)
        for j in sorted(set(j for j, t in levels[L]["bits"])):
            o.append('<use xlink:href="#F%d" transform="scale(%.8f)" stroke-width="%.6f"/>'
                     % (L, sig * r_block(j), FABRIC_W / r_block(j)))
    o.append('</g>')
    # faint: all positions, and the lines of every shift, level by level
    for L, lev in enumerate(levels):
        q = lev["q"]
        o.append('<g transform="scale(%.8f)">' % (q / float(top)))
        o.append('<g>')
        for k in range(q):
            o.append('<use xlink:href="#sp" transform="rotate(%.4f)"/>' % (360.0 * k / q))
        o.append('</g>')
        o.append('<g fill="none" stroke="%s" stroke-width="%g" stroke-opacity="%g">'
                 % (ORBIT, ORBIT_W, ORBIT_OPACITY))
        for k in range(q):
            o.append('<use xlink:href="#o%d" transform="rotate(%.4f)"/>' % (L, 360.0 * k / q))
        o.append('</g>')
        o.append('</g>')
    # bright: the fold lines of the word
    o.append('<g fill="none" stroke="%s" stroke-opacity="%g" stroke-linecap="round" '
             'stroke-linejoin="round">' % (BIT, STRAND_OPACITY))
    for L in range(last):
        q = levels[L]["q"]
        sig = q / float(top)
        for (j, t) in levels[L]["bits"]:
            f = sig * r_block(j)
            pts = [(f * x, f * y) for (x, y) in fold_points(t / float(q))]
            o.append('<path d="%s" stroke-width="%.7f"/>' % (path(pts, "%.7f %.7f"), STRAND_W * sig))
    o.append('</g>')
    # bright: the word at each size
    for L, lev in enumerate(levels):
        q = lev["q"]
        o.append('<g transform="scale(%.8f)">' % (q / float(top)))
        o.append('<g fill="none" stroke-width="%g" stroke-opacity="%g" stroke-linecap="round" '
                 'stroke-linejoin="round">' % (EDGE_W, EDGE_OPACITY))
        for n, (i, j, t, e) in enumerate(lev["edges"]):
            o.append('<use xlink:href="#e%d_%d" stroke="%s"/>' % (L, n, row_colour(i)))
        o.append('</g>')
        for (i, p) in sorted(lev["hit"]):
            x, y = polar(r_check(i), TAU * p / q)
            o.append('<circle cx="%.5f" cy="%.5f" r="%g" fill="%s" stroke="%s" stroke-width="%g"/>'
                     % (x, y, CHECK_R, BG, row_colour(i), CHECK_W))
        for (j, t) in lev["gone"]:                   # two bits arrive here and cancel
            x, y = polar(r_block(j), TAU * t / q)
            o.append('<circle cx="%.5f" cy="%.5f" r="%g" fill="%s" stroke="%s" stroke-width="%g"/>'
                     % (x, y, BIT_R, BG, BIT, CHECK_W))
        for (j, t) in lev["bits"]:
            x, y = polar(r_block(j), TAU * t / q)
            o.append('<circle cx="%.5f" cy="%.5f" r="%g" fill="%s"/>' % (x, y, HALO_R, BG))
            o.append('<circle cx="%.5f" cy="%.5f" r="%g" fill="%s"/>' % (x, y, BIT_R, BIT))
        o.append('</g>')
    o.append('</g>')
    o.append('</svg>')
    return "\n".join(o) + "\n"


# ---- tower.html: the object in space ----

TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>One codeword at eight sizes</title>
<style>
html, body { margin: 0; height: 100%; background: #080b11; overflow: hidden; }
canvas { display: block; }
#hud, #msg { position: fixed; left: 18px; font: 12px/1.55 ui-monospace, Menlo, monospace; white-space: pre-wrap; }
#hud { bottom: 14px; color: #6c7a91; pointer-events: none; }
#hud b { color: #f3ecdd; font-weight: normal; }
#msg { top: 14px; color: #f3ecdd; max-width: 70ch; }
</style>
<script type="importmap">
{ "imports": { "three": "https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.module.js",
               "three/addons/": "https://cdn.jsdelivr.net/npm/three@0.180.0/examples/jsm/" } }
</script>
</head>
<body>
<div id="msg"></div>
<div id="hud"></div>
<script>
window.addEventListener('error', function (ev) {
  var m = document.getElementById('msg');
  if (m && !m.textContent) m.textContent = 'tower.html stopped: ' + (ev.message || ev.type);
});
window.addEventListener('unhandledrejection', function (ev) {
  var m = document.getElementById('msg');
  if (m && !m.textContent) m.textContent = 'tower.html stopped: ' + ev.reason;
});
</script>
<script type="module">
const DATA = /*TOWER_DATA*/;
const msg = document.getElementById('msg'), hud = document.getElementById('hud');

let THREE;
try {
  THREE = await import('three');
} catch (err) {
  msg.textContent = 'three.js r180 did not load from cdn.jsdelivr.net, so there is nothing to show here. The still picture is tower.svg.';
  throw err;
}
let OrbitControls = null;
try {
  OrbitControls = (await import('three/addons/controls/OrbitControls.js')).OrbitControls;
} catch (err) {
  console.warn('OrbitControls did not load; the tour and the keys still work.', err);
}

const TAU = 2 * Math.PI, QS = DATA.q, NL = QS.length, H = DATA.H, RB = DATA.rb, RC = DATA.rc, V = DATA.view;
const sigma = function (L) { return QS[L] / QS[0]; };

// A point of the cone: ring radius r and angle a in a level of scale s. Position 0 points
// to -z and positions run clockwise seen from above, as in tower.svg.
function P(r, a, s, target) {
  return (target || new THREE.Vector3()).set(s * r * Math.sin(a), s * H, -s * r * Math.cos(a));
}
// e = [row i, block j, position t, exponent]: from the bit to the check, exponent positions forward.
function edgePoint(L, e, u, target) {
  return P(RB[e[1]] + (RC[e[0]] - RB[e[1]]) * u, TAU * (e[2] + e[3] * u) / QS[L], sigma(L), target);
}
function edgeSegments(L, e) { return Math.max(1, Math.ceil(DATA.turnSeg * e[3] / QS[L])); }
// From level L to level L + 1: the angle grows from a to 2a while the scale halves.
function foldPoint(L, j, frac, s, target) {
  return P(RB[j], TAU * frac * (1 + s), sigma(L) * Math.pow(2, -s), target);
}
function foldSegments(frac) { return 4 + Math.ceil(DATA.foldSeg * frac); }

class EdgeCurve extends THREE.Curve {
  constructor(L, e) { super(); this.L = L; this.e = e; }
  getPoint(u, target) { return edgePoint(this.L, this.e, u, target); }
}
class FoldCurve extends THREE.Curve {
  constructor(L, j, frac) { super(); this.L = L; this.j = j; this.frac = frac; }
  getPoint(s, target) { return foldPoint(this.L, this.j, this.frac, s, target); }
}
function lineGeometry(pos) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  return g;
}

const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
renderer.setSize(window.innerWidth, window.innerHeight);
document.body.appendChild(renderer.domElement);
const scene = new THREE.Scene();
scene.background = new THREE.Color(DATA.colours.bg);
const camera = new THREE.PerspectiveCamera(45, window.innerWidth / window.innerHeight, 0.01, 50);

// faint: all 34 * q positions of every level
const dots = new THREE.Group();
scene.add(dots);
{
  const cGrid = new THREE.Color(DATA.colours.grid);
  const cPunct = new THREE.Color(DATA.colours.grid).multiplyScalar(0.45);
  const v = new THREE.Vector3();
  for (let L = 0; L < NL; L++) {
    const q = QS[L], s = sigma(L), pos = [], col = [];
    for (let k = 0; k < q; k++) {
      const a = TAU * k / q;
      for (let j = 1; j <= DATA.nblocks; j++) {
        P(RB[j], a, s, v);
        pos.push(v.x, v.y, v.z);
        const c = j <= DATA.punctured ? cPunct : cGrid;
        col.push(c.r, c.g, c.b);
      }
      for (let i = 1; i <= DATA.layers; i++) {
        P(RC[i], a, s, v);
        pos.push(v.x, v.y, v.z);
        col.push(cGrid.r, cGrid.g, cGrid.b);
      }
    }
    const g = lineGeometry(pos);
    g.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
    const m = new THREE.PointsMaterial({ size: DATA.size.dot * s, sizeAttenuation: true, vertexColors: true,
                                         transparent: true, opacity: 1, depthWrite: false });
    const pts = new THREE.Points(g, m);
    pts.renderOrder = 3;
    dots.add(pts);
  }
}

// faint: the lines of every cyclic shift of the word, at every size
const lace = new THREE.Group();
scene.add(lace);
{
  const mat = new THREE.LineBasicMaterial({ color: DATA.colours.orbit, transparent: true,
                                            opacity: DATA.opacity.lace, depthWrite: false });
  const a = new THREE.Vector3(), b = new THREE.Vector3();
  for (let L = 0; L < NL; L++) {
    const pos = [];
    for (const e of DATA.levels[L].edges) {
      const n = edgeSegments(L, e);
      for (let k = 0; k < n; k++) {
        edgePoint(L, e, k / n, a);
        edgePoint(L, e, (k + 1) / n, b);
        pos.push(a.x, a.y, a.z, b.x, b.y, b.z);
      }
    }
    const g = lineGeometry(pos);
    for (let k = 0; k < QS[L]; k++) {
      const o = new THREE.LineSegments(g, mat);
      o.rotation.y = -TAU * k / QS[L];
      o.renderOrder = 2;
      lace.add(o);
    }
  }
}

// faint: the fold lines of every cyclic shift, on the cones of the blocks of the word
const fabric = new THREE.Group();
scene.add(fabric);
{
  const mat = new THREE.LineBasicMaterial({ color: DATA.colours.orbit, transparent: true,
                                            opacity: DATA.opacity.fabric, depthWrite: false });
  const a = new THREE.Vector3(), b = new THREE.Vector3();
  for (let L = 0; L < NL - 1; L++) {
    const q = QS[L], pos = [];
    const blocks = Array.from(new Set(DATA.levels[L].bits.map(function (x) { return x[0]; })));
    for (const j of blocks) {
      for (let t = 0; t < q; t++) {
        const frac = t / q, n = foldSegments(frac);
        for (let k = 0; k < n; k++) {
          foldPoint(L, j, frac, k / n, a);
          foldPoint(L, j, frac, (k + 1) / n, b);
          pos.push(a.x, a.y, a.z, b.x, b.y, b.z);
        }
      }
    }
    const o = new THREE.LineSegments(lineGeometry(pos), mat);
    o.renderOrder = 1;
    fabric.add(o);
  }
}

// bright: the word at each size
const rowMat = DATA.colours.rows.map(function (c) { return c ? new THREE.MeshBasicMaterial({ color: c }) : null; });
const bitMat = new THREE.MeshBasicMaterial({ color: DATA.colours.bit });
const strandMat = new THREE.MeshBasicMaterial({ color: new THREE.Color(DATA.colours.bit).multiplyScalar(0.8) });
const sphere = new THREE.SphereGeometry(1, 20, 14);
const ring = new THREE.TorusGeometry(1, 0.3, 8, 28);
ring.rotateX(Math.PI / 2);
function marker(geometry, material, position, size) {
  const m = new THREE.Mesh(geometry, material);
  m.position.copy(position);
  m.scale.setScalar(size);
  return m;
}
const words = [];
for (let L = 0; L < NL; L++) {
  const lev = DATA.levels[L], q = QS[L], s = sigma(L), g = new THREE.Group();
  for (const e of lev.edges) {
    const tube = new THREE.TubeGeometry(new EdgeCurve(L, e), Math.max(3, edgeSegments(L, e)), DATA.size.edge * s, 6, false);
    g.add(new THREE.Mesh(tube, rowMat[e[0]]));
  }
  for (const c of lev.checks) g.add(marker(ring, rowMat[c[0]], P(RC[c[0]], TAU * c[1] / q, s), DATA.size.check * s));
  for (const b of lev.gone) g.add(marker(ring, bitMat, P(RB[b[0]], TAU * b[1] / q, s), DATA.size.bit * s));
  for (const b of lev.bits) g.add(marker(sphere, bitMat, P(RB[b[0]], TAU * b[1] / q, s), DATA.size.bit * s));
  scene.add(g);
  words.push(g);
}

// bright: the fold lines of the word, for the current shift
const strands = new THREE.Group();
scene.add(strands);
let shift = 0;
function buildStrands() {
  for (const m of strands.children) m.geometry.dispose();
  strands.clear();
  for (let L = 0; L < NL - 1; L++) {
    const q = QS[L];
    for (const b of DATA.levels[L].bits) {
      const frac = ((b[1] + shift) % q) / q;
      const tube = new THREE.TubeGeometry(new FoldCurve(L, b[0], frac), 6 + Math.ceil(48 * frac), DATA.size.strand * sigma(L), 5, false);
      strands.add(new THREE.Mesh(tube, strandMat));
    }
  }
}
function applyShift(k) {
  shift = k;
  for (let L = 0; L < NL; L++) words[L].rotation.y = -TAU * (k % QS[L]) / QS[L];
  buildStrands();
}
applyShift(0);

// glow, if the passes load
let composer = null, glow = true;
try {
  const mods = await Promise.all([
    import('three/addons/postprocessing/EffectComposer.js'),
    import('three/addons/postprocessing/RenderPass.js'),
    import('three/addons/postprocessing/UnrealBloomPass.js'),
    import('three/addons/postprocessing/OutputPass.js')]);
  composer = new mods[0].EffectComposer(renderer);
  composer.addPass(new mods[1].RenderPass(scene, camera));
  composer.addPass(new mods[2].UnrealBloomPass(new THREE.Vector2(window.innerWidth, window.innerHeight),
                                               DATA.bloom.strength, DATA.bloom.radius, DATA.bloom.threshold));
  composer.addPass(new mods[3].OutputPass());
} catch (err) {
  composer = null;
  console.warn('The glow passes did not load; drawing without them.', err);
}

// camera: a dive along the axis, one level per halving of the distance
const controls = OrbitControls ? new OrbitControls(camera, renderer.domElement) : null;
const target = controls ? controls.target : new THREE.Vector3();
const OFF_Y = H + V.up - V.look * H;
const D0 = Math.sqrt(V.out * V.out + OFF_Y * OFF_Y);
let mode = 'tour', tau = V.tauMin, tauGoal = V.tauMin, phi = 0.6, tourT = 0, stepping = false;
function fit() { return Math.max(1, 1.15 / camera.aspect); }
function place() {
  const u = Math.pow(2, -tau), f = fit();
  target.set(0, V.look * H * u, 0);
  camera.position.set(f * u * V.out * Math.sin(phi), target.y + f * u * OFF_Y, f * u * V.out * Math.cos(phi));
  camera.lookAt(target);
}
function tourTau(t) { return V.tauMin + (V.tauMax - V.tauMin) * 0.5 * (1 - Math.cos(TAU * t / V.period)); }
function syncFromCamera() {
  const d = Math.max(camera.position.distanceTo(target), 1e-9);
  tau = Math.min(NL - 1, Math.max(V.tauMin, Math.log2(D0 * fit() / d)));
  phi = Math.atan2(camera.position.x - target.x, camera.position.z - target.z);
}
function enterTour() {
  if (mode === 'free') syncFromCamera();
  const x = Math.min(1, Math.max(0, (tau - V.tauMin) / (V.tauMax - V.tauMin)));
  tourT = V.period / TAU * Math.acos(1 - 2 * x);
  mode = 'tour';
}
if (window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches) {
  mode = 'goto'; tau = 0; tauGoal = 0;
}
if (controls) controls.addEventListener('start', function () { mode = 'free'; });

window.addEventListener('keydown', function (ev) {
  if (ev.metaKey || ev.ctrlKey || ev.altKey) return;
  const k = ev.key.length === 1 ? ev.key.toLowerCase() : ev.key;
  if (k === ' ') {
    ev.preventDefault();
    if (mode === 'tour') { mode = 'goto'; tauGoal = tau; } else enterTour();
  } else if (k.length === 1 && k >= '1' && k <= String(NL)) {
    if (mode === 'free') syncFromCamera();
    mode = 'goto';
    tauGoal = Number(k) - 1;
  } else if (k === 'x') stepping = !stepping;
  else if (k === 'l') lace.visible = !lace.visible;
  else if (k === 'f') fabric.visible = !fabric.visible;
  else if (k === 'd') dots.visible = !dots.visible;
  else if (k === 'b') glow = !glow;
  else if (k === 'h') hud.style.display = hud.style.display === 'none' ? '' : 'none';
});
window.addEventListener('resize', function () {
  const w = window.innerWidth, h = window.innerHeight;
  renderer.setSize(w, h);
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
  if (composer) composer.setSize(w, h);
});

function pad(x, n) { let s = String(x); while (s.length < n) s = ' ' + s; return s; }
function drawHud(cur) {
  let a = 'size  ', b = 'weight';
  for (let L = 0; L < NL; L++) {
    const x = pad(QS[L], 5), y = pad(DATA.levels[L].weight, 5);
    a += L === cur ? '<b>' + x + '</b>' : x;
    b += L === cur ? '<b>' + y + '</b>' : y;
  }
  hud.innerHTML = '<b>' + DATA.word + '</b> of ' + DATA.code + ' and its reductions modulo x^q + 1   doi:' + DATA.doi + '\n' +
    a + '\n' + b + '\n' +
    '1-' + NL + ' go to a size   space pause or resume   drag and scroll to look   x multiply by x   l f d b h toggle shifts, folds, positions, glow, text';
}

let last = performance.now(), stepClock = 0, shown = -2;
function frame() {
  const now = performance.now(), dt = Math.min(0.1, (now - last) / 1000);
  last = now;
  if (mode === 'tour') { tourT += dt; tauGoal = tourTau(tourT); phi += dt * V.turn; }
  if (mode === 'free') { if (controls) controls.update(); }
  else { tau += (tauGoal - tau) * (1 - Math.exp(-4 * dt)); place(); }
  const d = camera.position.distanceTo(target);
  camera.near = Math.max(1e-6, 0.02 * d);
  camera.far = Math.max(30 * d, 10);
  camera.updateProjectionMatrix();
  if (stepping) {
    stepClock += dt;
    if (stepClock >= DATA.step) { stepClock = 0; applyShift((shift + 1) % QS[0]); }
  }
  const cur = mode === 'free' ? -1 : Math.min(NL - 1, Math.max(0, Math.round(tau)));
  if (cur !== shown) { shown = cur; drawHud(cur); }
  if (composer && glow) composer.render(); else renderer.render(scene, camera);
}
place();
renderer.setAnimationLoop(frame);
</script>
</body>
</html>
"""


def html(levels):
    data = {
        "word": WORD_ID, "code": CODE, "doi": "10.5281/zenodo.24737984",
        "q": [lev["q"] for lev in levels],
        "H": CONE_HEIGHT,
        "rb": [None] + [r_block(j) for j in range(1, NBLOCKS + 1)],
        "rc": [None] + [r_check(i) for i in range(1, LAYERS + 1)],
        "nblocks": NBLOCKS, "layers": LAYERS, "punctured": PUNCTURED,
        "turnSeg": TURN_SEG, "foldSeg": FOLD_SEG,
        "colours": {"bg": BG, "grid": GRID, "orbit": ORBIT, "bit": BIT,
                    "rows": [None] + [row_colour(i) for i in range(1, LAYERS + 1)]},
        "size": SIZE3D, "opacity": OPACITY3D, "bloom": BLOOM, "view": VIEW, "step": STEP_SECONDS,
        "levels": [{"q": lev["q"], "weight": len(lev["bits"]),
                    "bits": [list(b) for b in lev["bits"]],
                    "gone": [list(b) for b in lev["gone"]],
                    "edges": [list(e) for e in lev["edges"]],
                    "checks": [[i, p, len(v)] for (i, p), v in sorted(lev["hit"].items())]}
                   for lev in levels],
    }
    return TEMPLATE.replace("/*TOWER_DATA*/", json.dumps(data, separators=(",", ":")))


def write(name, text):
    with open(os.path.join(HERE, name), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return len(text.encode("utf-8"))


def main():
    doc = read()
    levels, with_table = check(doc)
    n_html = write("tower.html", html(levels))
    n_svg = write("tower.svg", svg(levels))
    print("ok: %s of %s and its reductions modulo x^q + 1; exponents from note.md section 4%s"
          % (WORD_ID, CODE,
             ", confirmed against the table file (sha256 as in words.json)" if with_table
             else " only (BG1_TABLE not set, the table itself was not read)"))
    for lev in levels:
        mult = sorted(set(len(v) for v in lev["hit"].values()))
        print("  q = %3d: weight %2d (%d bits cancelled on arrival), %2d lines into %2d checks, "
              "bits per check reached: %s; all %d shifts are codewords"
              % (lev["q"], len(lev["bits"]), lev["lost"], len(lev["edges"]), len(lev["hit"]),
                 ", ".join(str(m) for m in mult), lev["q"]))
    print("wrote tower.html (%d bytes) and tower.svg (%d bytes) in %s" % (n_html, n_svg, HERE))


if __name__ == "__main__":
    main()
