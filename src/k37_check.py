#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""k37_check.py: the self-check of the piece "Four to a colour" (k37).

It recomputes, from the files of the record (version 1.2) and from the definitions in its note,
everything that the piece shows, with code written apart from src/k37.py (it imports nothing from
it), and compares:
  - the record's files against SHA256SUMS and the pinned SHA-256 of SHA256SUMS;
  - the six classes, read from K36_6col.txt and from NOTE.md, the order of the colours, the edges
    of each colour, and that no colour has a 4-cycle;
  - for the record's colouring: every admissible set of each class (built up one element at a
    time), the most edges at an added vertex w that can be coloured, every selection that reaches
    it, the one drawn, the vertices left and every 4-cycle that an edge to them would close;
  - the 1,728 Sidon sets of six elements (built by their differences), the largest admissible set
    of each, the 9,072 partitions of Z_36 into six of them (as exact covers), their orbits under
    P -> uP + 2t, and for every partition, by its own search, the most edges at w;
  - every glyph of the census: its classes, its selection, its size, and that it is the image of
    the first glyph of its orbit under the map it names;
  - the census still, pixel by pixel: one row of cells for each glyph, in its colours, and the marks
    where the bands begin, in its stated layout (18 columns of 504 rows, cells of 6 pixels, gaps of
    20, a margin of 40);
  - the words of the film, filled again from these numbers;
  - the page: its math block, run under node (src/k37_page_check.mjs), against all of the above;
  - the numbers in CAPTION.md and README-ENTRY.md;
  - the files the build wrote, against the SHA-256 it printed, their sizes in pixels and frames, and
    the copies in ship/pieces, if they are there;
  - no em dash, no gendered pronoun and no session link in any text of the piece;
and also runs the record's own checkers, check_k36.py and check_extension.py, which must print PASS.
It prints PASS or FAIL for each check, and at the end PASS and exits 0 only if every check passed;
otherwise it prints FAIL and exits 1.

  python3 -I src/k37_check.py --record /path/to/release-v1.2 [--piece DIR] [--out FILE] [--no-texts]
DIR is the folder of the piece (default: the folder above src/), with what the build wrote in DIR/pieces
and DIR/data and the page in DIR/pieces; k37.py, k37_page_check.mjs and README-k37.md are read beside
this script. FILE (default DIR/pieces/k37_check.txt) receives a copy of everything printed, but for the
lines that time the run. --no-texts skips the checks of CAPTION.md, README-ENTRY.md, PROVENANCE.md and
README-k37.md, which sit in the staging folder of the piece and not in the gallery, and says so.
"""
import sys

if not sys.flags.isolated:
    sys.stdout.write("REFUSED: run with python3 -I\n")
    sys.exit(2)

import argparse
import hashlib
import itertools
import json
import os
import re
import struct
import subprocess
import time
import zlib

Z = 36
PANELS, ROWS, CELL, GAP, MARGIN = 18, 504, 6, 20, 40     # the layout of the census still
UNIT = [u for u in range(Z) if u % 2 == 1 and u % 3 != 0]
PIN_SUMS = "580920ba95300a6bb71b7fb05bd00ed455e4081e6ba5164a3ed0e6da707763e2"
OUT = []
FAILED = []
EM_DASH = "\u2014"
# Gendered pronouns, written backwards here so that this file, which is scanned too, does not contain them.
GENDERED = re.compile(r"\b(%s)\b" % "|".join(w[::-1] for w in ("eh", "ehs", "sih", "reh", "sreh", "mih", "flesmih",
                                                                 "flesreh")), re.I)


def say(line):
    sys.stdout.write(line + "\n")
    sys.stdout.flush()
    OUT.append(line)


def check(ok, what):
    say(("PASS  " if ok else "FAIL  ") + what)
    if not ok:
        FAILED.append(what)
    return ok


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# The record
# ---------------------------------------------------------------------------
def record_files(folder):
    sums_path = os.path.join(folder, "SHA256SUMS")
    check(sha256(sums_path) == PIN_SUMS, "SHA256SUMS of the record is the pinned one of version 1.2")
    good = True
    names = []
    with open(sums_path, encoding="ascii") as f:
        for line in f.read().splitlines():
            digest, name = line.split("  ", 1)
            names.append(name)
            good &= sha256(os.path.join(folder, name)) == digest
    check(good and len(names) == 10, "each of the %d files of the record matches SHA256SUMS" % len(names))
    out = dict((n, sha256(os.path.join(folder, n))) for n in names)
    out["SHA256SUMS"] = sha256(sums_path)
    return out


def read_matrix(folder):
    rows = []
    with open(os.path.join(folder, "K36_6col.txt"), encoding="ascii") as f:
        for line in f:
            line = line.strip()
            if not line or line[0] == "#":
                continue
            rows.append(line.split())
    head, body = rows[0], rows[1:]
    check(head == ["36", "6"] and len(body) == Z and all(len(r) == Z for r in body),
          "K36_6col.txt: a 36 x 36 matrix with 6 colours")
    return body


def note_sets(folder):
    text = open(os.path.join(folder, "NOTE.md"), encoding="utf-8").read()
    sets = {}
    for m in re.finditer(r"S_([0-5])\s*&=\s*\\\{([^}]*)\\\}", text):
        sets[int(m.group(1))] = sorted(int(v) for v in m.group(2).replace(" ", "").split(","))
    check(sorted(sets) == list(range(6)), "NOTE.md, section 2: six sets S_0 to S_5")
    return [sets[i] for i in range(6)]


# ---------------------------------------------------------------------------
# Definitions, written apart from k37.py
# ---------------------------------------------------------------------------
def sidon_by_differences(S):
    diffs = [(a - b) % Z for a in S for b in S if a != b]
    return len(diffs) == len(set(diffs))


def nbrs(S):
    Sset = set(S)
    return [frozenset(z for z in range(Z) if z != x and (x + z) % Z in Sset) for x in range(Z)]


def admissible_by_levels(S):
    """All admissible sets, level by level: a set of k + 1 elements is admissible when it is an
    admissible set of k elements and one larger element that shares no neighbour with any of them."""
    nb = nbrs(S)
    ok = [[not (nb[a] & nb[b]) for b in range(Z)] for a in range(Z)]
    levels = [[()]]
    while levels[-1]:
        nxt = []
        for A in levels[-1]:
            for x in range((A[-1] + 1) if A else 0, Z):
                if all(ok[a][x] for a in A):
                    nxt.append(A + (x,))
        levels.append(nxt)
    return [A for lev in levels for A in lev]


def all_best(classes, adm):
    """Every selection (N_0, ..., N_5), N_i admissible for classes[i], pairwise disjoint, of the
    largest total size; the classes are searched in the order of fewest admissible 4-sets first."""
    order = sorted(range(6), key=lambda i: (sum(1 for A in adm[i] if len(A) == 4), i))
    lists = [sorted(adm[i], key=len, reverse=True) for i in order]
    caps = [len(L[0]) for L in lists]
    rest = [sum(caps[i:]) for i in range(7)]
    best = [-1]
    found = []
    pick = [None] * 6

    def go(i, used, size):
        if size + rest[i] < best[0]:
            return
        if i == 6:
            if size > best[0]:
                best[0] = size
                del found[:]
            found.append(tuple(pick))
            return
        for A in lists[i]:
            if size + len(A) + rest[i + 1] < best[0]:
                break
            if used.isdisjoint(A):
                pick[i] = A
                go(i + 1, used | set(A), size + len(A))

    go(0, frozenset(), 0)
    out = []
    for sel in found:
        back = [None] * 6
        for pos, i in enumerate(order):
            back[i] = sel[pos]
        out.append(tuple(back))
    return best[0], sorted(out)


def most_edges(classes, adm):
    """Only the largest total size, by a search with the same bound."""
    lists = [sorted(a, key=len, reverse=True) for a in adm]
    best = [0]

    def go(i, used, size):
        if i == 6:
            best[0] = max(best[0], size)
            return
        if size + 4 * (6 - i) <= best[0]:
            return
        for A in lists[i]:
            if size + len(A) + 4 * (5 - i) <= best[0]:
                break
            if used.isdisjoint(A):
                go(i + 1, used | set(A), size + len(A))

    go(0, frozenset(), 0)
    return best[0]


def sidon_sets():
    """Sets with 0, grown one element at a time while all differences stay distinct; then translates."""
    found = []

    def grow(S, diffs):
        if len(S) == 6:
            found.append(tuple(S))
            return
        for x in range(S[-1] + 1, Z):
            new = set()
            ok = True
            for s in S:
                for d in ((x - s) % Z, (s - x) % Z):
                    if d in diffs or d in new:
                        ok = False
                        break
                    new.add(d)
                if not ok:
                    break
            if ok:
                grow(S + [x], diffs | new)

    grow([0], frozenset())
    allsets = set()
    for S in found:
        for t in range(Z):
            allsets.add(tuple(sorted((s + t) % Z for s in S)))
    return sorted(allsets), len(found)


def exact_covers(sets):
    """Partitions of Z_36 into six of the sets, by the set that covers the least uncovered element."""
    by_least = {}
    for S in sets:
        for x in S:
            by_least.setdefault(x, []).append(frozenset(S))
    out = []

    def go(covered, chosen):
        if len(covered) == Z:
            out.append(tuple(sorted(tuple(sorted(S)) for S in chosen)))
            return
        x = min(set(range(Z)) - covered)
        for S in by_least[x]:
            if covered.isdisjoint(S):
                go(covered | S, chosen + [S])

    go(frozenset(), [])
    return sorted(set(out)), len(out)


# ---------------------------------------------------------------------------
def png_read(path):
    """(width, height, rows), rows[y] the bytes of row y: what this script needs of PNG, 8-bit RGB
    without interlace, with all five filters and every chunk's CRC checked. None if it is not so."""
    if not os.path.exists(path):
        return None
    data = open(path, "rb").read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos, idat, head = 8, [], None
    while pos + 12 <= len(data):
        n, kind = struct.unpack(">I4s", data[pos:pos + 8])
        body = data[pos + 8:pos + 8 + n]
        if zlib.crc32(kind + body) != struct.unpack(">I", data[pos + 8 + n:pos + 12 + n])[0]:
            return None
        if kind == b"IHDR":
            head = struct.unpack(">IIBBBBB", body)
        elif kind == b"IDAT":
            idat.append(body)
        elif kind == b"IEND":
            break
        pos += 12 + n
    if head is None or head[2:] != (8, 2, 0, 0, 0):
        return None
    w, h = head[0], head[1]
    raw = zlib.decompress(b"".join(idat))
    stride = 3 * w
    if len(raw) != h * (stride + 1):
        return None
    rows, prev = [], bytes(stride)
    for y in range(h):
        f = raw[y * (stride + 1)]
        line = raw[y * (stride + 1) + 1:(y + 1) * (stride + 1)]
        if f == 0:
            cur = bytes(line)
        elif f == 1:
            out = bytearray(stride)
            for c in range(3):
                out[c::3] = bytes(v & 255 for v in itertools.accumulate(line[c::3]))
            cur = bytes(out)
        elif f == 2:
            cur = bytes((a + b) & 255 for a, b in zip(line, prev))
        elif f in (3, 4):
            out = bytearray(stride)
            for i in range(stride):
                a = out[i - 3] if i >= 3 else 0
                b = prev[i]
                c = prev[i - 3] if i >= 3 else 0
                if f == 3:
                    pred = (a + b) // 2
                else:
                    pa, pb, pc = abs(b - c), abs(a - c), abs(a + b - 2 * c)
                    pred = a if pa <= pb and pa <= pc else (b if pb <= pc else c)
                out[i] = (line[i] + pred) & 255
            cur = bytes(out)
        else:
            return None
        rows.append(cur)
        prev = cur
    return w, h, rows


def png_size(path):
    if not os.path.exists(path):
        return None
    with open(path, "rb") as f:
        head = f.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return struct.unpack(">II", head[16:24])


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser()
    ap.add_argument("--record", required=True)
    ap.add_argument("--piece", default=here)
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-texts", action="store_true")
    args = ap.parse_args()
    piece = args.piece
    src = os.path.dirname(os.path.abspath(__file__))
    out_path = args.out or os.path.join(piece, "pieces", "k37_check.txt")
    t_start = time.time()
    say("k37_check.py: the self-check of the piece Four to a colour (k37)")
    say("record: version 1.2; piece folder: %s" % ("the staging folder of k37" if not args.no_texts else
                                                    "a run of k37.py, without the texts of the staging folder"))

    # --- the record
    digests = record_files(args.record)
    M = read_matrix(args.record)
    S_note = note_sets(args.record)
    sums_of = {}
    sym = True
    for x in range(Z):
        for y in range(Z):
            if x == y:
                sym &= M[x][y] == "-"
                continue
            sym &= M[x][y] == M[y][x]
            sums_of.setdefault(int(M[x][y]), set()).add((x + y) % Z)
    check(sym, "the matrix is symmetric with '-' on the diagonal")
    from_matrix = [sorted(sums_of[c]) for c in range(6)]
    check(from_matrix == S_note, "the sums of the edges of colour i are the set S_i of the note, for i = 0 to 5")
    check(sorted(x for S in S_note for x in S) == list(range(Z)), "the six sets partition Z_36")
    check(all(sidon_by_differences(S) for S in S_note), "each is a Sidon set: its 30 differences are distinct")

    data_path = os.path.join(piece, "data", "k37_data.json")
    D = json.load(open(data_path, encoding="ascii"))
    check(D["record"]["files"] == digests, "k37_data.json names the same SHA-256 for every file of the record, SHA256SUMS included")

    # --- the record's colouring, in the order of the drawing
    order = sorted(range(6), key=lambda i: min(S_note[i]))
    classes = [S_note[i] for i in order]
    check(D["order"] == order and D["classes"] == classes and D["note_classes"] == S_note,
          "colours in order of least element: S_%s" % ", S_".join(map(str, order)))
    colour = {}
    for j, S in enumerate(classes):
        for s in S:
            colour[s] = j
    check(D["colour_of_sum"] == [colour[s] for s in range(Z)], "the colour of each sum")
    edges = [0] * 6
    for x, y in itertools.combinations(range(Z), 2):
        edges[colour[(x + y) % Z]] += 1
    check(D["edges_per_colour"] == edges and sum(edges) == 630,
          "edges per colour %s, 630 in all" % ", ".join(map(str, edges)))
    nb_col = [[set() for _ in range(Z)] for _ in range(6)]
    for x, y in itertools.combinations(range(Z), 2):
        j = colour[(x + y) % Z]
        nb_col[j][x].add(y)
        nb_col[j][y].add(x)
    worst = max(len(nb_col[j][a] & nb_col[j][b]) for j in range(6) for a, b in itertools.combinations(range(Z), 2))
    check(worst == 1, "in each colour two vertices have at most one common neighbour: no 4-cycle in one colour")

    adm = [admissible_by_levels(S) for S in classes]
    caps = [max(len(A) for A in a) for a in adm]
    check(caps == [4] * 6, "largest admissible set of each class: 4")
    fours = [[list(A) for A in a if len(A) == 4] for a in adm]
    check([pc["admissible_4_sets"] for pc in D["per_class"]] == fours and
          [pc["admissible_sets"] for pc in D["per_class"]] == [len(a) for a in adm],
          "the admissible sets of each class (%s of them; 4-sets: %s)" % (
              ", ".join(str(len(a)) for a in adm), ", ".join(str(len(f)) for f in fours)))
    best, sels = all_best(classes, adm)
    check(best == 24 and D["largest"] == 24, "the most edges at w that can be coloured: 24")
    check([[list(A) for A in s] for s in sels] == D["selections"] and len(sels) == 8,
          "every selection of 24: %d, as listed" % len(sels))
    drawn = sels[0]
    check(D["drawn"] == [list(A) for A in drawn], "the drawn selection is the first: %s" % " ".join(
        "{%s}" % ", ".join(map(str, A)) for A in drawn))
    left = sorted(set(range(Z)) - set(x for A in drawn for x in A))
    check(D["left"] == left, "left: %s" % ", ".join(map(str, left)))
    nbs = [nbrs(S) for S in classes]
    blocks = []
    for b in left:
        row = []
        for j in range(6):
            Sset = set(classes[j])
            cyc = sorted((a, z) for a in drawn[j] for z in range(Z)
                         if z not in (a, b) and (a + z) % Z in Sset and (b + z) % Z in Sset)
            row.append([list(c) for c in cyc])
        blocks.append({"vertex": b, "cycles": row})
    check(D["blocks"] == blocks and all(row for bl in blocks for row in bl["cycles"]),
          "each vertex left closes a 4-cycle w, a, z, b in each colour: %d cycles, as listed" % sum(
              len(r) for bl in blocks for r in bl["cycles"]))
    cyc_ok = all(colour[(a + z) % Z] == j and colour[(z + b) % Z] == j and a in drawn[j] and len({a, z, b}) == 3
                 for bl in blocks for j, row in enumerate(bl["cycles"]) for a, z in row for b in [bl["vertex"]])
    check(cyc_ok, "each listed cycle: w-a in colour i (a joined to w), a-z and z-b in colour i, four distinct vertices")

    # --- all Sidon sets, all partitions
    t0 = time.time()
    sidon, with0 = sidon_sets()
    check(len(sidon) == 1728 and with0 == 288 and D["sidon_sets"] == 1728 and D["sidon_sets_with_0"] == 288,
          "Sidon sets of six elements: 1,728, of which 288 contain 0")
    adm_all = {}
    adm_set = {}
    cap_hist = {}
    four_hist = {}
    for S in sidon:
        a = admissible_by_levels(S)
        adm_all[S] = a
        adm_set[S] = set(a)
        c = max(len(A) for A in a)
        cap_hist[c] = cap_hist.get(c, 0) + 1
        f = sum(1 for A in a if len(A) == 4)
        four_hist[f] = four_hist.get(f, 0) + 1
    check(cap_hist == {4: 1728} and D["cap_histogram"] == {"4": 1728},
          "largest admissible set: 4 for every one of the 1,728 (the bound of section 8)")
    check(D["admissible_4_sets_histogram"] == {str(k): v for k, v in four_hist.items()},
          "admissible 4-sets per Sidon set: %s" % ", ".join("%d for %d" % kv for kv in sorted(four_hist.items())))
    parts, leaves = exact_covers(sidon)
    check(len(parts) == 9072 and leaves == 9072 and D["partitions"] == 9072,
          "partitions of Z_36 into six Sidon sets: 9,072")
    say("      (%.0f s so far)" % (time.time() - t_start))

    # orbits under P -> uP + 2t
    pindex = {P: k for k, P in enumerate(parts)}
    orb = [None] * len(parts)
    sizes = []
    for k, P in enumerate(parts):
        if orb[k] is not None:
            continue
        mem = set()
        for u in UNIT:
            for t in range(0, Z, 2):
                mem.add(pindex[tuple(sorted(tuple(sorted((u * x + t) % Z for x in S)) for S in P))])
        for m in mem:
            orb[m] = len(sizes)
        sizes.append(len(mem))
    check(len(sizes) == 55 and sorted(sizes) == sorted(o["size"] for o in D["orbits"]),
          "orbits under P -> uP + 2t: 55, sizes %s" % ", ".join(
              "%d x %d" % (sorted(sizes).count(z), z) for z in sorted(set(sizes), reverse=True)))

    # the most edges at w for every partition, by this script's own search
    most = {}
    for P in parts:
        most[P] = most_edges(P, [adm_all[S] for S in P])
    hist = {}
    for v in most.values():
        hist[v] = hist.get(v, 0) + 1
    check(hist == {24: 3132, 23: 3348, 22: 2376, 21: 216} and
          D["census_histogram"] == {str(k): v for k, v in hist.items()},
          "most edges at w over the 9,072: 24 for 3,132, 23 for 3,348, 22 for 2,376, 21 for 216; never 36")
    say("      (%.0f s so far)" % (time.time() - t_start))

    # every glyph
    G = D["glyphs"]
    seen = set()
    g_ok = len(G) == 9072
    first_of = {}
    for g in G:
        cls = [tuple(x for x in range(Z) if g["s"][x] == str(j)) for j in range(6)]
        sel = [tuple(x for x in range(Z) if g["w"][x] == str(j)) for j in range(6)]
        P = tuple(sorted(cls))
        if P not in pindex or P in seen:
            g_ok = False
            break
        seen.add(P)
        if g["n"] != most[P] or sum(len(A) for A in sel) != g["n"]:
            g_ok = False
            break
        used = set()
        for S, A in zip(cls, sel):
            if A not in adm_set[S] or used & set(A):
                g_ok = False
            used |= set(A)
        o = g["o"]
        if o not in first_of:
            first_of[o] = (cls, sel)
            if g["m"] != [1, 0]:
                g_ok = False
        else:
            u, t = g["m"]
            c0, s0 = first_of[o]
            if [tuple(sorted((u * x + 2 * t) % Z for x in S)) for S in c0] != cls:
                g_ok = False
            if [tuple(sorted((u * x + t) % Z for x in A)) for A in s0] != sel:
                g_ok = False
        if orb[pindex[P]] != orb[pindex[tuple(sorted(first_of[o][0]))]]:
            g_ok = False
    check(g_ok and len(seen) == 9072, "every glyph: a different partition, its classes and selection valid, its size the"
          " most there can be, and the image of the first glyph of its orbit under its map x -> ux + t")
    pairs = turned = 0
    for g, g2 in zip(G, G[1:]):
        if g["o"] == g2["o"]:
            pairs += 1
            if g2["m"] == [g["m"][0], g["m"][1] + 1] and \
                    all(g2["w"][(x + 1) % Z] == g["w"][x] for x in range(Z)):
                turned += 1
    check(turned * 2 > pairs, "within an orbit, a glyph and the next are mostly one picture turned by 10 degrees:"
          " %d of %d" % (turned, pairs))
    n_seq = [g["n"] for g in G]
    check(n_seq == sorted(n_seq, reverse=True), "glyphs in order of the most edges at w, 24 first")
    starts_ok = True
    for o, (cls, sel) in sorted(first_of.items()):
        b_, all_ = all_best(cls, [adm_all[tuple(sorted(S))] for S in cls])
        if cls != sorted(cls) or b_ != D["orbits"][o]["largest"] or len(all_) != D["orbits"][o]["ways"] or \
                tuple(sel) != all_[0]:
            starts_ok = False
    check(starts_ok, "the first glyph of each orbit: classes by least element, its first largest selection; the"
          " number of largest selections as listed")
    check(G[0]["s"] == "".join(str(colour[s]) for s in range(Z)) and
          [tuple(x for x in range(Z) if G[0]["w"][x] == str(j)) for j in range(6)] == list(drawn),
          "the first glyph is the record's colouring, with the drawn selection")

    # --- the census still, pixel by pixel, against its stated layout: 18 columns of
    # 504 rows; cells of 6 pixels, coloured but for their last row and column; gaps of 20 and a margin
    # of 40; a mark, a triangle pointing right, 11 pixels high and 12 long with its tip 2 pixels left
    # of the column, on the middle row of the cells of the first row and of each row where a band
    # begins. Only the seven colours are read from the image.
    check(PANELS * ROWS == len(G), "the census still: %d columns of %d rows, one row for each of the %s"
          % (PANELS, ROWS, "{:,}".format(len(G))))
    Wc, Hc = PANELS * Z * CELL + (PANELS - 1) * GAP + 2 * MARGIN, ROWS * CELL + 2 * MARGIN
    png = png_read(os.path.join(piece, "pieces", "k37_census.png"))
    if check(png is not None and png[:2] == (Wc, Hc), "k37_census.png is an RGB PNG of %s x %s" % (
            "{:,}".format(Wc), "{:,}".format(Hc))):
        R = png[2]
        black = bytes(3)
        seen_col = {}
        for i, g in enumerate(G):
            p, r = divmod(i, ROWS)
            y = MARGIN + r * CELL + 2
            for x in range(Z):
                px = MARGIN + p * (Z * CELL + GAP) + x * CELL + 2
                seen_col.setdefault(g["w"][x], set()).add(R[y][3 * px:3 * px + 3])
        ok = seen_col.get(".") == {black} and all(len(seen_col.get(str(j), ())) == 1 for j in range(6))
        col = {}
        if ok:
            col = dict((str(j), next(iter(seen_col[str(j)]))) for j in range(6))
            col["."] = black
            ok = len(set(col.values())) == 7
        starts = [0] + [i for i in range(1, len(G)) if G[i]["n"] != G[i - 1]["n"]]
        want_starts = [0, hist[24], hist[24] + hist[23], hist[24] + hist[23] + hist[22]]
        a, length, clear = CELL, (3 * GAP) // 5, GAP // 10
        y_tip, x_tip = MARGIN + (CELL - 1) // 2, MARGIN - clear - 1
        white = R[y_tip][3 * x_tip:3 * x_tip + 3]
        ok = ok and starts == want_starts and white != black and white not in col.values()
        check(ok, "the census still: one colour for each of the six, black for a vertex left, a seventh for"
              " the marks; bands begin at rows %s" % ", ".join("{:,}".format(i + 1) for i in starts))
        if ok:
            marks = {}
            for i in starts:
                p, r = divmod(i, ROWS)
                yc = MARGIN + r * CELL + (CELL - 1) // 2
                x1 = MARGIN + p * (Z * CELL + GAP) - clear
                for dy in range(-a, a + 1):
                    n = (length * (a - abs(dy))) // a
                    if n > 0:
                        marks.setdefault(yc + dy, []).append((x1 - length, x1 - length + n))
            differ = 0
            for y in range(Hc):
                row = bytearray(3 * Wc)
                r, k = divmod(y - MARGIN, CELL)
                if 0 <= y - MARGIN < ROWS * CELL and k < CELL - 1:
                    for p in range(PANELS):
                        x0 = MARGIN + p * (Z * CELL + GAP)
                        row[3 * x0:3 * (x0 + Z * CELL)] = b"".join(
                            col[ch] * (CELL - 1) + black for ch in G[p * ROWS + r]["w"])
                for x0, x1 in marks.get(y, ()):
                    row[3 * x0:3 * x1] = white * (x1 - x0)
                if bytes(row) != R[y]:
                    differ += 1
            check(differ == 0, "the census still, pixel by pixel: row i is glyph i of the census, vertex x in"
                  " cell x, in the colour of its edge to w or black; the %d marks; black elsewhere (%d of %s"
                  " pixel rows differ)" % (len(starts), differ, "{:,}".format(Hc)))

    # --- the words of the film
    h = D["census_histogram"]
    v = {"sub36": "₃₆", "sub0": "₀", "sub5": "₅", "edges": 630,
         "edges_min": min(edges), "edges_max": max(edges), "cap": 4, "cap6": 24, "largest": best,
         "ways": len(sels), "left": ", ".join(map(str, left)), "nleft": len(left), "b": left[0],
         "partitions": "{:,}".format(len(parts)), "h24": "{:,}".format(hist[24]), "h23": "{:,}".format(hist[23]),
         "h22": "{:,}".format(hist[22]), "h21": "{:,}".format(hist[21]), "panels": PANELS, "rows": ROWS}
    filled = []
    for title, body in D["texts"]["templates"]:
        if "{count}" in body:
            for c in range(0, 25, 4):
                filled.append([title.format(**v), body.format(count=c, **v)])
        elif "{a}" in body:
            for j in range(6):
                a, z = blocks[0]["cycles"][j][0]
                filled.append([title.format(**v), body.format(a=a, z=z, **v)])
        else:
            filled.append([title.format(**v), body.format(**v)])
    check(filled == D["texts"]["filled"], "the %d panels of words in the film, filled again from these numbers" % len(filled))

    # --- the page, under node
    page = os.path.join(piece, "pieces", "k37.html")
    p = subprocess.run(["node", os.path.join(src, "k37_page_check.mjs"), page], capture_output=True)
    ok = p.returncode == 0
    if ok:
        J = json.loads(p.stdout.decode("utf-8"))
        check(J["note_sets"] == S_note, "page: carries the six sets of the note and nothing else of the data")
        check(J["classes"] == classes and J["order"] == order and J["colour_of_sum"] == [colour[s] for s in range(Z)]
              and J["edges"] == edges, "page: classes, colours and edges per colour")
        check(J["best"] == 24 and J["ways"] == [[list(A) for A in s] for s in sels] and J["drawn"] == [list(A) for A in drawn]
              and J["left"] == left, "page: 24 edges, the 8 selections, the one shown, the 12 left")
        check(J["cycles"] == [bl["cycles"] for bl in blocks], "page: every cycle of every vertex left")
        C = J["census"]
        check(C["sidon"] == 1728 and C["with0"] == 288 and C["caps"] == {"4": 1728} and C["partitions"] == 9072,
              "page: 1,728 Sidon sets, 288 with 0, largest admissible set 4 for all, 9,072 partitions")
        check(C["hist"] == {str(k): v for k, v in hist.items()} and
              [o["size"] for o in C["orbits"]] == [o["size"] for o in D["orbits"]] and
              [o["ways"] for o in C["orbits"]] == [o["ways"] for o in D["orbits"]],
              "page: the census counts and the 55 orbits")
        check(C["glyphs"] == [[g["s"], g["w"], g["n"], g["m"], g["o"]] for g in G],
              "page: all 9,072 glyphs, in the order of the census still (%.1f s under node)" % J["seconds"])
    else:
        check(False, "page: node ran the math block (%s)" % p.stdout.decode("utf-8", "replace")[:200])
    html = open(page, encoding="utf-8").read()
    check(html.count("cdn.jsdelivr.net/npm/three@0.180.0/") == 2 and "http" not in
          html.replace("https://cdn.jsdelivr.net/npm/three@0.180.0/", ""),
          "page: loads three.js r180 from cdn.jsdelivr.net and nothing else")

    # --- the numbers in the texts of the piece
    texts = {}
    for name in (() if args.no_texts else ("CAPTION.md", "README-ENTRY.md")):
        path = os.path.join(piece, name)
        texts[name] = open(path, encoding="utf-8").read() if os.path.exists(path) else ""
        check(bool(texts[name]), "%s is there" % name)
    want_c = ["9,072", "3,132", "3,348", "2,376", "216", "24 of the 36", "8 ways", "twelve"]
    want = {"CAPTION.md": want_c,
            "README-ENTRY.md": want_c + ["1,728", "630", "55 orbits", "104 or 106", ", ".join(map(str, left))]}
    for name, text in texts.items():
        flat = " ".join(text.split())
        missing = [w for w in want[name] if w not in flat]
        check(not missing, "%s states the computed numbers (%s)" % (name, "all found" if not missing else
                                                                     "missing: " + "; ".join(missing)))
        nums = set(re.findall(r"\b\d{1,3}(?:,\d{3})+\b", flat))
        known = {"9,072", "1,728", "3,132", "3,348", "2,376", "1,947,792", "3,600", "4,308", "3,104", "1,920",
                 "1,080", "2,040", "1,800", "1,280"}
        check(nums <= known, "%s: every number with a thousands comma is one of the computed ones%s" % (
            name, "" if nums <= known else " (unknown: %s)" % ", ".join(sorted(nums - known))))

    # --- the files the build wrote
    log_path = os.path.join(piece, "pieces", "k37.txt")
    wrote = {}
    log_text = open(log_path, encoding="utf-8").read() if os.path.exists(log_path) else ""
    check("PASS" in log_text.splitlines()[-1:], "k37.txt is there and ends with the build's PASS")
    for line in log_text.splitlines():
        m = re.match(r"wrote (\S+)\s+sha256 ([0-9a-f]{64})$", line)
        if m:
            wrote[m.group(1)] = m.group(2)
    where = {"k37_data.json": os.path.join(piece, "data"), "k37.png": os.path.join(piece, "pieces"),
             "k37_census.png": os.path.join(piece, "pieces"), "k37.mp4": os.path.join(piece, "pieces")}
    check(sorted(wrote) == sorted(where), "k37.txt names the four files the build wrote")
    for name, folder in sorted(where.items()):
        path = os.path.join(folder, name)
        check(os.path.exists(path) and sha256(path) == wrote.get(name), "%s matches the SHA-256 the build printed" % name)
    check(png_size(os.path.join(piece, "pieces", "k37.png")) == (3600, 3600), "k37.png is 3,600 x 3,600")
    pr = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-count_frames", "-show_entries",
                         "stream=width,height,r_frame_rate,nb_read_frames", "-of", "csv=p=0",
                         os.path.join(piece, "pieces", "k37.mp4")], capture_output=True)
    check(pr.stdout.decode().strip() == "1920,1080,30/1,2040", "k37.mp4: 1,920 x 1,080, 30 frames a second, 2,040 frames (68 s)")

    # --- the copies for the gallery, if they are there: the still at half size, the film 1,280 wide,
    # the census, the page and the build's log as written (k37_check.txt is copied after this run)
    ship = os.path.join(piece, "ship", "pieces")
    if os.path.isdir(ship):
        same = all(os.path.exists(os.path.join(ship, n)) and
                   sha256(os.path.join(ship, n)) == sha256(os.path.join(piece, "pieces", n))
                   for n in ("k37_census.png", "k37.html", "k37.txt"))
        check(same, "ship/pieces: k37_census.png, k37.html and k37.txt are the files written")
        check(png_size(os.path.join(ship, "k37.png")) == (1800, 1800), "ship/pieces/k37.png is 1,800 x 1,800")
        pr = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-count_frames", "-show_entries",
                             "stream=width,height,r_frame_rate,nb_read_frames", "-of", "csv=p=0",
                             os.path.join(ship, "k37.mp4")], capture_output=True)
        check(pr.stdout.decode().strip() == "1280,720,30/1,2040",
              "ship/pieces/k37.mp4: 1,280 x 720, 30 frames a second, 2,040 frames")
    else:
        say("SKIP  ship/pieces is not there")

    # --- the words of the piece: no em dash, no gendered pronoun, no session link
    files = [] if args.no_texts else [os.path.join(piece, n) for n in ("CAPTION.md", "README-ENTRY.md", "PROVENANCE.md")]
    files += [os.path.join(piece, "pieces", "k37.html"), os.path.join(src, "k37.py"),
              os.path.join(src, "k37_check.py"), os.path.join(src, "k37_page_check.mjs")]
    files += [] if args.no_texts else [os.path.join(src, "README-k37.md")]
    if args.no_texts:
        say("SKIP  CAPTION.md, README-ENTRY.md, PROVENANCE.md and README-k37.md (--no-texts)")
    bad = []
    for path in files:
        if not os.path.exists(path):
            bad.append(os.path.basename(path) + " missing")
            continue
        text = open(path, encoding="utf-8").read()
        if EM_DASH in text:
            bad.append(os.path.basename(path) + ": em dash")
        if GENDERED.search(text):
            bad.append(os.path.basename(path) + ": gendered pronoun")
        if re.search(r"claude\.ai/(chat|code|share)|/sessions?/", text):
            bad.append(os.path.basename(path) + ": session link")
    for title, body in D["texts"]["filled"]:
        if EM_DASH in title + body or GENDERED.search(title + body):
            bad.append("film words")
    check(not bad, "no em dash, gendered pronoun or session link in the words of the piece%s" % (
        "" if not bad else " (" + "; ".join(bad) + ")"))

    # --- the record's own checkers
    for prog in ("check_k36.py", "check_extension.py"):
        r = subprocess.run([sys.executable, "-I", os.path.join(args.record, prog)], capture_output=True,
                           cwd=args.record)
        last = r.stdout.decode("utf-8", "replace").strip().splitlines()[-1:] or [""]
        check(r.returncode == 0 and last[0].startswith("PASS"), "the record's %s prints PASS" % prog)

    say("time: %.0f s" % (time.time() - t_start))
    say("FAIL: %d checks failed" % len(FAILED) if FAILED else "PASS: every check passed")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(l for l in OUT if not l.startswith("      (") and not l.startswith("time:")) + "\n")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
