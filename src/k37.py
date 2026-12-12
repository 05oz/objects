#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""k37.py: "Four to a colour", a piece for 05oz/objects from version 1.2 of the record
"A 6-colouring of K_36 with no monochromatic 4-cycle: R_6(C_4) >= 37".

What it draws. The 36 vertices of K_36 are the elements of Z_36, vertex x at angle 10x degrees,
and the edge {x, y} has the colour of the class S_i that holds x + y mod 36 (section 2 of the
note). Lifted by colour, the six colours become six layers. A 37th vertex w sits on the axis.
Each edge from w to a vertex x needs a colour i, and then no 4-cycle may close in colour i: the
vertices joined to w in colour i must form a set admissible for S_i (section 8 of the note),
which has at most 4 elements. The script finds the largest selections for the record's
colouring (24 edges, in 8 ways), draws the first of them, finds the 12 vertices it leaves and,
for each of those and each colour, the 4-cycles that the edge would close. It also lists all
9,072 partitions of Z_36 into six Sidon sets and finds for each the most edges at w that can be
coloured.

Inputs. Only files of the record (version 1.2): K36_6col.txt (the colouring), NOTE.md (the six
sets as printed in section 2) and SHA256SUMS. Every file of the record is checked against
SHA256SUMS, and SHA256SUMS and K36_6col.txt against the values pinned below; the run stops on any
difference. Everything else is computed from the definitions in the note.

Outputs. Into the folder given with --out (default: pieces/ beside src/):
  k37.png         the still, 3600 x 3600: the colouring in six layers, w and its 24 edges
  k37_census.png  all 9,072 colourings, each as a row of 36 cells: the colour of the edge from w to
                  each vertex in the largest selection drawn, black for a vertex it leaves; 4308 x 3104
  k37.mp4         the film, 1920 x 1080, 30 frames per second, 68 s
  k37.txt         what the run checked and printed, and the SHA-256 of every file it wrote
and into the folder given with --data (default: data/ beside src/):
  k37_data.json   every number and object that the stills, the film and its text show
The page k37.html is not written by this script; it computes its own numbers in the browser.

Run, from any folder:
  python3 -I src/k37.py --record /path/to/release-v1.2 [--out DIR] [--data DIR] [--no-film] [--preview]
--preview draws smaller stills, and the film at half size and 12 frames per second, for a quick
look; the shipped files come from a run without it.

Deterministic: the same record gives the same bytes. The drawing is numpy; the film is piped to
ffmpeg (libx264, bit-exact flags); the text of the film is drawn by ImageMagick with the font
file named by K37_FONT (default /System/Library/Fonts/Supplemental/Arial Unicode.ttf; K37_FONT_TITLE
may name another for the titles).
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

import numpy as np

N = 36
K = 6
HALF = 18
CAP = 4
# Pinned values of the record, version 1.2: the SHA-256 of its SHA256SUMS and of K36_6col.txt.
SUMS_SHA256 = "580920ba95300a6bb71b7fb05bd00ed455e4081e6ba5164a3ed0e6da707763e2"
CERT_SHA256 = "c08a0724e727d8b7376b5a7cf184a0d71d42741245d6071ce2611b59427a69d4"
RECORD_FILES = ("K36_6col.txt", "LEAN-NOTES.md", "NOTE.md", "NOTE.pdf", "README.md", "SWEEP-RECORD.md",
                "SidonPartition.lean", "SidonPartitionAxioms.lean", "check_extension.py", "check_k36.py")
COLUMNS = 108            # glyphs per row in the census of the film


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


LOG = []


def log(line, keep=True):
    sys.stdout.write(line + "\n")
    sys.stdout.flush()
    if keep:
        LOG.append(line)


# ---------------------------------------------------------------------------
# 1. The record
# ---------------------------------------------------------------------------
def read_record(folder):
    with open(os.path.join(folder, "SHA256SUMS"), "rb") as h:
        sums = h.read()
    need(hashlib.sha256(sums).hexdigest() == SUMS_SHA256, "SHA256SUMS is not the one of version 1.2")
    listed = {}
    for line in sums.decode("ascii").splitlines():
        need(len(line) > 66 and line[64:66] == "  ", "SHA256SUMS: unexpected line")
        listed[line[66:]] = line[:64]
    need(tuple(sorted(listed)) == tuple(sorted(RECORD_FILES)), "SHA256SUMS does not list the ten files")
    digests = {"SHA256SUMS": SUMS_SHA256}
    blobs = {}
    for name in sorted(listed):
        with open(os.path.join(folder, name), "rb") as h:
            data = h.read()
        d = hashlib.sha256(data).hexdigest()
        need(d == listed[name], "SHA-256 of %s differs from SHA256SUMS" % name)
        digests[name] = d
        blobs[name] = data
    need(digests["K36_6col.txt"] == CERT_SHA256, "K36_6col.txt is not the pinned file")
    lines = blobs["K36_6col.txt"].decode("ascii").rstrip("\n").split("\n")
    body = [l for l in lines if not l.startswith("#")]
    need(body[0] == "36 6" and len(body) == 37, "K36_6col.txt: unexpected layout")
    matrix = []
    for r in range(N):
        row = body[1 + r].split(" ")
        need(len(row) == N and row[r] == "-", "K36_6col.txt: row %d" % r)
        vals = []
        for c in range(N):
            if c == r:
                vals.append(None)
            else:
                need(row[c] in ("0", "1", "2", "3", "4", "5"), "K36_6col.txt: entry")
                vals.append(int(row[c]))
        matrix.append(vals)
    note = blobs["NOTE.md"].decode("utf-8")
    found = re.findall(r"S_(\d) &= \\\{([0-9, ]+)\\\}", note)
    need(len(found) == 6, "NOTE.md: the six sets of section 2 were not found")
    printed = [None] * 6
    for i, body_ in found:
        printed[int(i)] = tuple(int(v) for v in body_.split(","))
    return matrix, tuple(printed), digests


def classes_of_matrix(matrix):
    colour_of_sum = [None] * N
    for x in range(N):
        for y in range(N):
            if x != y:
                s = (x + y) % N
                c = matrix[x][y]
                need(matrix[y][x] == c, "matrix not symmetric")
                need(colour_of_sum[s] in (None, c), "the colour is not a function of x + y")
                colour_of_sum[s] = c
    need(None not in colour_of_sum, "some sum has no edge")
    return tuple(tuple(s for s in range(N) if colour_of_sum[s] == i) for i in range(K))


# ---------------------------------------------------------------------------
# 2. Definitions of the note (sections 2 and 8)
# ---------------------------------------------------------------------------
def is_sidon(S):
    sums = set()
    for i in range(len(S)):
        for j in range(i, len(S)):
            t = (S[i] + S[j]) % N
            if t in sums:
                return False
            sums.add(t)
    return True


def mask_of(xs):
    m = 0
    for x in xs:
        m |= 1 << x
    return m


def members(m):
    return tuple(x for x in range(N) if m >> x & 1)


def neighbours(S):
    """nbr[x]: the neighbours of x in G_S, the z != x with x + z in S, as a bit mask."""
    out = []
    for x in range(N):
        m = 0
        for s in S:
            z = (s - x) % N
            if z != x:
                m |= 1 << z
        out.append(m)
    return out


def admissible_sets(S):
    """Every set admissible for S (no two elements with a common neighbour in G_S), as
    increasing tuples, in lexicographic order."""
    nbr = neighbours(S)
    conf = [0] * N
    for a in range(N):
        for b in range(a + 1, N):
            if nbr[a] & nbr[b]:
                conf[a] |= 1 << b
                conf[b] |= 1 << a
    found = []

    def ext(cands, cur):
        found.append(tuple(cur))
        while cands:
            low = cands & -cands
            cands ^= low
            x = low.bit_length() - 1
            ext(cands & ~conf[x], cur + [x])

    ext((1 << N) - 1, [])
    return sorted(found)


class Admissible:
    def __init__(self):
        self.cache = {}

    def get(self, S):
        S = tuple(sorted(S))
        if S not in self.cache:
            adm = admissible_sets(S)
            self.cache[S] = {"lex": [(a, mask_of(a)) for a in adm],
                             "big": sorted(((a, mask_of(a)) for a in adm), key=lambda e: (-len(e[0]), e[0])),
                             "cap": max(len(a) for a in adm), "fours": sum(1 for a in adm if len(a) == 4),
                             "nbr": neighbours(S)}
        return self.cache[S]


def best_selections(classes, A):
    """The largest total size of pairwise disjoint sets N_0, ..., N_5 with N_i admissible for
    classes[i], and every selection that reaches it, in lexicographic order."""
    lists = [A.get(S)["big"] for S in classes]
    best = [-1, []]

    def rec(i, used, cur, chosen):
        if cur + CAP * (K - i) < best[0]:
            return
        if i == K:
            if cur > best[0]:
                best[0], best[1] = cur, [tuple(chosen)]
            elif cur == best[0]:
                best[1].append(tuple(chosen))
            return
        for a, m in lists[i]:
            if cur + len(a) + CAP * (K - 1 - i) < best[0]:
                break
            if m & used:
                continue
            chosen.append(a)
            rec(i + 1, used | m, cur + len(a), chosen)
            chosen.pop()

    rec(0, 0, 0, [])
    return best[0], sorted(best[1])


def first_selection(classes, A, best):
    """The lexicographically first selection of total size best (each class's admissible sets
    are tried in lexicographic order, the classes in the order given)."""
    lists = [A.get(S)["lex"] for S in classes]

    def rec(i, used, cur, chosen):
        if i == K:
            return tuple(chosen) if cur == best else None
        for a, m in lists[i]:
            if m & used or cur + len(a) + CAP * (K - 1 - i) < best:
                continue
            chosen.append(a)
            r = rec(i + 1, used | m, cur + len(a), chosen)
            chosen.pop()
            if r is not None:
                return r
        return None

    return rec(0, 0, 0, [])


def all_sidon_sets():
    with0 = [(0,) + r for r in itertools.combinations(range(1, N), 5) if is_sidon((0,) + r)]
    return sorted(set(tuple(sorted((x + t) % N for x in S)) for S in with0 for t in range(N))), len(with0)


def all_partitions(sidon):
    """Every partition of Z_36 into six Sidon sets of six elements, found exhaustively: the set that
    holds the least element not yet covered is chosen in every possible way. Each partition is a
    tuple of its classes in increasing order (so in order of their least elements)."""
    masks = [mask_of(S) for S in sidon]
    found = []

    def ext(cands, todo, chosen):
        if todo == 0:
            found.append(tuple(sorted(members(b) for b in chosen)))
            return
        low = todo & -todo
        for b in cands:
            if b & low:
                ext([c for c in cands if not c & b], todo & ~b, chosen + [b])

    ext(masks, (1 << N) - 1, [])
    return sorted(found)


UNITS = tuple(u for u in range(1, N) if u % 2 and u % 3)


def image(P, u, t2):
    """The partition uP + t2 (t2 even): the map x -> ux + t2/2 of the vertices carries the
    sum-colouring of P to that of uP + t2."""
    return tuple(sorted(tuple(sorted((u * x + t2) % N for x in S)) for S in P))


def glyph_strings(classes, selection):
    """'s': for each sum, the index of its class; 'w': for each vertex, the index of the set of the
    selection that holds it, or '.'."""
    s = ["?"] * N
    for j, S in enumerate(classes):
        for x in S:
            s[x] = str(j)
    w = ["."] * N
    for j, a in enumerate(selection):
        for x in a:
            w[x] = str(j)
    return "".join(s), "".join(w)


# ---------------------------------------------------------------------------
# 3. All the numbers
# ---------------------------------------------------------------------------
def compute(record):
    t0 = time.time()
    matrix, printed, digests = read_record(record)
    for name in sorted(digests):
        log("record file %-27s sha256 %s" % (name, digests[name]))
    note_classes = classes_of_matrix(matrix)
    need(note_classes == printed, "the classes of the matrix differ from the six sets printed in NOTE.md")
    need(sorted(x for S in note_classes for x in S) == list(range(N)), "the classes do not partition Z_36")
    need(all(is_sidon(S) for S in note_classes), "a class is not a Sidon set")
    log("classes of K36_6col.txt, by the colour of the edges with each sum: the six sets of NOTE.md, section 2: ok")
    # Drawing order: by least element. It gives each class its colour and, in the tower, its layer.
    order = sorted(range(K), key=lambda i: note_classes[i][0])
    classes = tuple(note_classes[i] for i in order)
    cos_ = [None] * N
    for j, S in enumerate(classes):
        for s in S:
            cos_[s] = j
    edges = [(x, y, cos_[(x + y) % N]) for x in range(N) for y in range(x + 1, N)]
    for x, y, j in edges:
        need(order[j] == matrix[x][y], "drawing colour against the matrix")
    per_colour = [sum(1 for e in edges if e[2] == j) for j in range(K)]
    need(sorted(per_colour) == [104, 104, 104, 106, 106, 106] and len(edges) == 630, "edges per colour")
    nbm = [[0] * N for _ in range(K)]
    for x, y, j in edges:
        nbm[j][x] |= 1 << y
        nbm[j][y] |= 1 << x
    most = max(bin(nbm[j][a] & nbm[j][b]).count("1") for j in range(K) for a in range(N) for b in range(a + 1, N))
    need(most == 1, "two vertices with two common neighbours in one colour")
    log("630 edges; per colour, in drawing order (S_%s): %s; in each colour two vertices have at most one"
        " common neighbour, so no 4-cycle has one colour: ok" % (", S_".join(map(str, order)),
                                                                ", ".join(map(str, per_colour))))

    A = Admissible()
    per_class = []
    for j, S in enumerate(classes):
        info = A.get(S)
        need(info["cap"] == CAP, "cap of class %d" % j)
        per_class.append({"note_index": order[j], "set": list(S), "edges": per_colour[j], "cap": info["cap"],
                          "admissible_sets": len(info["lex"]),
                          "admissible_4_sets": [list(a) for a, _ in info["lex"] if len(a) == 4]})
    best, sels = best_selections(classes, A)
    need(best == 6 * CAP, "the largest number of edges at w is %d" % best)
    first = first_selection(classes, A, best)
    need(first == sels[0], "first selection")
    reach = {x: j for j, a in enumerate(first) for x in a}
    left = [b for b in range(N) if b not in reach]
    need(len(left) == N - best, "left")
    blocks = []
    for b in left:
        row = []
        for j, S in enumerate(classes):
            nbr = A.get(S)["nbr"]
            cyc = sorted((a, z) for a in first[j] for z in members(nbr[a] & nbr[b]) if z not in (a, b))
            need(cyc, "vertex %d is not blocked in colour %d" % (b, j))
            Sset = set(S)
            for a, z in cyc:
                need(len({a, z, b}) == 3 and (a + z) % N in Sset and (z + b) % N in Sset, "cycle")
            row.append([list(c) for c in cyc])
        blocks.append({"vertex": b, "cycles": row})
    log("record colouring: at most %d of the 36 edges at an added vertex w can be coloured, in %d ways; the"
        " first, in drawing order: %s; left: %s; each of the %d left closes a 4-cycle in each of the 6"
        " colours (%d cycles in all)" % (best, len(sels), " ".join("{%s}" % ", ".join(map(str, a)) for a in first),
                                          ", ".join(map(str, left)), len(left),
                                          sum(len(c) for bl in blocks for c in bl["cycles"])))

    sidon, with0 = all_sidon_sets()
    need((len(sidon), with0) == (1728, 288), "Sidon sets: %d, %d with 0" % (len(sidon), with0))
    caps = {}
    fours = {}
    for S in sidon:
        info = A.get(S)
        caps[info["cap"]] = caps.get(info["cap"], 0) + 1
        fours[info["fours"]] = fours.get(info["fours"], 0) + 1
    need(caps == {CAP: 1728}, "cap(S): %r" % caps)
    need(sorted(fours.items()) == [(1, 432), (2, 216), (3, 648), (4, 216), (7, 216)], "admissible 4-sets")
    log("Sidon sets of six elements of Z_36: %d (%d contain 0); cap(S) = 4 for every one; admissible 4-sets"
        " per set: %s" % (len(sidon), with0, ", ".join("%d for %d" % kv for kv in sorted(fours.items()))))
    parts = all_partitions(sidon)
    need(len(parts) == 9072 and len(set(parts)) == 9072, "partitions: %d" % len(parts))
    rec = tuple(sorted(note_classes))
    need(rec == classes, "drawing order is the sorted order")
    index = {P: k for k, P in enumerate(parts)}
    need(rec in index, "the record's partition is not among them")
    log("partitions of Z_36 into six Sidon sets: %d" % len(parts))

    orbit_of = [None] * len(parts)
    orbits = []
    glyph = [None] * len(parts)
    starts = [index[rec]] + list(range(len(parts)))
    for k0 in starts:
        if orbit_of[k0] is not None:
            continue
        P0 = parts[k0]
        b0, sels0 = best_selections(P0, A)
        f0 = first_selection(P0, A, b0)
        need(f0 == sels0[0], "first selection of an orbit")
        mem = []
        for u in UNITS:
            for t in range(N // 2):
                Q = image(P0, u, 2 * t)
                k = index[Q]
                if orbit_of[k] is None:
                    orbit_of[k] = len(orbits)
                    cls = tuple(tuple(sorted((u * x + 2 * t) % N for x in S)) for S in P0)
                    sel = tuple(tuple(sorted((u * x + t) % N for x in a)) for a in f0)
                    need(tuple(sorted(cls)) == Q, "carried classes")
                    s, w = glyph_strings(cls, sel)
                    glyph[k] = {"s": s, "w": w, "n": b0, "m": [u, t]}
                    mem.append(k)
                else:
                    need(orbit_of[k] == len(orbits), "orbits overlap")
        orbits.append({"start": k0, "size": len(mem), "largest": b0, "ways": len(sels0), "members": mem})
    need(len(orbits) == 55 and sum(o["size"] for o in orbits) == 9072, "orbits: %d" % len(orbits))
    sizes = sorted(o["size"] for o in orbits)
    need(sizes == [36] * 2 + [72] * 2 + [108] * 20 + [216] * 31, "orbit sizes")
    hist = {}
    for o in orbits:
        hist[o["largest"]] = hist.get(o["largest"], 0) + o["size"]
    need(sorted(hist.items()) == [(21, 216), (22, 2376), (23, 3348), (24, 3132)], "census %r" % sorted(hist.items()))
    log("orbits of the partitions under P -> uP + 2t (u a unit): %d, of sizes %s" % (
        len(orbits), ", ".join("%d x %d" % (sizes.count(z), z) for z in sorted(set(sizes), reverse=True))))
    log("most edges at an added vertex that can be coloured, over all %d colourings: %s" % (
        len(parts), ", ".join("%d for %s" % (n, "{:,}".format(hist[n])) for n in sorted(hist, reverse=True))))

    # Every glyph against the definitions: its classes are the partition, each set of its selection is
    # admissible for the class of the same index, the sets are disjoint, and their sizes add up.
    for k, P in enumerate(parts):
        g = glyph[k]
        cls = [tuple(x for x in range(N) if g["s"][x] == str(j)) for j in range(K)]
        need(tuple(sorted(cls)) == P, "glyph classes")
        sel = [tuple(x for x in range(N) if g["w"][x] == str(j)) for j in range(K)]
        need(sum(len(a) for a in sel) == g["n"], "glyph size")
        for S, a in zip(cls, sel):
            Sset = set(S)
            for p, q in itertools.combinations(a, 2):
                need(not any((p + z) % N in Sset and (q + z) % N in Sset and z not in (p, q) for z in range(N)),
                     "glyph selection not admissible")
    log("each of the %d glyphs: a selection of that size, admissible class by class: ok" % len(parts))

    # Census order: by the largest number, then orbits (the record's first, then by size and first
    # member), then the members in the order the maps (u, t) reach them.
    grid = []
    orbit_rank = []
    for n in sorted(hist, reverse=True):
        band = [o for o in orbits if o["largest"] == n]
        band.sort(key=lambda o: (0 if o["start"] == index[rec] else 1, -o["size"], o["start"]))
        for o in band:
            orbit_rank.append(o)
            for k in o["members"]:
                grid.append(k)
    need(grid[0] == index[rec], "the record's colouring is not first")
    rank_of = {id(o): r for r, o in enumerate(orbit_rank)}
    glyphs = []
    for k in grid:
        g = dict(glyph[k])
        g["o"] = rank_of[id(orbits[orbit_of[k]])]
        glyphs.append(g)
    log("census order: %d glyphs, the record's colouring first; in the film %d to a row, in the still %d columns"
        " of %d rows" % (len(glyphs), COLUMNS, PANELS, PANEL_ROWS))
    log("data: %.1f s" % (time.time() - t0), keep=False)

    data = {
        "piece": "Four to a colour",
        "record": {"version": "1.2", "files": {k: digests[k] for k in sorted(digests)}},
        "note_classes": [list(S) for S in note_classes],
        "order": order,
        "classes": [list(S) for S in classes],
        "colour_of_sum": cos_,
        "edges_per_colour": per_colour,
        "per_class": per_class,
        "largest": best,
        "selections": [[list(a) for a in s] for s in sels],
        "drawn": [list(a) for a in first],
        "left": left,
        "blocks": blocks,
        "sidon_sets": len(sidon), "sidon_sets_with_0": with0,
        "cap_histogram": {str(k): v for k, v in sorted(caps.items())},
        "admissible_4_sets_histogram": {str(k): v for k, v in sorted(fours.items())},
        "partitions": len(parts),
        "orbits": [{"size": o["size"], "largest": o["largest"], "ways": o["ways"],
                    "start": glyph_strings(parts[o["start"]], ())[0]} for o in orbit_rank],
        "census_histogram": {str(k): v for k, v in sorted(hist.items())},
        "columns": COLUMNS,
        "glyphs": glyphs,
    }
    data["texts"] = film_texts(data)
    return data


def thousands(n):
    return "{:,}".format(n)


# The words of the film. Each is filled from the data; the self-check fills them again from its own
# numbers and compares.
TEXTS = [
    ("K{sub36}, coloured by sums",
     "The 36 vertices are the elements of \u2124{sub36}, vertex x at 10x degrees. The edge {{x, y}} takes "
     "the colour of the class that holds x + y mod 36. The edges with one sum are parallel chords; the "
     "reflection x \u21a6 s \u2212 x swaps their ends."),
    ("Six colours, six layers",
     "The six classes S{sub0}, ..., S{sub5} are Sidon sets and partition \u2124{sub36}. Each colour, lifted to "
     "its own layer, has {edges_min} or {edges_max} of the {edges} edges and no 4-cycle, by the lemma that "
     "Ling gives for any abelian group; Chung and Graham colour by sums in the same way."),
    ("A 37th vertex",
     "Add a vertex w. Each of its 36 edges needs a colour, and no 4-cycle may close in one colour."),
    ("Four to a colour",
     "Two vertices joined to w in one colour may have no other common neighbour in that colour. Section 8 of "
     "the note: at most {cap} in each colour, by its program (its proof gives 5), so at most "
     "{cap6} of the 36.\n\nColoured so far: {count}."),
    ("Twelve are left",
     "For this colouring {largest} can be coloured, in {ways} ways, by this piece's count; this is the first. Left: {left}."),
    ("Every colour closes a cycle",
     "An edge from w to {b} in a colour would close a 4-cycle w, a, z, {b} in that colour, with a "
     "already joined to w. It is so for each of the {nleft} in each of the six colours."
     "\n\nHere: w, {a}, {z}, {b}."),
    ("Seen from above",
     "The edges at w, seen down the axis: {largest} spokes and {nleft} gaps."),
    ("All {partitions}",
     "Every partition of \u2124{sub36} into six Sidon sets, each drawn as the most edges at w that can be "
     "coloured: {h24} reach 24, {h23} reach 23, {h22} reach 22 and {h21} reach 21. None reaches 36, so "
     "none takes a 37th vertex, as section 8 of the note shows; these counts are this piece's."),
    ("All {partitions}, unrolled",
     "Each row is one of them: its 36 cells are the vertices 0 to 35, in the colour of their edge to w, "
     "black when left. {panels} columns of {rows} rows: first the {h24} that reach 24, then 23, 22 and 21, "
     "from one white mark to the next. Where the stripes run down to the right, each row is the row above "
     "turned by 10 degrees."),
]
SUBS = {"sub36": "\u2083\u2086", "sub0": "\u2080", "sub5": "\u2085"}


def text_values(d):
    h = d["census_histogram"]
    return dict(SUBS, edges=630, edges_min=min(d["edges_per_colour"]), edges_max=max(d["edges_per_colour"]),
                cap=CAP, cap6=6 * CAP, largest=d["largest"], ways=len(d["selections"]),
                left=", ".join(map(str, d["left"])), nleft=len(d["left"]), b=d["left"][0],
                partitions=thousands(d["partitions"]), h24=thousands(h["24"]), h23=thousands(h["23"]),
                h22=thousands(h["22"]), h21=thousands(h["21"]), panels=PANELS, rows=PANEL_ROWS)


def film_texts(d):
    """Every panel of words in the film, in order: chapter 4 once for each count 0, 4, ..., 24, and
    chapter 6 once for each colour, with the cycle it shows."""
    v = text_values(d)
    out = []
    for title, body in TEXTS:
        if "{count}" in body:
            for c in range(0, 6 * CAP + 1, CAP):
                out.append([title.format(**v), body.format(count=c, **v)])
        elif "{a}" in body:
            for j in range(K):
                a, z = d["blocks"][0]["cycles"][j][0]
                out.append([title.format(**v), body.format(a=a, z=z, **v)])
        else:
            out.append([title.format(**v), body.format(**v)])
    return {"templates": [list(t) for t in TEXTS], "filled": out}


def write_json(path, data):
    text = json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n"
    with open(path, "w") as h:
        h.write(text)


# ---------------------------------------------------------------------------
# 4. Drawing: additive light in numpy
# ---------------------------------------------------------------------------
def png_bytes(img):
    """img: uint8 (h, w, 3). PNG, filter Sub on every row, zlib level 9."""
    h, w, _ = img.shape
    a = img.reshape(h, w * 3).astype(np.int16)
    sub = a.copy()
    sub[:, 3:] = (a[:, 3:] - a[:, :-3]) % 256
    sub = sub.astype(np.uint8)
    raw = b"".join(b"\x01" + sub[y].tobytes() for y in range(h))

    def chunk(kind, payload):
        return (struct.pack(">I", len(payload)) + kind + payload
                + struct.pack(">I", zlib.crc32(kind + payload) & 0xFFFFFFFF))

    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


class Camera:
    """Looks at target from elevation elev and azimuth azim (degrees) at distance dist. The screen's
    up is the direction of rising elevation, so the view stays defined straight from above."""

    def __init__(self, elev, azim, dist, fov, w, h, target=(0.0, 0.0, 0.0), x0=0.0, y0=0.0):
        e, a = np.radians(elev), np.radians(azim)
        self.target = np.asarray(target, float)
        self.pos = self.target + dist * np.array([np.cos(e) * np.cos(a), np.sin(e), np.cos(e) * np.sin(a)])
        self.f = (self.target - self.pos) / dist
        self.u = np.array([-np.sin(e) * np.cos(a), np.cos(e), -np.sin(e) * np.sin(a)])
        self.r = np.cross(self.f, self.u)
        self.dist = dist
        self.w, self.h, self.x0, self.y0 = w, h, x0, y0
        self.s = 0.5 * min(w, h) / np.tan(np.radians(fov) / 2)

    def project(self, P):
        P = np.asarray(P, float) - self.pos
        z = P @ self.f
        return np.stack([self.x0 + self.w / 2 + self.s * (P @ self.r) / z,
                         self.y0 + self.h / 2 - self.s * (P @ self.u) / z], -1), z


class Light:
    """Float buffers by line weight; a line is a row of bilinear splats along its length."""

    def __init__(self, W, H):
        self.W, self.H = W, H
        self.pending = {}

    def add(self, key, xy, rgb):
        if len(xy):
            self.pending.setdefault(key, []).append((np.asarray(xy, float), np.asarray(rgb, float)))

    def get(self, key):
        out = np.zeros((3, self.H * self.W), np.float64)
        if key in self.pending:
            xy = np.concatenate([p[0] for p in self.pending[key]])
            rgb = np.concatenate([p[1] for p in self.pending[key]])
            x = xy[:, 0] - 0.5
            y = xy[:, 1] - 0.5
            ok = (x >= 0) & (y >= 0) & (x < self.W - 1) & (y < self.H - 1)
            x, y, rgb = x[ok], y[ok], rgb[ok]
            x0 = np.floor(x).astype(np.int64)
            y0 = np.floor(y).astype(np.int64)
            fx = x - x0
            fy = y - y0
            base = y0 * self.W + x0
            idx = np.concatenate([base, base + 1, base + self.W, base + self.W + 1])
            ww = np.concatenate([(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy])
            n = self.W * self.H
            for c in range(3):
                out[c] = np.bincount(idx, weights=np.tile(rgb[:, c], 4) * ww, minlength=n)
        return out.reshape(3, self.H, self.W).astype(np.float32)

    def lines(self, key, A, B, ca, cb=None, step=0.5, dash=None):
        """A, B: (n, 2) pixel ends; ca, cb: (n, 3) light per pixel of length at A and at B."""
        A = np.asarray(A, float)
        B = np.asarray(B, float)
        if len(A) == 0:
            return
        ca = np.asarray(ca, float)
        cb = ca if cb is None else np.asarray(cb, float)
        L = np.linalg.norm(B - A, axis=1)
        k = np.maximum(1, np.ceil(L / step).astype(np.int64))
        k = np.minimum(k, 20000)
        seg = np.repeat(np.arange(len(A)), k)
        start = np.cumsum(k) - k
        j = np.arange(int(k.sum())) - np.repeat(start, k)
        t = (j + 0.5) / np.repeat(k, k)
        P = A[seg] + (B - A)[seg] * t[:, None]
        w = (L / k)[seg][:, None] * (ca[seg] * (1 - t)[:, None] + cb[seg] * t[:, None])
        if dash is not None:
            on, off = dash
            keep = ((t * L[seg]) % (on + off)) < on
            P, w = P[keep], w[keep]
        self.add(key, P, w)


def blur1(a, sigma, axis):
    r = int(np.ceil(3 * sigma))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    k = (k / k.sum()).astype(np.float32)
    n = a.shape[axis]
    pad = [(0, 0)] * a.ndim
    pad[axis] = (r, r)
    p = np.pad(a, pad)
    out = np.zeros_like(a)
    for i, kv in enumerate(k):
        sl = [slice(None)] * a.ndim
        sl[axis] = slice(i, i + n)
        out += kv * p[tuple(sl)]
    return out


def blur(a, sigma):
    """Gaussian blur of a (3, h, w) array; large sigmas through a half-size copy."""
    if sigma <= 0.05:
        return a
    if sigma > 3:
        c, h, w = a.shape
        h2, w2 = h // 2, w // 2
        d = a[:, :2 * h2, :2 * w2].reshape(c, h2, 2, w2, 2).mean(axis=(2, 4))
        d = blur(d, np.sqrt(sigma ** 2 - 1.0) / 2)
        u = np.zeros_like(a)
        u[:, :2 * h2, :2 * w2] = np.repeat(np.repeat(d, 2, axis=1), 2, axis=2)
        return blur1(blur1(u, 0.85, 1), 0.85, 2)
    return blur1(blur1(a, sigma, 1), sigma, 2)


def tone(a, exposure=1.0):
    """(3, h, w) light to uint8 (h, w, 3): 1 - exp(-x), then gamma 1/2.2."""
    x = 1.0 - np.exp(-exposure * np.maximum(a, 0))
    x = np.power(np.clip(x, 0, 1), 1 / 2.2)
    return np.ascontiguousarray((np.transpose(x, (1, 2, 0)) * 255 + 0.5).astype(np.uint8))


# Colours, in drawing order (classes by least element), as light per pixel of line.
PALETTE = np.array([
    [1.00, 0.40, 0.03],   # amber
    [1.00, 0.09, 0.10],   # red
    [0.92, 0.07, 0.72],   # magenta
    [0.30, 0.13, 1.00],   # violet
    [0.03, 0.40, 1.00],   # blue
    [0.02, 0.88, 0.32],   # green
])
WHITE = np.array([0.90, 0.94, 1.00])


# ---------------------------------------------------------------------------
# 5. The tower
# ---------------------------------------------------------------------------
LAYER_Y = (1.25, 0.75, 0.25, -0.25, -0.75, -1.25)
TAU = 2 * np.pi


def vpos(x, y):
    a = TAU * x / N
    return np.array([np.cos(a), y, np.sin(a)])


def smooth(t):
    t = min(1.0, max(0.0, t))
    return t * t * (3 - 2 * t)


def ramp(t, a, b):
    return smooth((t - a) / (b - a)) if b > a else float(t >= a)


def draw_tower(d, st, cam, L, px):
    """One view of the tower into the Light L. st: the state (see film_state and hero_state)."""
    cos_ = d["colour_of_sum"]
    e = st.get("explode", 1.0)
    ys = [e * y for y in LAYER_Y]
    dim = st.get("dim", [1.0] * K)
    fog_k = st.get("fog", 0.14)

    def fog(z):
        return np.exp(-fog_k * (z - cam.dist))

    def seg(key, P0, P1, c0, c1=None, dash=None):
        if not P0:
            return
        a, za = cam.project(np.array(P0))
        b, zb = cam.project(np.array(P1))
        c0 = np.array(c0, float)
        c1 = c0 if c1 is None else np.array(c1, float)
        L.lines(key, a, b, c0 * fog(za)[:, None] * px, c1 * fog(zb)[:, None] * px, dash=dash)

    reveal = st.get("reveal", N + 1)
    flash = st.get("flash", {})
    ck = st.get("chord_k", 0.085)
    if ck > 0:
        P0, P1, C = [], [], []
        for x in range(N):
            for y in range(x + 1, N):
                s = (x + y) % N
                r = min(1.0, max(0.0, reveal - s))
                if r <= 0:
                    continue
                j = cos_[s]
                P0.append(vpos(x, ys[j]))
                P1.append(vpos(y, ys[j]))
                C.append(PALETTE[j] * ck * r * dim[j] * (1 + flash.get(s, 0.0)))
        seg("fine", P0, P1, C)
    mirrors = st.get("mirrors", {})
    if mirrors:
        P0, P1, C = [], [], []
        for s, k in sorted(mirrors.items()):
            if k <= 0:
                continue
            j = cos_[s]
            a = np.pi * s / N
            v = np.array([np.cos(a), 0.0, np.sin(a)]) * 1.12
            c = np.array([0.0, ys[j], 0.0])
            P0.append(c - v)
            P1.append(c + v)
            C.append((0.5 * PALETTE[j] + 0.5 * WHITE) * k)
        seg("fine", P0, P1, C, dash=(7 * px, 6 * px))
    rk = st.get("rim_k", 0.09)
    if rk > 0:
        P0, P1, C = [], [], []
        for j in range(K):
            for x in range(N):
                P0.append(vpos(x, ys[j]))
                P1.append(vpos(x + 1, ys[j]))
                C.append((0.5 * WHITE + 0.5 * PALETTE[j]) * rk * dim[j])
        seg("fine", P0, P1, C)
    P0, P1, C = [], [], []
    for j, quad, k in st.get("quads", []):
        if k <= 0:
            continue
        q = sorted(quad)
        for i in range(len(q)):
            P0.append(vpos(q[i], ys[j]))
            P1.append(vpos(q[(i + 1) % len(q)], ys[j]))
            C.append(PALETTE[j] * k)
    seg("bold", P0, P1, C)
    apex = np.zeros(3)
    P0, P1, C0, C1 = [], [], [], []
    for x, j, p, k in st.get("rays", []):
        if p <= 0 or k <= 0:
            continue
        end = vpos(x, ys[j])
        P0.append(apex)
        P1.append(apex + p * (end - apex))
        C0.append((PALETTE[j] * 1.1 + WHITE * 0.9) * k)
        C1.append((PALETTE[j] * (1.1 + 0.2 * p) + WHITE * 0.9 * (1 - p)) * k)
    seg("bold", P0, P1, C0, C1)
    P0, P1, C = [], [], []
    for x, j, p, k in st.get("ghosts", []):
        if p <= 0 or k <= 0:
            continue
        end = vpos(x, ys[j])
        P0.append(apex)
        P1.append(apex + p * (end - apex))
        C.append((0.4 * PALETTE[j] + 0.6 * WHITE) * 2.4 * k)
    seg("bold", P0, P1, C, dash=(10 * px, 8 * px))
    P0, P1, C = [], [], []
    for j, a, z, b, k in st.get("cycles", []):
        if k <= 0:
            continue
        for u, v in ((a, z), (z, b)):
            P0.append(vpos(u, ys[j]))
            P1.append(vpos(v, ys[j]))
            C.append((0.5 * PALETTE[j] + 0.5 * WHITE) * 3.0 * k)
    seg("bold", P0, P1, C)
    pk = st.get("posts", 0.0)
    if pk > 0 and st.get("left"):
        lo, hi = min(ys) - 0.16, max(ys) + 0.16
        P0, P1, C = [], [], []
        for x in st["left"]:
            P0.append(vpos(x, lo))
            P1.append(vpos(x, hi))
            C.append(WHITE * 0.22 * pk)
        seg("bold", P0, P1, C)
    reached = {}
    for x, j, p, k in st.get("rays", []):
        if p >= 1:
            reached[(x, j)] = k
    lit = {(x, j): k for x, j, k in st.get("lit", [])}
    dk = st.get("dots", 1.0)
    pts, w = [], []
    for j in range(K):
        for x in range(N):
            v = WHITE * 0.20 * dk * dim[j]
            if (x, j) in reached:
                v = v + PALETTE[j] * 2.4 * reached[(x, j)]
            if (x, j) in lit:
                v = v + WHITE * 4.0 * lit[(x, j)]
            if pk > 0 and x in st.get("left", ()):
                v = v + WHITE * 0.7 * pk
            pts.append(vpos(x, ys[j]))
            w.append(v)
    xy, z = cam.project(np.array(pts))
    L.add("dots", xy, np.array(w) * fog(z)[:, None] * px * px)
    ak = st.get("apex", 0.0)
    if ak > 0:
        xy, z = cam.project(apex[None])
        L.add("apex", xy, np.array([WHITE]) * ak * px * px)


def develop(L, px, exposure=1.0, glow=1.0):
    img = blur(L.get("fine"), 0.62 * px) + blur(L.get("bold"), 0.95 * px) + 2.2 * blur(L.get("dots"), 1.5 * px)
    img = img + glow * (0.22 * blur(img, 4.5 * px) + 0.13 * blur(img, 20 * px))
    ap = L.get("apex")
    if ap.any():
        img = img + 14.0 * blur(ap, 1.2 * px) + 60.0 * blur(ap, 7 * px) + 40.0 * blur(ap, 26 * px)
    return img


def hero_state(d):
    drawn = d["drawn"]
    return {"apex": 1.0, "left": d["left"], "posts": 1.0, "chord_k": 0.12,
            "quads": [(j, q, 0.65) for j, q in enumerate(drawn)],
            "rays": [(x, j, 1.0, 1.0) for j, q in enumerate(drawn) for x in q]}


HERO_CAM = dict(elev=19.0, azim=203.0, dist=6.5, fov=34.0)


def draw_hero(d, size):
    px = size / 1080.0
    cam = Camera(HERO_CAM["elev"], HERO_CAM["azim"], HERO_CAM["dist"], HERO_CAM["fov"], size, size,
                 target=(0.0, -0.05, 0.0))
    L = Light(size, size)
    draw_tower(d, hero_state(d), cam, L, px)
    return tone(develop(L, px))


# ---------------------------------------------------------------------------
# 6. The census: in the film a glyph for each partition, in the still a row of cells
# ---------------------------------------------------------------------------
BAND_GAP = 0.75          # empty space between bands, in cells


def census_layout(d):
    """Grid position (column, row) of each glyph, rows counted in cells with the gaps between bands."""
    pos = []
    row = 0.0
    prev = None
    col = 0
    for g in d["glyphs"]:
        if prev is not None and g["n"] != prev:
            row += (1 + BAND_GAP) if col else BAND_GAP
            col = 0
        elif prev is not None and col == COLUMNS:
            row += 1
            col = 0
        pos.append((col, row))
        col += 1
        prev = g["n"]
    return np.array(pos, float), row + 1


GLYPH_R = 0.40
SPOKE_IN = 0.16         # spokes start at this fraction of the radius, leaving the core to w


def unit_glyph():
    """Where vertex x sits in a glyph, as (dx, dy) with y down: x = 0 at the top, clockwise, as the
    tower is seen straight from above with azimuth 180 degrees."""
    a = TAU * np.arange(N) / N
    return np.stack([np.sin(a), -np.cos(a)], -1)


_GLYPH_CACHE = {}


def glyph_arrays(d):
    """For all glyphs at once: centres in cells, and every spoke as (glyph, vertex, colour)."""
    key = id(d)
    if key not in _GLYPH_CACHE:
        pos, rows = census_layout(d)
        g, x, j = [], [], []
        for gi, gl in enumerate(d["glyphs"]):
            for v in range(N):
                if gl["w"][v] != ".":
                    g.append(gi)
                    x.append(v)
                    j.append(int(gl["w"][v]))
        _GLYPH_CACHE[key] = (pos + 0.5, np.array(g), np.array(x), np.array(j))
    return _GLYPH_CACHE[key]


def draw_census(d, L, px, view, W, H, ring_k=0.03, spoke_k=0.5, mark=True):
    """view = (fx, fy, scale, Fx, Fy): the pixel of grid point p (in cells) is (p - f) * scale + F.
    Draws only the glyphs that can be seen."""
    centre, sg, sx, sj = glyph_arrays(d)
    fx, fy, sc, Fx, Fy = view
    c = np.stack([(centre[:, 0] - fx) * sc + Fx, (centre[:, 1] - fy) * sc + Fy], -1)
    r = GLYPH_R * sc
    vis = (c[:, 0] > -r - 2) & (c[:, 0] < W + r + 2) & (c[:, 1] > -r - 2) & (c[:, 1] < H + r + 2)
    U = unit_glyph()
    k_line = px * min(1.0, max(0.35, sc / (32 * px)))
    m = vis[sg]
    g, x, j = sg[m], sx[m], sj[m]
    if len(g):
        C = PALETTE[j] * spoke_k * k_line
        L.lines("bold", c[g] + SPOKE_IN * r * U[x], c[g] + r * U[x], C * 0.45, C * 1.25)
        L.add("dots", c[g] + r * U[x], PALETTE[j] * spoke_k * 1.8 * px * px)
    vg = np.nonzero(vis)[0]
    if len(vg):
        ga = np.repeat(vg, N)
        xa = np.tile(np.arange(N), len(vg))
        L.lines("fine", c[ga] + r * U[xa], c[ga] + r * U[(xa + 1) % N],
                np.tile(WHITE * ring_k * k_line, (len(ga), 1)))
        L.add("apex", c[vg], np.tile(WHITE * 0.6 * px * px * min(1.0, sc / (32 * px)), (len(vg), 1)))
    if mark and vis[0]:
        a = TAU * np.arange(64) / 64
        ring = c[0] + 0.49 * sc * np.stack([np.cos(a), np.sin(a)], -1)
        L.lines("fine", ring, np.roll(ring, -1, axis=0), np.tile(WHITE * 0.35 * k_line, (64, 1)))


def develop_census(L, px):
    img = blur(L.get("fine"), 0.6 * px) + blur(L.get("bold"), 0.7 * px) + 1.2 * blur(L.get("dots"), 0.8 * px)
    img = img + 0.10 * blur(img, 3 * px) + 0.05 * blur(img, 12 * px)
    ap = L.get("apex")
    return img + 1.0 * blur(ap, 0.9 * px) + 0.8 * blur(ap, 2.5 * px)


# The census still: every glyph unrolled into a row of 36 cells, vertex x in column x, in the colour of
# its edge to w or black when left; 18 columns of 504 rows, in the order of the glyphs.
PANELS, PANEL_ROWS = 18, 504
BAR_CELL, BAR_GAP, BAR_MARGIN = 6, 20, 40


def barcode_size(cell=BAR_CELL, gap=BAR_GAP, margin=BAR_MARGIN):
    return PANELS * N * cell + (PANELS - 1) * gap + 2 * margin, PANEL_ROWS * cell + 2 * margin


def band_starts(d):
    """Indices of the glyphs that begin a band (a new most number of edges), after the first."""
    return [i for i in range(1, len(d["glyphs"])) if d["glyphs"][i]["n"] != d["glyphs"][i - 1]["n"]]


def draw_barcode(d, cell=BAR_CELL, gap=BAR_GAP, margin=BAR_MARGIN):
    """Linear light, (H, W, 3). A white mark pointing at the row, in the margin or the gap to the left
    of its column, marks the first row, the record's colouring, and each row where a band begins."""
    need(len(d["glyphs"]) == PANELS * PANEL_ROWS, "census rows")
    W, H = barcode_size(cell, gap, margin)
    img = np.zeros((H, W, 3), np.float32)
    lut = np.zeros((K + 1, 3), np.float32)
    lut[:K] = PALETTE * 0.9
    codes = np.array([[K if ch == "." else int(ch) for ch in g["w"]] for g in d["glyphs"]])
    mask = np.ones((cell, cell), np.float32)
    if cell >= 4:
        mask[-1, :] = 0.0
        mask[:, -1] = 0.0
    tile = np.tile(mask, (PANEL_ROWS, N))[:, :, None]
    for p in range(PANELS):
        block = lut[codes[p * PANEL_ROWS:(p + 1) * PANEL_ROWS]]
        block = np.repeat(np.repeat(block, cell, axis=0), cell, axis=1) * tile
        x0 = margin + p * (N * cell + gap)
        img[margin:margin + PANEL_ROWS * cell, x0:x0 + N * cell] = block
    for y, x0, x1 in barcode_marks(d, cell, gap, margin):
        img[y, x0:x1] = WHITE * 0.8
    return img


def barcode_marks(d, cell=BAR_CELL, gap=BAR_GAP, margin=BAR_MARGIN):
    """The pixel runs (row, first column, end column) of the marks: triangles pointing right, their
    tip on the middle of the row they mark, a little left of its column."""
    a, length, clear = cell, max(2, (3 * gap) // 5), max(1, gap // 10)
    runs = []
    for i in [0] + band_starts(d):
        p, r = divmod(i, PANEL_ROWS)
        yc = margin + r * cell + (cell - 1) // 2
        x1 = margin + p * (N * cell + gap) - clear
        for dy in range(-a, a + 1):
            n = (length * (a - abs(dy))) // a
            if n > 0:
                runs.append((yc + dy, x1 - length, x1 - length + n))
    return runs


def encode(img_linear):
    x = np.power(np.clip(img_linear, 0, 1), 1 / 2.2)
    return np.ascontiguousarray((x * 255 + 0.5).astype(np.uint8))


# ---------------------------------------------------------------------------
# 7. The film
# ---------------------------------------------------------------------------
FILM_W, FILM_H, ART = 1920, 1080, 1080
TEXT_X, TEXT_W, TEXT_TOP = 1150, 700, 250
DURATION = 68.0
TOP = dict(elev=90.0, azim=180.0, dist=5.6, fov=34.0)
SIDE = dict(elev=19.0, azim=203.0, dist=6.5, fov=34.0)


def lerp(a, b, t):
    return a + (b - a) * t


def cam_mix(A, B, t):
    return {k: lerp(A[k], B[k], t) for k in A}


def film_state(d, t):
    """The view, the tower's state and the words at time t (seconds)."""
    drawn = d["drawn"]
    left = d["left"]
    b = left[0]
    st = {"rays": [], "quads": [], "left": left}
    texts = d["texts"]["filled"]
    # chapter 1: K_36 seen from above, the sums appearing one by one
    camp = dict(TOP)
    st["explode"] = 0.0
    st["reveal"] = (t - 0.8) / 5.0 * N if t < 5.8 else N + 1
    fl, mi = {}, {}
    for s in range(N):
        ts = 0.8 + 5.0 * s / N
        if t >= ts:
            f = float(np.exp(-(t - ts) / 0.35))
            fl[s] = 2.2 * f
            mi[s] = 0.55 * f
    st["flash"], st["mirrors"] = fl, mi
    text, talpha = 0, ramp(t, 0.2, 0.9) * (1 - ramp(t, 6.4, 6.9))
    # chapter 2: lifted by colour
    if t >= 7.0:
        q = ramp(t, 7.3, 12.8)
        camp = cam_mix(TOP, SIDE, q)
        st["explode"] = ramp(t, 8.0, 13.0)
        st["mirrors"] = {}
        text, talpha = 1, ramp(t, 7.2, 7.9) * (1 - ramp(t, 13.4, 13.9))
    # chapter 3: w
    if t >= 14.0:
        camp = dict(SIDE)
        st["apex"] = ramp(t, 14.3, 15.3)
        text, talpha = 2, ramp(t, 14.2, 14.9) * (1 - ramp(t, 17.4, 17.9))
    # chapter 4: four to a colour
    if t >= 18.0:
        camp = dict(SIDE)
        camp["azim"] = SIDE["azim"] + 20 * ramp(t, 18.0, 47.0)
        count = 0
        dim = [1.0] * K
        for j in range(K):
            t0 = 18.6 + 2.2 * j
            p = ramp(t, t0, t0 + 0.7)
            for x in drawn[j]:
                st["rays"].append((x, j, p, 1.0))
            st["quads"].append((j, drawn[j], 0.75 * ramp(t, t0 + 0.7, t0 + 1.1)))
            if t >= t0 + 0.7:
                count += CAP
            if t0 - 0.2 <= t < t0 + 2.0:
                dim = [0.55] * K
                dim[j] = 1.0
        if t < 31.6:
            st["dim"] = dim
        text = 3 + count // CAP
        talpha = ramp(t, 18.2, 18.9) * (1 - ramp(t, 31.4, 31.9))
    # chapter 5: twelve left
    if t >= 32.0:
        st["posts"] = ramp(t, 32.3, 33.3)
        text, talpha = 10, ramp(t, 32.2, 32.9) * (1 - ramp(t, 36.4, 36.9))
    # chapter 6: one left vertex, each colour
    if t >= 37.0:
        blk = d["blocks"][0]["cycles"]
        for j in range(K):
            t0 = 37.4 + 1.55 * j
            on = ramp(t, t0, t0 + 0.35) * (1 - ramp(t, t0 + 1.3, t0 + 1.55))
            if on > 0:
                a, z = blk[j][0]
                st["ghosts"] = [(b, j, ramp(t, t0, t0 + 0.4), on)]
                st["cycles"] = [(j, a, z, b, ramp(t, t0 + 0.35, t0 + 0.6) * on)]
                st["lit"] = [(a, j, on), (z, j, on), (b, j, on)]
                st["dim"] = [1.0 - 0.7 * on] * K
                st["dim"][j] = 1.0
                st["rays"] = [(x, jr, p, (1.0 - 0.6 * on) if jr != j else (1.0 + 0.6 * on * (x == a)))
                              for x, jr, p, _ in st["rays"]]
                st["quads"] = [(jq, q_, k_ * ((1.0 - 0.7 * on) if jq != j else 1.0)) for jq, q_, k_ in st["quads"]]
        jj = min(K - 1, max(0, int((t - 37.4) // 1.55)))
        text, talpha = 11 + jj, ramp(t, 37.2, 37.9) * (1 - ramp(t, 46.4, 46.9))
    # chapter 7: down the axis
    if t >= 47.0:
        q = ramp(t, 47.2, 51.2)
        side_end = dict(SIDE)
        side_end["azim"] = SIDE["azim"] + 20
        camp = cam_mix(side_end, TOP, q)
        st["explode"] = 1 - ramp(t, 47.6, 51.0)
        fade = 1 - ramp(t, 48.0, 51.0)
        st["chord_k"] = 0.085 * fade
        st["rim_k"] = 0.09 * fade
        st["posts"] = fade
        st["dots"] = fade
        st["quads"] = [(j, q_, 0.75 * fade) for j, q_, _ in st["quads"]]
        text, talpha = 17, ramp(t, 47.2, 47.9) * (1 - ramp(t, 51.4, 51.9))
    # chapter 8: the census, as stars and then unrolled
    if t >= 52.0:
        text, talpha = 18, ramp(t, 52.4, 53.1) * (1 - ramp(t, 59.9, 60.5))
    if t >= 60.5:
        text, talpha = 19, ramp(t, 60.8, 61.5) * (1 - ramp(t, 67.0, 67.7))
    return camp, st, text, talpha, texts


def census_view_at(d, t, cam_top):
    """From the record's glyph at the size of the disc seen from above, out to the whole census."""
    pos, rows = census_layout(d)
    art = cam_top.w
    r_disc = cam_top.s / cam_top.dist          # pixels per unit of radius, at the disc
    s0 = r_disc / GLYPH_R
    c0 = pos[0] + 0.5
    s1 = art / (COLUMNS + 1.0)
    c1 = np.array([COLUMNS / 2.0, rows / 2.0])
    C = np.array([art / 2.0, cam_top.h / 2.0])
    q = ramp(t, 52.6, 57.0)
    sc = s0 * (s1 / s0) ** q
    f = (c0 * s0 - c1 * s1) / (s0 - s1)
    F = (f - c0) * s0 + C
    return (f[0], f[1], sc, F[0], F[1])


def text_block(text, font, size, colour, width):
    """Text as an (h, w) array of coverage in [0, 1], drawn by ImageMagick, wrapped to width."""
    p = subprocess.run(["magick", "-background", "black", "-fill", "white", "-font", font, "-pointsize",
                        str(size), "-interline-spacing", str(round(size * 0.32)), "-size", "%dx" % width,
                        "caption:@-", "-depth", "8", "-colorspace", "gray", "pgm:-"],
                       input=text.encode("utf-8"), capture_output=True)
    need(p.returncode == 0 and p.stdout[:2] == b"P5", "ImageMagick could not draw the text")
    head = p.stdout.split(b"\n", 3)
    w, h = (int(v) for v in head[1].split())
    need(int(head[2]) == 255, "text depth")
    a = np.frombuffer(head[3][:w * h], np.uint8).reshape(h, w)
    return a.astype(np.float32) / 255.0, colour


class Words:
    def __init__(self, scale):
        self.cache = {}
        self.scale = scale
        self.font = os.environ.get("K37_FONT", "/System/Library/Fonts/Supplemental/Arial Unicode.ttf")
        self.title_font = os.environ.get("K37_FONT_TITLE", self.font)
        need(os.path.exists(self.font) and os.path.exists(self.title_font), "font file missing")

    def barcode(self, d, art, H):
        """The census still drawn at a quarter of its size (cells of 1.5 pixels), centred in the art."""
        key = ("barcode", art, H)
        if key not in self.cache:
            f = 4 if art >= 1000 else 8
            big = draw_barcode(d)
            h, w, _ = big.shape
            small = big[:h - h % f, :w - w % f].reshape(h // f, f, w // f, f, 3).mean(axis=(1, 3))
            out = np.zeros((H, art, 3), np.float32)
            sh, sw = min(small.shape[0], H), min(small.shape[1], art)
            y0, x0 = (H - sh) // 2, (art - sw) // 2
            out[y0:y0 + sh, x0:x0 + sw] = encode(1.5 * small[:sh, :sw]).astype(np.float32)
            self.cache[key] = out
        return self.cache[key]

    def panel(self, title, body):
        key = (title, body)
        if key not in self.cache:
            s = self.scale
            w = int(TEXT_W * s)
            t = text_block(title, self.title_font, int(round(50 * s)), (1.0, 1.0, 1.0), w)
            b = text_block(body, self.font, int(round(31 * s)), (0.84, 0.86, 0.91), w)
            gap = int(round(26 * s))
            h = t[0].shape[0] + gap + b[0].shape[0]
            out = np.zeros((h, w, 3), np.float32)
            out[:t[0].shape[0], :t[0].shape[1]] = t[0][:, :, None] * np.array(t[1], np.float32)
            y = t[0].shape[0] + gap
            out[y:y + b[0].shape[0], :b[0].shape[1]] = b[0][:, :, None] * np.array(b[1], np.float32)
            self.cache[key] = out
        return self.cache[key]


def film_frame(d, t, words, s):
    """One frame, (H, W, 3) uint8, at scale s of 1920 x 1080."""
    W, H, art = int(FILM_W * s), int(FILM_H * s), int(ART * s)
    px = art / 1080.0
    camp, st, text, talpha, texts = film_state(d, t)
    frame = np.zeros((H, W, 3), np.float32)
    if t < 52.6:
        cam = Camera(camp["elev"], camp["azim"], camp["dist"], camp["fov"], art, H)
        L = Light(art, H)
        draw_tower(d, st, cam, L, px)
        img = develop(L, px) * (1.0 - ramp(t, 52.0, 52.6))
    else:
        img = np.zeros((3, H, art), np.float32)
    if t >= 52.0:
        cam_top = Camera(TOP["elev"], TOP["azim"], TOP["dist"], TOP["fov"], art, H)
        view = census_view_at(d, t, cam_top)
        L2 = Light(art, H)
        draw_census(d, L2, px, view, art, H)
        c = develop_census(L2, px)
        img = img + c * ramp(t, 52.0, 52.6)
    frame[:, :art] = tone(img).astype(np.float32)
    kb = ramp(t, 57.0, 58.0)
    if kb > 0:
        bar = words.barcode(d, art, H)
        frame[:, :art] = frame[:, :art] * (1 - kb) + bar * kb
    frame[:, :art] *= 1 - ramp(t, 67.2, 68.0)
    if talpha > 0:
        title, body = texts[text]
        p = words.panel(title, body)
        x0, y0 = int(TEXT_X * s), int(TEXT_TOP * s)
        h = min(p.shape[0], H - y0)
        frame[y0:y0 + h, x0:x0 + p.shape[1]] += p[:h] * 255.0 * talpha
    return np.ascontiguousarray(np.clip(frame + 0.5, 0, 255).astype(np.uint8))


def write_film(d, path, s, fps):
    W, H = int(FILM_W * s), int(FILM_H * s)
    frames = int(round(DURATION * fps))
    words = Words(s)
    cmd = ["ffmpeg", "-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", "%dx%d" % (W, H),
           "-r", str(fps), "-i", "-", "-c:v", "libx264", "-preset", "slow", "-crf", "18", "-pix_fmt", "yuv420p",
           "-threads", "4", "-flags", "+bitexact", "-fflags", "+bitexact",
           "-map_metadata", "-1", "-movflags", "+faststart", "-an", path]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    t0 = time.time()
    try:
        for i in range(frames):
            proc.stdin.write(film_frame(d, (i + 0.5) / fps, words, s).tobytes())
            if i % (fps * 5) == 0:
                log("  film %5.1f s of %d, %.0f s" % (i / fps, DURATION, time.time() - t0), keep=False)
    finally:
        proc.stdin.close()
        code = proc.wait()
    need(code == 0, "ffmpeg failed")
    return frames


# ---------------------------------------------------------------------------
def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser()
    ap.add_argument("--record", required=True)
    ap.add_argument("--out", default=os.path.join(here, "pieces"))
    ap.add_argument("--data", default=os.path.join(here, "data"))
    ap.add_argument("--no-film", action="store_true")
    ap.add_argument("--preview", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    try:
        os.makedirs(args.out, exist_ok=True)
        os.makedirs(args.data, exist_ok=True)
        log("k37.py: Four to a colour, from version 1.2 of the record R_6(C_4) >= 37")
        d = compute(args.record)
        written = []
        p = os.path.join(args.data, "k37_data.json")
        write_json(p, d)
        written.append(p)
        hero = 900 if args.preview else 3600
        p = os.path.join(args.out, "k37.png")
        with open(p, "wb") as h:
            h.write(png_bytes(draw_hero(d, hero)))
        written.append(p)
        log("still: %d x %d; %.0f s" % (hero, hero, time.time() - t0), keep=False)
        cell = 2 if args.preview else BAR_CELL
        p = os.path.join(args.out, "k37_census.png")
        with open(p, "wb") as h:
            h.write(png_bytes(encode(draw_barcode(d, cell, BAR_GAP * cell // BAR_CELL, BAR_MARGIN * cell // BAR_CELL))))
        written.append(p)
        log("census: %d x %d; %.0f s" % (barcode_size(cell, BAR_GAP * cell // BAR_CELL,
                                                     BAR_MARGIN * cell // BAR_CELL) + (time.time() - t0,)), keep=False)
        if not args.no_film:
            p = os.path.join(args.out, "k37.mp4")
            s, fps = (0.5, 12) if args.preview else (1.0, 30)
            n = write_film(d, p, s, fps)
            written.append(p)
            log("film: %d frames; %.0f s" % (n, time.time() - t0), keep=False)
        for p in written:
            log("wrote %-16s sha256 %s" % (os.path.basename(p), sha_file(p)))
        log("PASS%s" % (" (preview)" if args.preview else ""))
        with open(os.path.join(args.out, "k37.txt"), "w") as h:
            h.write("\n".join(LOG) + "\n")
        return 0
    except Fail as e:
        log("FAIL: %s" % e)
        return 1


if __name__ == "__main__":
    sys.exit(main())
