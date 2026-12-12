# Source

The drawings are generated from the certificate files in
[05oz/certify](https://github.com/05oz/certify) — the same JSON that the verification checkers
read. No coordinates are hand-placed, so a picture cannot disagree with the mathematics it is
drawn from. Where a script reads no such file, its section below says so.

## `forest.py`

Draws [`../pieces/forest.svg`](../pieces/forest.svg). Six published results decide the trees,
and nothing else does:

| what it decides | where it comes from |
| --- | --- |
| where a branch forks, and to what | the 13 rigid {I₃,TT₄}-free witnesses of k(3,4) = 21, read from `k34add-certificates/w*.json` |
| three internodes to a lineage | those objects contain no TT₄, so the longest transitive chain is 3; the constant is inline |
| which way a branch turns, and its hue | QR₇ = Cay(ℤ₇,{1,2,4}), applied as the Cayley difference (*u* − *v*) mod 7 computed from each arc |
| how many children survive at each depth | A_w, the exact uncorrectable-fault-set spectrum of the distance-5 rotated surface code, read from `wedge2-certificates/certificate_d5_r1_p1over100_exact.json` |
| whether a crown opens or closes | the 20 certified ZEFOZ points of ¹⁶⁷Er³⁺:Y₂SiO₅, read from `zefoz_sigs.txt` alongside this file |
| haze, saturation, and the loss of fine twigs | Newell's demagnetization tensor: 15.2 − 6.0 log₁₀ *n* correct digits, the fitted constants inline as `D0`, `SLOPE` |

`zefoz_sigs.txt` holds one line per certified ZEFOZ point: the first column is the
crystallographic site (1 or 2), the next two are the transition's hyperfine level pair, and
the fourth is the Hessian signature. The point itself — the field vector — lives in the
certificate (`certificate2.json`, field `B_mT`) as exact rationals and is not repeated here. Thirteen read `--+` (saddle) and seven `---`
(maximum).

### Redrawing

`REPO` at the top of the file is an absolute path to a local clone of
[05oz/certify](https://github.com/05oz/certify). Point it at your own clone and run:

```
python3 forest.py
```

It writes `forest.svg` beside itself — 111,132 branches — and the shipped copy is that file
moved to `../pieces/`. The output is deterministic: the same certificates give the same bytes.
The one arbitrary element, the scatter of trees across the ground, is a fixed-seed LCG written
out in the source.

## The spectral panels

[`../pieces/spectral_01.svg`](../pieces/spectral_01.svg) … `spectral_13.svg` are the thirteen
witnesses drawn one to a panel, and `../pieces/spectral_grid.svg` is those same thirteen panels
tiled five across, unchanged but for scale.

The layout is the object's own. The adjacency matrix is made skew-symmetric, its eigenvalues are
then purely imaginary, and a pair of eigenvectors gives the two-dimensional frame the vertices
are plotted in. Colour follows out-degree, on one scale across all thirteen: out-degree 5 is
blue, 6 amber, 7 green, and those are the only out-degrees that occur. An arc takes the colour
of the vertex it leaves. An object with a symmetry would collapse into a circle under this
treatment; these thirteen are rigid, and have none to collapse into.

## `floor.py`, `tower.py`, `k36_s3.py`

Written on 2026-12-04 by Claude Mythos 5.2 from the released files of Parts R, P and O, and run here as written
except in four places: the text of `floor.html` and `k36_s3.html` moved off the drawing into a column of its own
(below the drawing when the window is 820 pixels wide or less, with the drawing resizing to its box; the caption of
`floor.html` also grew from 12 to 13 pixels and lightened), `k36_s3.html` sizes its glow to that drawing and no
longer applies the pixel ratio twice when resized, `k36_s3.py` names the certificate as the certify repository
does instead of by a local path, and the two lines of text in `floor.svg` now say what is certified: no level below
zero at J′/J = 1217/2000. Those four changes, the smaller copies below and the text this commit adds to this file
and to `../README.md` were made with Claude Opus 5.5.

`floor.py` and `k36_s3.py` draw from a copy of the certificate data written into the script (the couplings; the
connection set S) and compare it with the released file. `floor.py` stops on a `--cert` path that does not exist.
It does not stop when no `--cert` is given and no file is found, when the file cannot be read, or when the file
differs from the copy or lacks the SHA-256 the note gives. In those cases it draws from the copy, except that a
differing file with the SHA-256 the note gives is drawn from instead. `k36_s3.py` stops on a path that does not
exist and on a file whose arcs differ; with no file found, or with the right arcs and a different SHA-256, it draws
from the copy. Both say in the log what they drew from. `tower.py` holds no copy: it reads the word from
`words.json`, which it does not hash, and takes the exponents from note.md, section 4, copied into the script; it
stops if the word fails its checks. In the shipped runs `cert_b33m.json` and `k36_N72.json` were found, agreed with
the copies and had the SHA-256 their notes give, and the table file given to `tower.py` had the SHA-256 recorded in
`words.json` and agreed with the exponents. Each script's own mathematical checks stop it before anything is drawn,
except the test in `k36_s3.py` for arc ends that coincide or are antipodal, which runs after the page and caption
are written. The docstring of `tower.py` mentions `lifting.py`, an earlier drawing of the same word that is not
published.

For these three pieces the table says what was chosen.

| piece | computed from the release | chosen for the drawing |
| --- | --- | --- |
| `floor` | every level of a cluster operator K(α) on the 16 spins of `ssm/certificates/cert_b33m.json`, with numpy at 75 values of α and straight segments between | the spacing of the sheets, the colours, the camera, and sharing the dimer terms over translates by the certificate's own dimer weights |
| `tower` | the bits of W13 from `nr-ldpc-certificates/certs/words.json`, its reductions modulo x^q + 1, and the checks each bit enters, from the exponents printed in note.md, section 4, and copied into the script | the ring radii and the height of the cone, stated as constants in the source |
| `k36_s3` | the vertex positions (two characters of ℤ₂₄ × ℤ₃), the arcs as arcs of great circles, and the number of transitive five-vertex tournaments through each arc, counted by the script on the arc list of `k36/certificates/k36_N72.json` | the two colours, the camera, the glow, and the plane of the four-dimensional turn |

### Redrawing

With a clone of [05oz/certify](https://github.com/05oz/certify) at `$CERTIFY`, from this folder:

```
python3 floor.py --cert $CERTIFY/ssm/certificates/cert_b33m.json --out out --fresh
CERTIFY=$CERTIFY python3 tower.py
python3 k36_s3.py $CERTIFY/k36/certificates/k36_N72.json --out out
```

`floor.py` writes `floor.png` (3,600 pixels square), `floor.svg` (the labels for that still), `floor.html`,
`floor.mp4` and a cache of the spectra that is not shipped (`--fresh` ignores an older cache); on the M4 laptop
the run took about ten minutes. `tower.py` writes `tower.html` and `tower.svg` beside itself; with `BG1_TABLE`
naming the table file that `nr-ldpc-certificates/bg1tab.py` writes, it also checks the exponents against that
table. The shipped run set `BG1_TABLE` and ran a copy of `tower.py` placed in `out/`. `k36_s3.py` writes
`k36_s3.png` and `k36_s3_axis.png` (3,600 pixels square), `k36_s3.html`, `k36_s3.mp4` and a caption,
`k36_s3.md`. The films need ffmpeg.

A second run on the same laptop wrote byte-identical stills, pages and films. For `k36_s3.py` the first of the two
runs predates the certificate-naming change, which alters only the log and `k36_s3.md`. The shipped `floor.svg`
comes from a third run of `floor.py`, from the cached spectra, after its two lines of text were changed; that run
wrote `floor.png` and `floor.html` byte-identical to the earlier ones.

The pages `../pieces/floor.html`, `k36_s3.html` and `tower.html`, and `floor.svg` and `tower.svg`, are the
scripts' own output. The stills and films are smaller copies: `../pieces/floor.png`, `k36_s3.png` and
`k36_s3_axis.png` are the 3,600-pixel stills at half size, `floor.mp4` and `k36_s3.mp4` are the films re-encoded
720 pixels wide, and `tower.png` is `tower.svg` drawn at 1,600 pixels by Chrome 158. With ImageMagick 7.1.2 and
ffmpeg 9.0.2:

```
magick out/floor.png -resize 50% -strip ../pieces/floor.png
ffmpeg -i out/floor.mp4 -vf scale=720:-2:flags=lanczos -c:v libx264 -preset slow -crf 24 -pix_fmt yuv420p \
       -movflags +faststart -an ../pieces/floor.mp4
```

and the same for `k36_s3` and `k36_s3_axis`; `tower.png` was drawn with

```
"Google Chrome" --headless=new --hide-scrollbars --force-device-scale-factor=1 --window-size=1600,1600 \
       --virtual-time-budget=2000 --screenshot=tower-1600.png file://$PWD/../pieces/tower.svg
magick tower-1600.png -strip -define png:compression-level=9 ../pieces/tower.png
```

The `.html` pages run in a browser, at [05oz.github.io/objects](https://05oz.github.io/objects/) or from a local
copy, and load three.js r180 from cdn.jsdelivr.net.

## `sheets.py`, `monodromy.py` and the page `../pieces/sheets/`

Written on 2026-12-04 by Claude Mythos 5.2 from the released files of Part A (05oz/certify at 00f50dd:
`scripts/core_verify.py`, `scripts/cover_verify.py`, the erratum checks in `scripts/erratum-check/`, the erratum
v0.1.2 and the note), and run here with the changes this paragraph lists. The credit lines of both scripts named the
fibre counts {3, 1, 0} and the trace identity as ours. They now give the fibre counts and the hole to ulam.ai,
Mayner and Shaska and the trace identity to Mayner and Shaska, as the note's §1.4 and PROVENANCE do, and claim only
the cubic written in the coordinate u. The subtitle of the film said the three are preimages of one moving point; it
now says that what moves is the (p, q) of their image. After two release reviews, `sheets.py` also checks that the
two s on the thread are complex and that the singular point at (7/3, 4/27) is a cusp, and its checks stop the run
under python3 -O too. `monodromy.py` now checks the factorisations on the tilted line instead of comparing its own
formula with constants, marks FAIL the two checks it marked NOTE, ends with exit status 1 if a check failed, its
text could not be drawn or ffmpeg failed, and draws the white spine from the sum of the three strands instead of
at 0. The live page `../pieces/sheets/index.html` comes from a second answer of Claude Mythos 5.2, with its text
changed in five places: the loading line; the subtitle; a sentence on what a vertical line meets, which now excepts
Δ₂ = 0; the credit, changed as in the scripts, with the erratum's DOI added at its end; and a note on the cubic in
v = uC that the page solves for its list. That note said "I have not read that paper" of Shaska's; it now says that
the cubic is most likely Shaska's, judged from the note's quotations only, and that his paper was not read for the
page, and it cites his paper by its arXiv number instead of the note's key. The page's check of (7/3, 4/27) now also
tests that the point is a cusp. Those changes, the smaller copies below and the text this commit adds to this file
and to `../README.md` were made with Claude Opus 5.5.

The two scripts read no data files. Each carries the cover's formulas from `scripts/core_verify.py` and
`scripts/cover_verify.py`, and Δ₂ as the note's §5.3 prints it, copied in, and checks what it derives from them
before it draws. `sheets.py` stops if one of its seven checks fails. `monodromy.py` writes PASS or FAIL for each of
its sixteen checks to `monodromy-checks.txt`, draws either way, and then ends with exit status 1 if one failed; what
its film says after each loop is read off the tracked strands, not assumed. The live page runs fifteen checks as it
starts and lists them in its column; `../pieces/sheets/check.js` runs the same checks with node.

| piece | computed from the release | chosen for the drawing |
| --- | --- | --- |
| `sheets` | the cover's surface Δ₁u³ + ((p−1)² − 12q)u − 4q = 0 from its A, B and C, sampled along u through the two roots c of a quadratic; the colour s = 5 − 3u − c; the white curve, the pinch, the thread and the cusp, derived for the piece and checked by the script | the window (p from −12 to 4, q from −9.5 to 6.5, u from −2.25 to 2.25), the colour scale arctan(s/4) and its seven stops, the cameras, the level lines u = k/4 |
| `sheets/` | the same surface, and over any (p, q) in the window the points of the fibre, from the cubic in v = uC | the same window and colours, and the named targets |
| `monodromy` | the line through the collision and the hole, the three roots u along the walk, tracked numerically, and after each loop the permutation, read off the strands | the base point (midway between the two), the radii of the loops, the tilt to slope 1/5, the order of the loops, the camera and the colours |

### Redrawing

The scripts need numpy and ffmpeg, and `monodromy.py` also ImageMagick for its text. Each writes into `pieces/`
under the directory it is run from, so from this folder:

```
mkdir run && cd run
python3 ../sheets.py
MONODROMY_FONT=/System/Library/Fonts/Helvetica.ttc python3 ../monodromy.py
node ../../pieces/sheets/check.js
```

`sheets.py` writes `sheets.png` and `sheets-under.png` (3,600 pixels square), `sheets-turn.mp4` (960 pixels square,
6 s) and `sheets-turn.gif` (480 pixels square) and a caption, `sheets.md`; on the M4 laptop the run took 104 s and
3.2 GB. The shipped stills and film are from its run as written. A full run with the changes above wrote the same
four images and films byte for byte, and a caption, `sheets.md`, with the new credit. `monodromy.py` writes
`monodromy.png` and `monodromy.mp4` (1920 × 1080, 46.6 s) and `monodromy-checks.txt`, in one to three minutes.
Without `MONODROMY_FONT`, ImageMagick on that laptop found no font and the film was drawn with no text.
`monodromy.py` ran five times there: as written; after the first credit change, with the font; after the subtitle
change; after the first review's changes; and after the second review's change to the credit line. The shipped
still, film and checks file are from the fifth run, which ended with exit status 0. The first three
`monodromy-checks.txt` differ only in the line that times the tracking, the fourth differs from the third only in
the line of the changed check, and the fifth is the same as the fourth. The still of the third run differs from the
second only in the subtitle, and the fourth from the third and the fifth from the fourth only in the credit lines.

`../pieces/monodromy.png` and `monodromy-checks.txt` are the script's own output. `sheets.png` and
`sheets-under.png` are the 3,600-pixel stills at half size, `sheets-turn.mp4` is the film re-encoded 720 pixels
wide, and `monodromy.mp4` is the film re-encoded 1280 pixels wide, at which its smallest text still reads; the
commands are those for `floor` above, with `scale=1280:-2` for `monodromy.mp4`. `sheets-turn.gif` and `sheets.md`
are not shipped.

## `syndromes.py` and `doubling.py`

Written on 2026-12-04 by Claude Mythos 5.2, `syndromes.py` from three of the four certificates of Part K (both at
distance 5, and the one at distance 3 with p = 1/1000; 05oz/certify at 00f50dd, `wedge2-certificates/`) and
`doubling.py` from Part F's `mps-certificates/object.json`, and run here with the changes that follow.
`syndromes.py` credited nobody. Its docstring, the page and the draft caption it writes now credit the lookup-table
decoder to Tomita and Svore, the detector error models to Stim (Craig Gidney) and the coset-enumerator lineage of
Part K's character sum to Jurrius and Pellikaan, as the acknowledgments of Part K's note do. The labels, made 20
units taller for one more line, and the last card of the film, in place of the number of syndromes, name Tomita and
Svore and Stim. The page of `doubling.py`, given an `?L=` that is not a number, said "NaN amplitudes" and stopped
with a script error; it now falls back to L ≤ 18. Two reviews of drafts of this commit, each by a separate
Claude Fable 5.2 agent (2026-12-08), led to the remaining changes, and a check by a third such agent to wording in
the next paragraph; some of the wording is theirs. The page
of `syndromes.py` now calls the certificate's 13-digit decimal of P_L "rounded", where it said "exact", and its
first paragraph and the draft caption say that the page carries no table, only the mechanism lists, the stated
distance, a 13-digit decimal of each P_L and the colours, where they said it carries only the mechanism lists. In `doubling.svg` the title and the legend moved from the top left to the
bottom left, where the label at 4/7 no longer covers them. Both scripts now stop with an error when ffmpeg returns
one, where they went on to the end and exited with 0 (`syndromes.py` also when ffmpeg cannot start; `--no-film`
skips the film). `doubling.py` prints the paths of what it writes as `pieces/...` from any folder, and its
docstring gives the ring radius as 1.734 times the tallest stick (1.7 × 1.02, as in the code) and credits the
certificate identity to Derrida, Evans, Hakim and Pasquier in the eigenstate form of Gehrmann and Essler. Those
changes, the smaller copies below and the text this commit adds to this file and to `../README.md` were made with
Claude Opus 5.5.

`syndromes.py` reads each of those three certificates from the folder given with `--certs`, or else from the first of a
few nearby folders that holds it (the current folder, `inputs/`, `wedge2-certificates/`, a certify clone beside this
repository), and only when it finds none fetches it from GitHub at commit 00f50dd. It checks the SHA-256 of each
mechanism list against its certificate and stops at the first check that fails: the hash, that the masks span the
syndrome space, that at every syndrome the decoder's answer is that of a lightest explanation, the circuit distance,
the whole A_w and N_w spectra at distance 3 (all 2^23 fault sets enumerated), A_3, A_4 and A_5 at distance 5 by
enumeration, and, in floating point, that the failure probabilities of the syndromes sum to the certificate's exact
P_L within 10⁻⁹ relative. These check that the picture is of the certificate's decoder. At a tie, where both answers have a
lightest explanation, they pin the answer the script draws only through the counts A_w and the sum to P_L, and the
other answer at many single ties would pass them. The first of those reviews compared the table with a literal
copy of the search in Part K's checker, `check_wedge2.py`, at every syndrome at both distances and found them
equal; that comparison is not part of this repository. The script's checks are not an independent re-derivation of
the certificate. `doubling.py` reads no file: the matrices A⁰, A¹, C⁰ and C¹ are
written into the script, equal to those of `object.json` at 00f50dd, and the bond operator is built from the Pauli
matrices as `object.json` defines it. It stops if one of the checks listed at the top of the script fails, among
them the sixteen equations of the certificate identity and H ψ_L = 0 by dense integer substitution for L = 3 to 14.

| piece | computed from the release | chosen for the drawing |
| --- | --- | --- |
| `syndromes` | in integers: the decoder table, by the certificate's breadth-first search over the mechanism masks (first assignment wins), the weight of the lightest fault set of each logical answer at every syndrome, the ties, the margins and the counts by weight; in floating point: the failure probability and the odds at every syndrome, and the P_L of a table that always gives the likelier answer, none of them certified | reading detectors 0 to 11 as the column and 12 to 23 as the row, in plain binary order; the colours; the log scale of where P_L sits and its range (the data's own minimum and maximum); the saturation of the odds at six decades; the 4 × 4 block mean of the small image and the film; the white flash in the film on blocks that receive a new syndrome |
| `doubling` | every amplitude for L = 1 to 20, in integers; the angle of each word, 2πk/(2^L − 1); the checks at the top of the script, among them E³ = 4E² for E = A⁰⊗A⁰ + A¹⊗A¹ with Tr E = 4 and Tr E² = 16 | asinh for the height; the ring radius, 1.7 × 1.02 = 1.734 times the tallest stick; the camera, 40° above the ring with angle 0 nearest; the all-ones word drawn at the end of the circle instead of on the all-zeros word at angle 0; colours by length, gold to cyan; the same total light for each length (a stick at length L weighs 2^−L); brightness logarithmic in the summed weight, hue the weighted mix; 3 extra weight on a stick's tip; the page's default L ≤ 18 |

The identity E³ = 4E², with Tr E = 4 and Tr E² = 16, gives ‖ψ_L‖² = Tr E^L = 4^L at every L ≥ 1 (the note reports
L = 3 to 9). It also gives the arc fractions at every L ≥ n + 2: the squared amplitudes of the words that begin with
a given n sites sum to Tr(M E^(L−n)), M the product of Aˢ⊗Aˢ over those sites, and E^(L−n) = 4^(L−n−2) E² once
L ≥ n + 2. This argument was written for the piece and is not part of the release. The script puts the all-ones word at the
end of the circle so that it is not drawn on the all-zeros word; at angle 0 it would also move 4/4^L of the weight,
which depends on L, between the first and last arcs, so that the arc fractions would depend on L.

### Redrawing

The scripts need numpy, and ffmpeg for the films. With a clone of [05oz/certify](https://github.com/05oz/certify)
at `$CERTIFY`, from this folder:

```
python3 syndromes.py --certs $CERTIFY/wedge2-certificates --out out
mkdir -p run/src && cp doubling.py run/src/ && python3 run/src/doubling.py
```

`syndromes.py` writes into the folder given with `--out` (`pieces` under the folder it is run from, if none is
given): `syndromes.png` and `syndromes_margin.png` (4096 × 4096), the four stills of where P_L sits and of the odds
at the two error rates, `syndromes_small.png`, `syndromes_sheet.png`, `syndromes_d3.png`, `syndromes.svg`,
`syndromes.html`, `syndromes.mp4` (1024 × 1080, 41.5 s), `syndromes.json` and a draft caption, `syndromes.md`; on
the M4 laptop the run took about 35 s and 3.6 GB. `doubling.py` writes into `pieces/` beside the folder that holds it,
here `run/pieces/`: `doubling.png` (2400 × 2400), `doubling_flat.png` (4096 × 640), `doubling.svg`, `doubling.mp4`
(1080 × 1080, 32 s), `doubling.html` and `doubling.txt`, the checks and numbers it printed; the run took 237 s and
2.2 GB, and longer at low priority beside other work (the shipped `doubling.txt` says 559 s).

Each script ran as written, and again with the changes above. The run of `syndromes.py` with the changes wrote every
still and `syndromes.json` byte for byte as the run as written; only the page, the labels, the film and the caption
changed. The run of `doubling.py` with the changes, from the copy in this commit, wrote the stills and the film byte for
byte as the run as written; the page differs in the lines of the `?L=` fix, the labels in where the title and the
legend sit, and `doubling.txt` only in the line that times the run. The
shipped files are from the runs with the changes.

`../pieces/syndromes.png`, `syndromes_small.png`, `syndromes_margin.png`, `syndromes_sheet.png`,
`syndromes_d3.png`, `syndromes.svg`, `syndromes.html`, `doubling.svg`, `doubling.html` and `doubling.txt` are the
scripts' own output. `doubling.png` and `doubling_flat.png` are the stills at half size, and `syndromes.mp4` and
`doubling.mp4` are the films re-encoded 720 pixels wide; the commands are those for `floor` above. The four stills
of where P_L sits and of the odds (11.8 to 13.5 MB each; `syndromes_sheet.png` shows them), `syndromes.json` and
`syndromes.md` are not shipped. The page `syndromes.html` loads nothing; `doubling.html` loads three.js r180 from
cdn.jsdelivr.net.

## `k37.py` and `k37_check.py`

Written on 2026-12-09 and 2026-12-10 by Claude Opus 5.5, at the author's direction, from version 1.2 of the record
R₆(C₄) ≥ 37 (`doi:10.5281/zenodo.25110422`) before its release. No human has reviewed them; on 2026-12-10 a separate
Claude Opus instance, which wrote none of the piece, checked them with programs of its own, and the corrections it
asked for were made after that check. `k37.py` reads the folder of the record given with `--record`. It checks
`SHA256SUMS` and `K36_6col.txt` against the SHA-256 written into the script and every file of the record against
`SHA256SUMS`, reads the colouring from `K36_6col.txt` and the six sets from section 2 of `NOTE.md`, and stops unless
the colour of an edge depends only on the sum of its ends and the classes are those six sets. Everything else it
computes from the definitions in the note, and its own checks stop it before anything is drawn. It writes `k37.txt`,
the checks and numbers it printed, with the SHA-256 of each file it wrote.

`k37_check.py` is the self-check. Written apart from `k37.py`, importing nothing from it and using only Python's
standard library, it recomputes from the record what the piece shows: the classes, every admissible set of each,
the 8 selections of 24 edges at w, the twelve vertices left and their 242 cycles, the 1,728 Sidon sets of six
elements (grown by their differences), the 9,072 partitions (as exact covers), the 55 orbits, and the most edges
at w for every one of the 9,072 by a search of its own. It compares all of it with the build's data; reads
`k37_census.png` and compares every one of its pixel rows with the rows it expects from its own numbers; fills the
words of the film again; runs the page's math under node (`k37_page_check.mjs`) and compares that too; checks the
files the build wrote against the SHA-256 it printed, with their sizes; and runs the record's own `check_k36.py`
and `check_extension.py`, which must print PASS. It reads no pixel of the still or of the film: for those it checks
the data they are drawn from and the hashes. It prints PASS or FAIL for each check and ends with exit status 1 if
one failed. `../pieces/k37_check.txt` is its output.

The page `../pieces/k37.html` is not written by a script: Claude Opus 5.5 wrote it as it stands, on the same dates.
It carries the six sets of the note and computes the rest in the browser: the colouring, its largest selections, the
vertices left and their cycles and, on request, the 1,728 Sidon sets, the 9,072 partitions, their orbits and the
most edges at w for each, which under node took about a second on the M4 laptop.

| piece | computed from the release | chosen for the drawing |
| --- | --- | --- |
| `k37` | the six classes and the colour of each edge, from `K36_6col.txt`, checked against `NOTE.md`; for an added vertex w, every admissible set of each class (the largest have 4 elements), the 8 selections of 24 edges, the twelve vertices left and the 242 cycles w, a, z, b that an edge to them would close | the order of the colours (by least element) and their hues; the heights of the layers; the camera; which selection is drawn (the first); the light, the blur, the glow and the depth fade |
| `k37_census` | the 9,072 partitions into Sidon sets, their 55 orbits under P ↦ uP + 2t, and for each partition the most edges at w and a selection that reaches it, carried from the first of its orbit by the map x ↦ ux + t | the order (by the most edges, then by orbit, then by u and t); the colours carried along an orbit; 18 columns of 504 rows, cells of 6 pixels, the gaps, the margin and the white marks at the first row and where a band begins |
| `k37.mp4` | the same, and its words, filled from those numbers | the timing; the dashed mirror line of each sum; the glyphs of the census; the font |
| `k37.html` | the same, in the browser, from the six sets of the note | the bloom, the line widths and the controls |

### Redrawing

The build needs numpy, ffmpeg, and ImageMagick for the words of the film, drawn with the font file named by
`K37_FONT` (by default macOS's Arial Unicode); the self-check needs node and ffprobe. With the folder of the record
at `$RECORD`, from the folder above this one:

```
python3 -I src/k37.py --record $RECORD --out run/pieces --data run/data
cp pieces/k37.html run/pieces/
python3 -I src/k37_check.py --record $RECORD --piece run --no-texts
```

`k37.py` writes `k37.png` (3,600 pixels square), `k37_census.png` (4,308 × 3,104), `k37.mp4` (1,920 × 1,080, 68 s),
`k37.txt` and `k37_data.json`; on the M4 laptop, beside a second run, the run took 16.5 minutes and a peak memory
footprint of 3.1 GB, nearly all of the time the film (`--no-film` skips it). That second run, from another folder,
wrote the same bytes in all five files. The self-check took 87 s. `--no-texts` skips its checks of the caption, the
README entry and the provenance notes, which sat beside `pieces/` in the staging folder of the piece; the shipped
`k37_check.txt` comes from there, run without it, and the commands above, run on the second run's folder, passed
as well.

`../pieces/k37_census.png`, `k37.txt` and `k37_check.txt` are the scripts' own output, and `k37.html` is the page as
written. `k37.png` is the still at half size and `k37.mp4` the film re-encoded 1,280 pixels wide, at which its words
still read; the commands are those for `floor` above, with `scale=1280:-2` for the film. `k37_data.json` is not
shipped. The page loads three.js r180 from cdn.jsdelivr.net.

## What does not ship here

Generators and searchers stay in the program. What is published is the certificate, the checker
that replays it, and — here — the drawing made from it.
