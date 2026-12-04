# Source

The drawings are generated from the certificate files in
[05oz/certify](https://github.com/05oz/certify) — the same JSON that the verification checkers
read. No coordinates are hand-placed, so a picture cannot disagree with the mathematics it is
drawn from.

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

## What does not ship here

Generators and searchers stay in the program. What is published is the certificate, the checker
that replays it, and — here — the drawing made from it.
