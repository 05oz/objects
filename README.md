# Objects

Pictures of mathematical objects that this program proved exist.

Nothing here is decorative and nothing here is designed. Every piece is an object this program
proved exists, drawn on the structure it already has — the layout computed from the object, not
chosen for it. If a picture looks striking, that is a property of the object, not of the drawing.

The pieces from Parts R, P and O also contain choices (colours, cameras, spacing); `src/README.md` lists what was
computed and what was chosen.

The mathematics is at [github.com/05oz/certify](https://github.com/05oz/certify); the program is
[halfounce.io](https://halfounce.io).

GitHub shows the `.html` pages here as code. GitHub Pages also serves this repository at
[05oz.github.io/objects](https://05oz.github.io/objects/), where the pages run and the films play. Clicking the
still of a piece that has a live page opens it there.

---

## Nothing below zero

[![floor](pieces/floor.png)](https://05oz.github.io/objects/pieces/floor.html)

Every energy level of a cluster operator K built from the 16-spin certificate of Part R (`cert_b33m.json`), 65,536
levels in 12,870 spin multiplets, followed as J′/J runs from 0 to past 1217/2000 and drawn in nine sheets, one for
each total spin; the still shows the sheets from the front, on top of one another. At the wall, J′/J = 1217/2000, K
is the operator that the certificate's two exact checkers prove has no level below zero. Left of the wall none is
below zero either, because K is affine in J′/J and every dimer weight is positive (the script checks the weights in
exact arithmetic); how K runs away from the wall is a choice of this drawing, not of the note. Right of the wall
some levels are below zero, and the certificate proves nothing there. The levels are computed in floating point; the
proof is the certificate.
Live in a browser (loads three.js from cdn.jsdelivr.net):
[05oz.github.io/objects/pieces/floor.html](https://05oz.github.io/objects/pieces/floor.html) · film:
[`floor.mp4`](https://05oz.github.io/objects/pieces/floor.mp4) · labels over the still:
[`floor.svg`](https://05oz.github.io/objects/pieces/floor.svg)

Source: [`src/floor.py`](src/floor.py)

`doi:10.5281/zenodo.24807564`

---

## One codeword at eight sizes

[![tower](pieces/tower.png)](https://05oz.github.io/objects/pieces/tower.html)

The weight-13 codeword W13 of C(E[6],384) from Part P and its reductions modulo x^q + 1 for q = 192, 96, 48, 24,
12, 6 and 3, stacked on one cone and seen down its axis. Each reduction is a codeword of C(E[6],q); the weight
stays 13 down to q = 6 and is 9 at q = 3. The script computes and checks the reductions; they are not part of the
release.
Live in a browser (loads three.js from cdn.jsdelivr.net):
[05oz.github.io/objects/pieces/tower.html](https://05oz.github.io/objects/pieces/tower.html), a slow dive from size
384 toward size 3 and back; the keys 1 to 8 go to each size.

Source: [`src/tower.py`](src/tower.py) · [`pieces/tower.svg`](pieces/tower.svg)

`doi:10.5281/zenodo.24737984`

---

## Every chain stops at five

[![k36_s3](pieces/k36_s3.png)](https://05oz.github.io/objects/pieces/k36_s3.html)

The 72 vertices and 1,800 arcs of G72 = Cay(ℤ₂₄ × ℤ₃, S) from Part O, placed on the 3-sphere by two characters
of the group, the arcs drawn as arcs of great circles and seen by stereographic projection; in the film the sphere
turns once in a coordinate plane of four-dimensional space. An arc is brighter the more transitive tournaments on
five vertices contain it. The script counts 39,744 of those; that there is none on six vertices is what Part O's
checkers verify.
Viewed along the axis of its three-fold symmetry: [`pieces/k36_s3_axis.png`](pieces/k36_s3_axis.png) · film:
[`k36_s3.mp4`](https://05oz.github.io/objects/pieces/k36_s3.mp4) · live in a browser (loads three.js from
cdn.jsdelivr.net): [05oz.github.io/objects/pieces/k36_s3.html](https://05oz.github.io/objects/pieces/k36_s3.html)

Source: [`src/k36_s3.py`](src/k36_s3.py)

`doi:10.5281/zenodo.24550669`

---

## Twelve faults no detector sees

![circuit](pieces/circuit.png)

Source: [`src/circuit.py`](src/circuit.py) · [`pieces/circuit.svg`](pieces/circuit.svg)

`doi:10.5281/zenodo.23792064`

---

## A shape that appears when you have enough of them

![census](pieces/census.png)

Source: [`src/census.py`](src/census.py) · [`pieces/census.svg`](pieces/census.svg)

`doi:10.5281/zenodo.21897011`

---

## A bond-dimension-2 state, cut in half

![entangle](pieces/entangle.png)

Source: [`src/entangle.py`](src/entangle.py) · [`pieces/entangle.svg`](pieces/entangle.svg)

`doi:10.5281/zenodo.21832028`

---

## Twenty fields at which a spin forgets more slowly

![levels](pieces/levels.png)

Source: [`src/levels.py`](src/levels.py) · [`pieces/levels.svg`](pieces/levels.svg)

`doi:10.5281/zenodo.21898996`

---

## The shape of a machine proof

![proof](pieces/proof.png)

Source: [`src/proof.py`](src/proof.py) · [`pieces/proof.svg`](pieces/proof.svg)

`doi:10.5281/zenodo.21816010`

---

## What a decoder sees, and where the code breaks

![failure](pieces/failure.png)

Source: [`src/failure.py`](src/failure.py) · [`pieces/failure.svg`](pieces/failure.svg)

`doi:10.5281/zenodo.21895825`

---

## Five codes, asked what shape they are

![tanner](pieces/tanner.png)

Source: [`src/tanner.py`](src/tanner.py) · [`pieces/tanner.svg`](pieces/tanner.svg)

`doi:10.5281/zenodo.21799780`

---

## Where the arithmetic stops being true

![digits](pieces/digits.png)

Source: [`src/digits.py`](src/digits.py) · [`pieces/digits.svg`](pieces/digits.svg)

`doi:10.5281/zenodo.21922469`

---

## Twenty clock transitions, as the curvature that certifies them

![curvature](pieces/curvature.png)

Source: [`src/curvature.py`](src/curvature.py) · [`pieces/curvature.svg`](pieces/curvature.svg)

`doi:10.5281/zenodo.21898996`

---

## Certified packings

![packings](pieces/packings.png)

Source: [`src/packings.py`](src/packings.py) · [`pieces/packings.svg`](pieces/packings.svg)

`doi:10.5281/zenodo.21897011`

---

## Five permutations that cannot all be regular

![florentine](pieces/florentine.png)

Source: [`src/florentine.py`](src/florentine.py) · [`pieces/florentine.svg`](pieces/florentine.svg)

`doi:10.5281/zenodo.21831896`

---

## The bivariate bicycle family

![family](pieces/family.png)

Source: [`src/family.py`](src/family.py) · [`pieces/family.svg`](pieces/family.svg)

`doi:10.5281/zenodo.21831995`

---

## The gross code on its torus

![gross](pieces/gross-spin.gif)

One lattice step of rotation; the code is quasi-cyclic, so the loop closes on itself.
Still frame: [`pieces/gross.png`](pieces/gross.png)

Source: [`src/gross.py`](src/gross.py) · [`pieces/gross.svg`](pieces/gross.svg)

`doi:10.5281/zenodo.21831995`

---

## Thirteen, in one frame

![thirteen](pieces/thirteen.png)

Source: [`src/thirteen_anim.py`](src/thirteen_anim.py) · [`pieces/thirteen.svg`](pieces/thirteen.svg) (animated)

`doi:10.5281/zenodo.21898266`

---

## Thirteen rigid objects

![spectral](pieces/spectral_grid.png)

Source: [`pieces/spectral_grid.svg`](pieces/spectral_grid.svg) · panels `pieces/spectral_01.svg` … `spectral_13.svg`

`doi:10.5281/zenodo.21898266`

---

## QR₇

![paley](pieces/paley_qr7.png)

Source: [`pieces/paley_qr7.svg`](pieces/paley_qr7.svg)

`doi:10.5281/zenodo.21890619`

---

## Cay(ℤ₂₈, {3, 8, 10, 12, 17})

![circulant](pieces/circulant_k63.png)

Source: [`pieces/circulant_k63.svg`](pieces/circulant_k63.svg)

`doi:10.5281/zenodo.21890619`

---

## Prints

`print/` holds 12 × 12 inch masters at 300 dpi.

## Licence

Images: CC BY 4.0, full text in [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt) — use them,
credit *Half Ounce Research* and the DOI recorded with the piece. The films and the `.html` pages in `pieces/` are
under the same licence.
Source code in `src/`: Apache-2.0, full text in
[`LICENSE-Apache-2.0.txt`](LICENSE-Apache-2.0.txt). The JavaScript inside the `.html` pages is also under
Apache-2.0, like the scripts in `src/` that write it. The pages load three.js (MIT) from cdn.jsdelivr.net; it is
not part of this repository.

The objects themselves belong to nobody.
