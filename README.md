# Objects

Pictures of mathematical objects that this program proved exist.

Nothing here is decorative and nothing here is designed. Every piece is an object this program
proved exists, drawn on the structure it already has — the layout computed from the object, not
chosen for it. If a picture looks striking, that is a property of the object, not of the drawing.

The two pieces from Part A are the exception: the object they draw, the 3:1 cover of Levent Alpöge's map, was
found and first described by others, whom each entry credits. Ours in them is only the cubic written in the
coordinate u.

Part K's piece is a second exception: the decoder it draws is Tomita and Svore's lookup-table decoder, on detector
error models made with Stim. What Part K certified about it, for those models, is its exact logical error probability,
its circuit distance and the number of its uncorrectable fault sets of every weight.

The pieces from Parts A, R, P, O, K and F, and the piece from the record R₆(C₄) ≥ 37, also contain choices (colours,
cameras, spacing, a route, an order); `src/README.md` lists what was computed and what was chosen.

The mathematics is at [github.com/05oz/certify](https://github.com/05oz/certify), and that of R₆(C₄) ≥ 37 in its
record on Zenodo; the program is [halfounce.io](https://halfounce.io).

GitHub shows the `.html` pages here as code. GitHub Pages also serves this repository at
[05oz.github.io/objects](https://05oz.github.io/objects/), where the pages run and the films play. Clicking the
still of a piece that has a live page opens it there.

---

## Four to a colour

[![k37](pieces/k37.png)](https://05oz.github.io/objects/pieces/k37.html)

The colouring of K₃₆ in version 1.2 of the record R₆(C₄) ≥ 37, with its colours lifted apart: vertex x of ℤ₃₆ at angle
10x degrees, the edge {x, y} in the colour of the class of the note that holds x + y mod 36, and each of the six
colours, 104 or 106 of the 630 edges, on a layer of its own. The white point on the axis is an added vertex w. Section
8 of the note, new in version 1.2, shows that the vertices joined to w in one colour may have no other common
neighbour in that colour, or the edges would close a 4-cycle, and that for ℤ₃₆ at most 5 can be joined in each colour
(its proof) and at most 4 (its program, `check_extension.py`), so at most 24 of the 36 edges at w can be coloured; as
the other three abelian groups of order 36 have no such colouring, by the same program, no sum-colouring of K₃₆ over
an abelian group of order 36 with six colours and no monochromatic 4-cycle takes a 37th vertex. The still draws that
many: 24 of the 36, four in each colour, which this colouring allows in 8 ways; the first is drawn, the four of each
colour joined as a quadrilateral in its layer. The white posts are the twelve vertices left, 4, 11, 12, 14, 15, 17,
22, 29, 30, 32, 33, 35, and for each of them and each colour the script finds a 4-cycle w, a, z, b that the edge to w
would close. The census gives every partition of ℤ₃₆ into six of its 1,728 Sidon sets of six elements a row of 36
cells, vertex x in cell x, in the colour of its edge to w in a largest selection, or black when left: 9,072 rows, in
18 columns of 504. Of these, 3,132 reach 24, 3,348 reach 23, 2,376 reach 22 and 216 reach 21, in that order, each band
from one white mark to the next, the record's colouring first. Within a band the orbits follow one another, 55 orbits
in all (the map x ↦ ux + t of the vertices, u a unit, carries the colouring of a partition P to that of uP + 2t), and
within an orbit the rows follow the maps by u and then t, so that where the stripes run down to the right each row is
the row above turned by 10 degrees. The bound 5 comes from the note's proof, and the bound 4, the 1,728 Sidon sets and
the 9,072 partitions from its program; the note names the 55 orbits in its account of an earlier computation that is
not part of the record. That 24 is reached for the record's colouring, the 8 ways, the twelve left with their cycles,
the orbits and the counts 3,132, 3,348, 2,376 and 216 are this script's computation and are not part of the release.
Colouring an edge by the sum of its ends is used by Chung and Graham (J. Combin. Theory Ser. B 18 (1975), proof of
Theorem 3), and Ling gives the lemma, that a partition into Sidon sets leaves no 4-cycle in one colour, for any
abelian group (Ars Combin. 67 (2003), Theorem 3.1); the note does not say where the rule first appears. Partitions of
cyclic groups into Sidon sets are the subject of Delgado, Montejano, Ruiz and Trujillo (Procedia Computer Science 223
(2023) 267-274), as the note says. The colouring, the programs and the note, with section 8 and its proof, were
produced with Claude (Anthropic), directed by the author; the note claims no difficulty for finding the partition, no
human referee has read it, and section 8 is not formalised in Lean. All 9,072:
[`pieces/k37_census.png`](pieces/k37_census.png) · film, 68 s, from one sum at a time to the census:
[`k37.mp4`](https://05oz.github.io/objects/pieces/k37.mp4) · live in a browser (loads three.js from cdn.jsdelivr.net):
[05oz.github.io/objects/pieces/k37.html](https://05oz.github.io/objects/pieces/k37.html), which carries only the six
sets of the note, computes the rest itself, shows the 4-cycles at any vertex left, and on request counts all 9,072 and
shows any of them · the checks and numbers its run printed: [`pieces/k37.txt`](pieces/k37.txt) · the self-check:
[`pieces/k37_check.txt`](pieces/k37_check.txt)

Source: [`src/k37.py`](src/k37.py) · [`src/k37_check.py`](src/k37_check.py) ·
[`src/k37_page_check.mjs`](src/k37_page_check.mjs)

`doi:10.5281/zenodo.25110422`

---

## Every syndrome, once

[![syndromes](pieces/syndromes_small.png)](https://05oz.github.io/objects/pieces/syndromes.html)

The whole lookup-table decoder of Part K for one round of the rotated surface code of distance 5 under circuit-level
depolarizing noise, as a detector error model with 24 detectors and 77 fault mechanisms: 16,777,216 syndromes, one
pixel each in [`pieces/syndromes.png`](pieces/syndromes.png) (4096 × 4096; the image above is the mean of 4 × 4 blocks). A
syndrome's column is detectors 0 to 11 read as a binary number, and its row is detectors 12 to 23. Blue, light to
dark, is the number of faults in the lightest fault set that explains the syndrome, from 0 to 12. A warm colour
marks the 8,231,811 syndromes (49.07 percent) at which the lightest explanations of the two logical answers weigh
the same, so that the answer is set by the order of the decoder's search. The script rebuilds the table by the
certificate's breadth-first search, in integers; the table gives circuit distance 5, and by enumeration the numbers
of uncorrectable fault sets of 3, 4 and 5 faults are 2,728, 154,394 and 4,057,999, all as the certificate states.
The rest is floating point. At both error rates p the failure probabilities of the syndromes sum to Part K's exact
logical error probability P_L (of that model, not of the physical circuit) within 2 × 10⁻¹⁵ relative. At p = 1/1000 half of P_L sits on 351 syndromes and 90
percent on 1,359, and the ties carry 61.38 percent of it; at 3,743,169 syndromes the table gives the less likely of
the two answers, and a table that always gave the likelier one would have P_L about 2.00 × 10⁻⁵, against the
certified 2.61 × 10⁻⁵. At p = 1/100 the same figures are 3,564 and 152,586 syndromes, 55.60 percent, 4,009,906
syndromes, and about 1.39 × 10⁻² against 1.73 × 10⁻². Of the figures in this entry, the certificate
states the size of the model (24 detectors, 77 mechanisms), the two error rates, the distance, the three counts of
uncorrectable fault sets and P_L. The weights, the ties and the margins are this script's integer computation,
and the sums, shares and syndrome counts at each p and the two figures for a table that gives the likelier answer are
its floating point; none of these is certified or part of the release. The proof is the certificate. The lookup-table decoder is Tomita
and Svore's (Phys. Rev. A 90 (2014), 062320); the detector error models were produced with Stim (Craig Gidney),
used as an untrusted generator; the character sum by which Part K computes the exact P_L has a classical
coset-enumerator lineage (Jurrius and Pellikaan).
How many more faults the other answer needs, 0 to 5: [`pieces/syndromes_margin.png`](pieces/syndromes_margin.png)
· all six layers on one sheet, with where P_L sits and the odds that the table is right, at both p:
[`pieces/syndromes_sheet.png`](pieces/syndromes_sheet.png) · distance 3, 256 syndromes:
[`pieces/syndromes_d3.png`](pieces/syndromes_d3.png) · labels over the image:
[`syndromes.svg`](https://05oz.github.io/objects/pieces/syndromes.svg) · film, 41.5 s:
[`syndromes.mp4`](https://05oz.github.io/objects/pieces/syndromes.mp4) · live in a browser, with nothing to load:
[05oz.github.io/objects/pieces/syndromes.html](https://05oz.github.io/objects/pieces/syndromes.html), which carries
no table, only the certificates' mechanism lists, their stated distance, a 13-digit decimal of each P_L and the
colours, builds the table itself and reads out the syndrome under the pointer

Source: [`src/syndromes.py`](src/syndromes.py)

`doi:10.5281/zenodo.21898343`

---

## One state at every length

[![doubling](pieces/doubling.png)](https://05oz.github.io/objects/pieces/doubling.html)

Every amplitude of the matrix-product state of Part F at every chain length from 1 to 20: 2,097,150 integers, each
the trace of a product of the two 2 × 2 matrices in `object.json`. A configuration of a periodic chain of L sites,
read as a binary number k, stands at angle 2πk/(2^L − 1). Shifting the chain by one site doubles the angle, so all
lengths share one circle, and the state's translation symmetry says the picture is unchanged when every angle is
doubled. The film adds one length at a time, then doubles every angle: the ring is stretched to twice round and
lands on itself. The stick at a configuration is asinh(amplitude / 2^(L/2)), up if positive, down if negative.
The script checks in integers, at every length up to 20, that the squares at length L add to 4^L, so the scaled
amplitudes have mean square exactly 1, and that every amplitude is even; and, for n up to 10, that the total
squared amplitude on an arc between neighbouring multiples of 2π/2ⁿ is the same fraction of 4^L at every length
from n + 2 to 20, with the all-ones word counted at the end of the circle, where the picture draws it. That the sums hold at every length, and the arc fractions at every length from n + 2 on, follows
from identities the script checks, E³ = 4E², Tr E = 4 and Tr E² = 16 for E = A⁰⊗A⁰ + A¹⊗A¹; this was derived for
the piece and is not part of the release (`src/README.md`). That the state has zero energy at every length from 3 on is the note's theorem;
nothing in the picture shows energy. The state, its Hamiltonian H = −Σᵢ (I + Xᵢ)(Xᵢ₊₁ + Zᵢ₊₁) and the integer
certificate are Part F's; what Part F offers as new is that pair, with its integer certificate and its entanglement
facts, and only as far as a finite literature sweep made on 2026-08-06 can support. The certificate technique is not
ours: it is the matrix-product-ansatz mechanism of Derrida, Evans, Hakim and Pasquier (1993), in the eigenstate form
of Gehrmann and Essler (arXiv:2605.03020, Eq. (10)), and Garre Rubio, Molnár, Schuch and Verstraete
(arXiv:2603.28349) show that a certificate of this form exists for any injective MPS eigenstate.
Labels over the still: [`doubling.svg`](https://05oz.github.io/objects/pieces/doubling.svg) · the ring unrolled:
[`pieces/doubling_flat.png`](pieces/doubling_flat.png) · film, 32 s:
[`doubling.mp4`](https://05oz.github.io/objects/pieces/doubling.mp4) · live in a browser (loads three.js from
cdn.jsdelivr.net): [05oz.github.io/objects/pieces/doubling.html](https://05oz.github.io/objects/pieces/doubling.html),
which computes the amplitudes up to length 18 from the two matrices (`?L=20` for all 20) · the checks and numbers
its run printed: [`pieces/doubling.txt`](pieces/doubling.txt)

Source: [`src/doubling.py`](src/doubling.py)

`doi:10.5281/zenodo.21832028`

---

## Where two sheets seem to merge

[![sheets](pieces/sheets.png)](https://05oz.github.io/objects/pieces/sheets/)

The 3:1 cover of the Alpöge Keller map from Part A, drawn as a real surface. Across: the target's invariants
p = 1 + F₂F₃ and q = F₁F₃². Up: u = 1 + xy on the source. Colour: the source's other invariant, s = x²z. Along the
white curve two sheets pass through each other in different colours: two points of the source with the same u and
different s, so the fibre still has three points. Releases v0.1.0 and v0.1.1 of the note counted two there; the
erratum v0.1.2 corrects the count. The crossing closes in a pinch at (p, q, u) = (1, 0, −1/2) and goes on below it
as a thread with no surface around it, where the two points sharing u are complex conjugates. Over the dotted line
at (7/3, 4/27) there is no sheet: no point of the source maps to a point with those invariants. The formula of the
white curve, the pinch, the thread and the cusp at (7/3, 4/27) were derived for this piece; the script checks them
in floating point, and they are not part of the release. The map is Levent Alpöge's. Its S₃ monodromy, and that its
discriminant is not a square, are MathOverflow 513387's and A. Lou's; its image and the fibre counts {3, 1, 0} are
ulam.ai's, found independently by Mayner and Shaska; that the three u sum to zero is the trace identity Mayner
recorded in the coordinate x and Shaska in his coordinate s. Ours is only the coordinate: the cubic written in u.
From below: [`pieces/sheets-under.png`](pieces/sheets-under.png) · film:
[`sheets-turn.mp4`](https://05oz.github.io/objects/pieces/sheets-turn.mp4) · live in a browser (loads three.js from
cdn.jsdelivr.net): [05oz.github.io/objects/pieces/sheets/](https://05oz.github.io/objects/pieces/sheets/), where a
vertical line can be set over any (p, q) in the window and the column lists the points of the fibre, real or
complex, and says which have gone to infinity.

Source: [`src/sheets.py`](src/sheets.py) · the live page's checks without a browser:
[`pieces/sheets/check.js`](pieces/sheets/check.js)

`doi:10.5281/zenodo.21831894`

---

## Walk a loop, come back exchanged

![monodromy](pieces/monodromy.png)

The three preimages of a point under the Alpöge Keller map from Part A, each drawn by its u = 1 + xy in the complex
plane, with time running back to the left, while the invariants (p, q) of the point walk loops in the complex line
q = (p − 1)/9. That line passes through the collision (1, 0) and the hole (7/3, 4/27) and meets the discriminant
nowhere else. A loop around the collision brings the three back with two exchanged, a loop around the hole with all
three cycled; the walk passes through all six orders and ends where it began, so the film loops. For one loop the
line is tilted about the collision to q = (p − 1)/5, and the hole splits into three points of the discriminant:
around the one where Δ₂ = 0 the three come back unchanged, around each of the two where Δ₁ = 0 two are exchanged,
and the three small loops compose to the loop around the hole. The still shows that loop taken apart. At the Δ₂
point two of the preimages share u = −5/4 with different s, the case the erratum v0.1.2 corrects. The white spine is
the sum of the three u, always 0. What the film says after each loop is read off the tracked strands. The
factorisations on the two lines and the permutations were derived for this piece; the script checks them
numerically, and they are not part of the release. The map is Levent Alpöge's; its S₃ monodromy is
MathOverflow 513387's and A. Lou's; the hole, the one (p, q) with nothing over it, is ulam.ai's, found independently
by Mayner and Shaska; that the three u sum to zero is the trace identity Mayner recorded in the coordinate x and
Shaska in his coordinate s. Ours is only the coordinate: the cubic written in u.
Film, 46.6 s: [`monodromy.mp4`](https://05oz.github.io/objects/pieces/monodromy.mp4) · the checks its run printed:
[`pieces/monodromy-checks.txt`](pieces/monodromy-checks.txt)

Source: [`src/monodromy.py`](src/monodromy.py)

`doi:10.5281/zenodo.21831894`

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
credit *Half Ounce Research* and the DOI recorded with the piece. The films, the `.html` pages,
`pieces/monodromy-checks.txt`, `pieces/doubling.txt`, `pieces/k37.txt` and `pieces/k37_check.txt` in `pieces/` are
under the same licence.
Source code in `src/`: Apache-2.0, full text in
[`LICENSE-Apache-2.0.txt`](LICENSE-Apache-2.0.txt). The JavaScript inside the `.html` pages and in
`pieces/sheets/check.js` is also under Apache-2.0, like the code in `src/`. The pages that use three.js (MIT)
load it from cdn.jsdelivr.net; it is not part of this repository.

The objects themselves belong to nobody.
