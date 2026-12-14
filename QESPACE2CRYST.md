# Review of the crystallography conventions against Perez-Mato et al. (2015)

From the QESPACE advisor to the advisor of `qespace_crystallography`, handed over
by the maintainer. Written 2026-12-14, for the drafts at `ba66db5`. It can be read
without the workspace.

**Source.** J. M. Perez-Mato et al., *Symmetry-Based Computational Tools for
Magnetic Crystallography*, Annu. Rev. Mater. Res. 45, 217 (2015),
DOI 10.1146/annurev-matsci-070214-021008. Read in full, in the version published
in advance (its pages 13.1–13.32). Page numbers below assume that the final paper
breaks at the same places; that isn't checked.

**How to read this.** *Paper*: stated there. *Run*: calculated by me. *Mine*:
physics the paper doesn't contain. The wording offered is a proposal; the
maintainer decides.

## 1. In short

- CONV-0006 is confirmed in its main rules: the moment, θ, and the order of
  composition. Its `OPEN:` on this paper can go.
- CONV-0006 needs **two corrections** (C1, C2) and gains from **three additions**
  (C3 to C5). C3 is already decided by the maintainer: W stays an integer matrix.
- CONV-0003 and CONV-0004 each gain one consequence (C6, C7). CONV-0001, 0002 and
  0005 need no change.
- ADR-0001 needs a longer list of denominators, and one consequence made narrower
  (D1, D2).
- The paper doesn't help to choose between a ∥ x and a* ∥ x. It uses no Cartesian
  frame at all.
- `AUDIT.md` A13 can be answered: two groups with anti-translations from the paper
  come out right (section 5).

## 2. What the paper confirms

| Rule in CONV-0006 | Where in the paper | Check |
|---|---|---|
| m′ = θ det(R) R m | p. 220: moments transform as axial vectors, with a change of sign if time is reversed | run: the moment column of Table 1 (p. 221), 8 of 8 rows |
| θ = ±1 written after the triplet | Table 1, footnote b | |
| an anti-translation reverses the moment and leaves its axis | Table 1, row 5 | |
| operations move the crystal and compose from right to left | p. 220: the domain made by g has the symmetry g Ω g⁻¹ | run: only this order maps g r to g(h r); g⁻¹ Ω g doesn't |

Proposed reference in CONV-0006, in place of the `OPEN:` one:

> J. M. Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015),
> DOI 10.1146/annurev-matsci-070214-021008, p. 220 and Table 1: the same rule for
> the moment, the same θ = ±1, and the same order of composition.

Two limits:

- The paper doesn't say how a magnetic CIF file writes θ. That half of the
  Rationale still needs its own source.
- It uses "spin" and "moment" as synonyms (p. 219). A "spin" taken from this paper,
  from MAGNDATA or from the Bilbao server is the moment m, not S. CONV-0006 is right
  to name the moment.

## 3. Corrections and additions to the conventions

### C1. CONV-0006: the cell must be a period of the magnetic structure. *Correction*

CONV-0006 says that W, w and the coordinates refer to the same basis, but not which
bases are allowed. ADR-0001 reduces translations to [0, 1). That is right only if
a, b, c are translations that leave the moments as they are.

*Paper*, p. 220: in the BNS description the cell is the period of the magnetic
structure. In the OG description of a group with anti-translations it isn't: there
a whole cell vector can be an anti-translation.

*Run:* {1′ | 1, 0, 0}, the anti-translation of k = (½, 0, 0) in the parent cell, is
stored as `x, y, z, -1`. That is time reversal itself, which forbids every moment.

This isn't about naming groups, so it wasn't covered by the reason for dropping
CONV-0007. Proposed for the Statement:

> The basis vectors a, b, c are translations of the magnetic structure, with
> θ = +1. Translations w are therefore counted modulo whole cells. A translation
> that holds only with time reversal is an operation of its own, with a fractional
> w.

Consequence: a group in OG notation is brought to the magnetic cell before it is
used. An incommensurate structure has no such cell and isn't covered.

### C2. CONV-0006: "components along a, b, c" has two meanings. *Correction*

The consequence "in components along a, b, c the moment transforms as θ det(W) W"
is true for m = m_a **a** + m_b **b** + m_c **c**, with the lattice vectors
themselves. Structure papers give components along **unit vectors** parallel to
a, b, c, in μ_B.

*Run:* Table 2 (p. 221) gives |M| = 5.14, 4.75, 3.00, 4.01 and 4.01 μ_B, and the
printed components give exactly these with unit vectors. With the lattice vectors
themselves the first would be about 73.

For unit vectors the matrix is D W D⁻¹, with D = diag(a, b, c). It equals W as long
as W mixes only axes of equal length, as in the conventional cells. It differs in
others. *Run:* a 2-fold axis in the cell (a, (a+b)/2, c) of a C-centred monoclinic
lattice (6, 9, 7 Å, β = 105°): using W gives an error of 0.22 μ_B on a moment of
3.60 μ_B; D W D⁻¹ is exact.

Proposed:

> With m = m_a a + m_b b + m_c c the moment transforms as θ det(W) W. Published
> structures give components along unit vectors parallel to a, b, c instead; these
> transform as θ det(W) D W D⁻¹, with D = diag(a, b, c).

It touches ADR-0002 too: published components become Cartesian ones by
m_xyz = A D⁻¹ m, not A m. `OPEN:` that magnetic CIF files use unit vectors is from my
memory; check their dictionary.

### C3. CONV-0006: W is an integer matrix only in some cells. *Addition, decided*

W has integer entries if each operation maps the lattice spanned by a, b, c onto
itself. This is always so in a primitive cell. In a centred cell W can have
fractions. The paper works with supercells and centred cells throughout, chosen close
to the parent (Table 3: a cell with 16 centring translations).

*Run:* the 3-fold axis in the orthohexagonal cell (a, a+2b, c) has
W = ((−½, −3/2, 0), (½, −½, 0), (0, 0, 1)). The examples of Tables 1 and 3 are
integer.

**Decided by the maintainer (2026-12-14):** W stays an integer matrix, and the
orthohexagonal cell is the first point of the Consequences. It may be the reason to
supersede CONV-0006 later. Proposed for the Statement:

> W is an integer matrix: every operation maps the lattice spanned by a, b, c onto
> itself.

Proposed as the first consequence:

> - A group with a 3-fold or 6-fold axis can't be described in the orthohexagonal
>   cell (a, a+2b, c): W would have the entries ±1/2 and −3/2. The hexagonal cell is
>   used instead. A group without these axes can use the orthohexagonal cell.

### C4. CONV-0006: what θ does to a reciprocal-space vector. *Addition, mine*

h′ = W⁻ᵀ h has no θ. This is right for a reflection or a point of the reciprocal
lattice. The momentum of an excitation also changes sign with time:
q′ = θ W⁻ᵀ q. Someone who uses the rule as written on a magnon dispersion gets a
wrong symmetry.

*Run:* a ferromagnetic chain along x with the moments and the DM vector along z has
the operation 2′ about y. Without θ it would give ω(q) = ω(−q). In fact
ω = 0.735 and 0.029 at q = ±0.1 (J = 1, D = 0.3, S = 1). With θ the operation maps q
to itself, as it must.

Proposed consequence:

> h stands for a point of the reciprocal lattice or a reflection. The momentum of an
> excitation also changes sign under time reversal, q′ = θ W⁻ᵀ q.

### C5. CONV-0006: the moment on a special position. *Addition*

*Paper*, p. 220: an operation that leaves a site in place restricts its moment, and
time reversal makes no difference to a position. Proposed consequence:

> A moment on a site that an operation leaves in place must fulfil
> m = θ det(R) R m. If it doesn't, the structure doesn't have the symmetry of the
> group.

*Run:* the sites of Table 2 reproduce the printed restrictions, 5 of 5. For a Gd
moment with the forbidden z component the package warns and keeps it. Whether that
should be an error is a design question, not part of the convention.

### C6. CONV-0003: k·r in the magnetic literature has no 2π. *Addition*

*Paper*, p. 223: lattice translations satisfy exp(i2π k·L) = 1; p. 236: the phase
variable is x₄ = k·r, with period 1. Both use a·a* = 1. With CONV-0003, k·r is
larger by 2π, so x₄ = k·r/2π. The coordinates of k are the same in both. Proposed:

> In the literature on magnetic structures k·r is often a number of periods,
> exp(2πi k·r), because a·a* = 1 there. Here the same phase is exp(i k·r).

Don't take cos(x₄) and sin(x₄) from p. 239 and Fig. 15: with a period of 1 they must
be cos(2πx₄) and sin(2πx₄).

### C7. CONV-0004: the frame depends on the setting. *Addition*

Both options attach the frame to the chosen a, b, c. The same crystal in another
setting therefore gets other axes, and other Cartesian moments. *Paper*: changes of
setting are routine, e.g. from the parent to the standard one in Fig. 1.

*Run:* the Gd1_1 moment (4.87, 1.63, 0) μ_B of Table 2 becomes (4.87, 0, −1.63) μ_B
in the standard setting (a, c, −b), with option 1. The cell is orthorhombic, so the
two options don't differ here. Proposed consequence, for either option:

> Another choice of a, b, c for the same crystal turns the frame. Cartesian
> components from two settings can't be compared directly.

### No change needed

- **CONV-0001.** The paper writes a change of setting as (a′, b′, c′; origin), each
  new vector in terms of the old ones. With vectors as columns this is A′ = A P, with
  each new vector a column of P. *Run:* the NiO group (Table 3, Fig. 6) reaches the
  standard form of C_c2/c with P read as columns, and doesn't with rows.
- **CONV-0002.** Moments in μ_B, as in Table 2.
- **CONV-0005.** The paper has no sample orientation.

## 4. The design decisions

**D1. ADR-0001, denominators.** Magnetic groups are written in multiples of the
parent cell. A translation t along an axis that is n times longer becomes t/n. A
quarter in a doubled cell gives 1/8, a third in a tripled cell 1/9, a quarter in a
tripled cell 1/12. The list "3, 4, 6 and 8" should include 9 and 12. Today every
denominator above 6 is refused, with an error. That speaks for option 1, which needs
no list.

**D2. ADR-0001, "the reduction to [0, 1) loses the cell".** This holds only if a
structure with a propagation vector is described in the parent cell, or if it is
incommensurate. In the magnetic cell of C1 nothing is lost: r and r + T carry the
same moment. Tables 1 and 2 describe a k = (½, 0, 0) structure completely, without k.

**D3. ADR-0001, reading decimals.** Table 2 is a good test of published coordinates.
The present rule stores 0.06975 as 68/975, off by 6.4·10⁻⁶, and 0.20590 as 202/981,
off by 1.2·10⁻⁵.

**D4. `PLAN.md`, "No CONV".** I agree for the propagation vector and for settings. A
commensurate structure needs no k (D2), and a list of operations defines a group in
any setting (p. 222). C1 is the one part of CONV-0007 that should come back.

## 5. For AUDIT.md

Run on the working tree at `ba66db5`, through the public API only.

**A13, groups with anti-translations: they work in both cases tried.**

| | GdMn₂O₅, Tables 1 and 2 | NiO, Table 3 |
|---|---|---|
| group | P_aca2₁ (#29.104), cell 2a, b, c | C_c2/c (#15.90), cell 2a, 2b, 2c |
| generators | rows 2, 3, 5 | rows 2, 3, 5 and the three centrings of footnote b |
| order | 8, the same operations as printed | 128, as expected (8 × 16) |
| atoms | 24 magnetic, as expected | 32 Ni, as expected |
| moments | 40 images compared with my own calculation, 0 wrong | all ±(1, 1, −2), with the sign cos(2π k·r), k = (½, ½, ½) of the parent cell |

Both would make good tests. **Row 7 of Table 3 is misprinted:** the coordinates must
read −x, −y, −z + 1/2. As printed, the operations don't form a group. The note in the
docstring of `MSG.from_xyz_strings` may come from the case in C1; that is a guess.

**New findings:**

| Found | Evidence | Severity |
|---|---|---|
| An anti-translation by a whole cell silently becomes pure time reversal | `mSymOp` with translation (1, 0, 0) and θ = −1 gives `x, y, z, -1` (C1) | rule broken, CLAUDE.md 4.2 |
| A triplet with two fractions loses one silently | `x+1/2+1/2, y, z, -1` is read as `x+1/2, y, z, -1` | rule broken, CLAUDE.md 4.2 |
| Unusual triplets give errors that don't name the cause | `x+1/12` gives a `SyntaxError`, `x+1` "Invalid literal for Fraction" | suggestion |

## 6. Not checked

- The *International Tables*, the magnetic CIF dictionary and the papers cited by
  this one. The `OPEN:` items on those stay.
- The source code; I used only the documents and the public API.
- Superspace groups (section 4 of the paper) against anything here: the package
  doesn't describe incommensurate structures.
- The cell lengths in C7 and in the figure of 73 in C2 are approximate, from memory.
  No conclusion depends on them.
