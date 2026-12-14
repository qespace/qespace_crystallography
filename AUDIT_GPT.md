# Documentation and upgrade review

**qespace_crystallography · 14 December 2026 · `docs/conventions` at `55d29a6`**

## Recommendation

Finish the convention review with two additions to the plan. **Define which cells and operations the exact symmetry model admits. Give the instrument project a small, independently testable lattice and orientation contract.** The sample orientation can be checked while the crystal axes are still under discussion.

The strongest part of the design is the separation of the crystal, sample and laboratory frames. The reciprocal scale, the two-reflection orientation and the action on Cartesian magnetic moments fit together. I would keep the column convention, the 2π in the reciprocal basis, the right-handed sample frame and the integer symmetry matrices within the domain described below. I favour **option 1 of CONV-0004**. The magnetic CIF dictionary gives a direct reason for that choice.

| Priority | Finding | Decision or evidence needed |
|---|---|---|
| Before accepting the symmetry convention | [F1–F3](#symmetry-and-magnetic-structures) | Define the magnetic period, metric compatibility, moment components and site constraints. A whole-cell anti-translation can otherwise turn into a prohibition on all moments. |
| Before merging exact arithmetic | [F4–F5](#exact-arithmetic-and-input) | Separate exact representation from inference about experimental coordinates. A published example gives twice as many Sn sites when read literally. Bound group construction independently of the precision of positions. |
| Before offering the instrument replacement | [F6–F8](#lattice-and-instrument-integration) | Test the **signed** orientation, invalid inputs, changes of state and array behaviour. Settle distribution terms and the supported NumPy floor with the instrument maintainer. |
| Before changing public behaviour | [F9–F10](#public-interface-and-release-policy) | Specify the exact read-back path, legacy names, angle units and how downstream users learn about changed numbers. |
| On the current documentation branch | [F11–F12](#documentation-and-plan) | Reconcile the description of current behaviour with the proposed rules, record the handoff decisions and give the next implementer a bounded task. |

[The proposed work order](#f12-proposed-work-order) keeps the present branch documentation-only. The first implementation task would cover the mounted lattice.

### Scope and evidence

I read the [README](README.md), [architecture](ARCHITECTURE.md), [plan](PLAN.md), [development guide](DEV.md), [project rules](CLAUDE.md), [existing audit](AUDIT.md), the two ADRs, six CONVs and both templates. I also checked the citation metadata, licence heading, diagram labels and both handoffs. **I did not inspect source code, tests, scripts, dependency files or other repositories. I did not import the package or run its test suite.**

- **Reported** results are observations in `AUDIT.md`, the [instrument handoff](INSTR2CRYSTALLOGRAPHY.md) at instrument revision `34e1f7f`, or the [QESPACE handoff](QESPACE2CRYST.md) for `ba66db5`. They concern different revisions and, in the first handoff, a different package.
- **Calculated** results below come from independent arithmetic in temporary directories outside the checkout, using Node.js 24.19.0 with no project dependencies. I used integer coordinates for finite orbits and double precision for metric and orientation checks. Residuals are observations for the stated inputs.
- **Recommendations** are for maintainer review. All eight records still say `draft`. Existing A and R numbers belong to `AUDIT.md`. F numbers belong to this review. Line references refer to the revision above.

## Symmetry and magnetic structures

### F1 · State what a whole cell means before reducing translations

[CONV-0006, lines 12–26](decisions/conventions/CONV-0006-symmetry-operations.md) requires a common basis and origin. [ADR-0001, lines 43–45 and 71–73](decisions/adr/ADR-0001-exact-symmetry.md) reduces positions and translations modulo one. A common basis alone does not justify that reduction. Adopt **C1 and the qualification in D2** from [QESPACE, lines 57–79 and 205–208](QESPACE2CRYST.md) now, even if tables of space-group settings remain deferred.

**Suggested statement.** Each chosen cell vector is a translation preserving the atomic positions and the magnetic moments with θ = +1. Operations on one periodic cell are represented modulo integer combinations of these vectors. Centring and anti-centring translations within that cell remain distinct operations.

For a pattern alternating along the parent **a**, the parent translation by **a** with θ = −1 becomes pure time reversal after reduction modulo the parent cell. It then fixes every position and requires m = −m. In the doubled cell it is a half translation with θ = −1. It exchanges two sites with opposite moments, and its square is the identity modulo that cell. This is the distinction between the two descriptions in the [IUCr magnetic-structure guidelines, §§3.1.8–10](https://journals.iucr.org/b/issues/2024/04/00/me6275/).

- Make the cell assumption explicit at input. Convert a known incompatible parent or OG description first, or report it as unsupported. A bare integer shift with θ = −1 cannot reveal the user's intent. Pure time reversal is legitimate in a grey group. A blanket rejection would lose valid groups.
- Describe the finite list and its order as representatives modulo the **chosen cell translations**. A centred or enlarged cell can therefore have more representatives than the point group. The infinite space group itself has no finite multiplication table.
- In a commensurate magnetic cell, folding a site preserves its moment. Retain the integer cell offset separately where it identifies a neighbour or bond ([scope, lines 121–127](CLAUDE.md)). Even a one-atom primitive cell has neighbours. An incommensurate modulation is outside this periodic description.

### F2 · Integer matrices need an invariant lattice and a common metric

[CONV-0006, lines 12–22 and 49–56](decisions/conventions/CONV-0006-symmetry-operations.md) relies on properties stronger than integrality. Write the domain explicitly. In the supported basis, W is integral with determinant ±1. With G = AᵀA, **WᵀGW = G** for every operation of that crystal. This makes R = AWA⁻¹ orthogonal, possibly improper. It justifies the length and axial-vector claims. See [International Tables A, §1.3.4](https://it.iucr.org/Ac/ch1o3v0001/sec1o3o4.pdf#page=5).

I enumerated all 3⁹ matrices with entries −1, 0, 1. Of these, 6,960 have determinant ±1, confirming the count in [A15](AUDIT.md). Only 48 preserve the simple cubic metric. The larger set is useful for testing integer inversion. Use the smaller set for cubic isometries.

Two different failures deserve separate diagnostics.

1. **Wrong cell for an otherwise valid symmetry.** Keep the integer restriction and the threefold example of [C3, lines 108–130](QESPACE2CRYST.md). Drop its last sentence as a general test. Even a group generated solely by the mirror interchanging **a** and **b** of a hexagonal basis can fail in the specified orthohexagonal cell. In the basal plane I obtain the following matrices.

       P = [ 1  1 ]     W = [ 0  1 ]     P⁻¹ W P = [ −1/2   3/2 ]
           [ 0  2 ]         [ 1  0 ]                [  1/2   1/2 ]

   Here A′ = AP and **c** is unchanged. W preserves the hexagonal metric and has order two. The transformed matrix has half entries. Test invariance of the chosen cell lattice under **all** generators. Absence of threefold and sixfold axes is insufficient.
2. **Wrong symmetry for a supplied metric.** Interchanging orthogonal axes of lengths 4 and 5 Å gives an integer involution of determinant −1. It fails the metric test. An operation list may be constructed before a lattice exists, as in the README. Check compatibility when the two are joined, before transforming moments, and again if the lattice changes. Specify the treatment of experimental deviations separately from exact group equality.

### F3 · Distinguish the three meanings of moment components

The axial law and right-to-left composition in [CONV-0006](decisions/conventions/CONV-0006-symmetry-operations.md) are sound on the domain above. Its final paragraph and [ADR-0002, lines 55–68](decisions/adr/ADR-0002-explicit-basis-in-names.md) leave a conversion ambiguous. Adopt [C2 and C5](QESPACE2CRYST.md) with the source representation named. Let D = diag(a,b,c) contain the three lengths and s = θ det(W).

| Supplied components | Cartesian moment | Action on supplied components |
|---|---|---|
| Cartesian m in the crystal frame | m | s R m |
| Coefficients p of the full lattice vectors | A p | s W p |
| Coefficients u along unit vectors parallel to the cell edges, in μ_B | A D⁻¹ u | s D W D⁻¹ u |

The last row uses expansion coefficients in a generally oblique basis. Taking three dot products with the unit axes can give different numbers. The [magCIF crystal-axis definition](https://www.iucr.org/__data/iucr/cifdic_html/3/MAGNETIC_CIF/Iatom_site_moment.crystalaxis.html) specifies directions and μ_B. [IUCr Table 2, Mn₃Sn](https://journals.iucr.org/b/issues/2024/04/00/me6275/) supplies a discriminating check. At γ = 120°, components (3,3,0) give a magnitude of 3 μ_B. Reading them as Cartesian gives 4.243 μ_B. Multiplication by the full cell vectors would also introduce a length factor. Do not generalise this file convention to every published structure.

**Validate the stabiliser before discarding duplicates.** For each operation with Wr + w − r integral, require m = s R m. A mirror perpendicular to z with θ = +1 permits only the normal component, while the primed mirror permits the in-plane components. Pure time reversal requires zero. I recommend a clear error for a conflict when constructing a symmetry-constrained crystal, naming the site, operation and discrepancy. If permissive import is needed, expose it explicitly. Reordering generators must never change which moment survives. See [A11](AUDIT.md), [the warning reported in C5](QESPACE2CRYST.md) and the [IUCr treatment of axial moments](https://journals.iucr.org/a/issues/2023/05/00/ib5114/).

**What the two magnetic examples establish.** I enumerated operations from the generators identified in [QESPACE §5](QESPACE2CRYST.md), using [Perez-Mato et al. (2015), Tables 1–3](https://doi.org/10.1146/annurev-matsci-070214-021008) and the [published text available for comparison](https://www.academia.edu/145596948/Symmetry_Based_Computational_Tools_for_Magnetic_Crystallography). Positions and translations were scaled by 3,000,000 to make these particular inputs integral. I composed affine maps modulo the cell, keeping θ in the operation key.

- **GdMn₂O₅.** Rows 2, 3 and 5 give 8 operations. The five magnetic site multiplicities are 4, 4, 8, 4, 4, totalling 24. A nonzero z component on the first Gd site gives conflicting images.
- **NiO.** Rows 2, 3 and 5 with the three centring generators give 128 operations and 32 Ni positions from the origin. Starting with (1,1,−2), all 32 signs agree with the parent propagation vector in the handoff. The product of rows 5 and 3 requires inversion with a half shift along c and θ = −1, consistent with the Seitz column. Adding the unshifted primed inversion from the disputed coordinate column gives **256** operations including pure time reversal. Preserve this derivation with any reference data. Do not silently transcribe a corrected row.

These are two positive cases for [A13](AUDIT.md) and a negative control. They narrow the question to the setting and inputs involved. They cannot establish general package support. The [magCIF operation dictionary](https://www.iucr.org/__data/iucr/cifdic_html/3/MAGNETIC_CIF/Ispace_group_symop_magn_operation.xyz.html) independently confirms the last field ±1 and the BNS supercell context.

## Exact arithmetic and input

### F4 · Exact storage cannot recover the writer's intent

[ADR-0001, lines 12–21 and 49–81](decisions/adr/ADR-0001-exact-symmetry.md) and [A14–A16](AUDIT.md) conflate three questions. What value arrived? Which symmetry constraints did the author intend? Did the computation preserve the selected value?

**Correct the premise.** A special position can have free parameters. In the [README example](README.md), the mirror interchanging x and y fixes (t,t,z) for arbitrary t and z. A generic such site is special even for irrational t. I get eight operations and four distinct Cu positions for the given seed. This also makes the quick start a useful regression example. Rational arithmetic preserves a rational input exactly. It does not prove that the underlying physical coordinate is rational. Likewise, a rational-translation representation assumes a suitable origin. Moving the origin by p changes w to w + (W − I)p, which need not remain rational for arbitrary p.

**Correct the float table.** The text `"0.3333"`, the rational 1/3 and the result of floating division are three different inputs. For binary64, the stored value of `1/3` is 6004799503160661/18014398509481984. The ADR's 3333333333333333/10¹⁶ is the rational obtained by reparsing its shortest decimal display. Label that row accordingly. After evaluation the original spelling, trailing zeros and intent are unavailable. See [Python's Fraction constructors](https://docs.python.org/3.10/library/fractions.html) and [exact float ratios](https://docs.python.org/3.10/tutorial/floatingpoint.html).

**Remove the claimed 10⁻⁶ scale as an upper bound.** My independent search over denominators 1 through 1000 confirms the two examples in [D3](QESPACE2CRYST.md). It also gives an elementary counterexample near the origin.

| Input | Nearest rational under the old cap | Signed change in fractional units |
|---|---|---|
| 0.06975 | 68/975 | −6.4103 × 10⁻⁶ |
| 0.20590 | 202/981 | +1.2334 × 10⁻⁵ |
| 0.3333 | 1/3 | +3.3333 × 10⁻⁵ |
| 0.0004 | 0 | −4 × 10⁻⁴ |

The last value and its inversion image are distinct modulo one. Replacing it by zero turns two sites into one. The release impact can be a changed multiplicity, site symmetry or allowed moment. In the ADR's own threefold example the rounded point is **near** the axis. For (x,y) ↦ (−y,x−y), its three exact images modulo one are (3333,6667), (3333,6666) and (3334,6667) divided by 10000. The exact thirds give a single site.

#### A published acceptance case with more than one solution

[IUCr 2024, Table 2 and §3.1.10](https://journals.iucr.org/b/issues/2024/04/00/me6275/) describes Mn₃Sn in the parent hexagonal axes. I applied its eight magnetic operations in that setting. The two Mn representatives give 4 + 2 positions. For Sn at z = ¼, one operation sends (x,y) to (x,x−y). The two y values differ by 0.00001 modulo one when the printed decimals are used literally.

| Sn coordinates in the basal plane | Distinct Sn sites | Mn to Sn count at full occupancy |
|---|---|---|
| (0.33333, 0.66667) taken exactly | 4 | 6 to 4 |
| (1/3, 2/3) | 2 | 6 to 2 |
| (0.333332, 0.666666) | 2 | 6 to 2 |

Both of the last two rows round to the printed pair and satisfy x − 2y = −1. **Even the correct site symmetry and chemical ratio cannot select the thirds uniquely.** This is a consequence of reading a rounded publication literally. It does not imply an error in the reported structure.

**Recommended input policy for the ADR trials**

1. Preserve exact fractions and the value of decimal text. Retain the supplied precision separately if it will inform a recognition step. State a deterministic rule for floats. I favour preserving the supplied binary value by default, with an explicit route for intended fractions. Measure the effect on common float inputs and on existing examples before choosing.
2. Keep site recognition separate and opt-in. Report a candidate constraint, displacement, changed multiplicity and ambiguity. Require an explicit selection to change a site. Never apply the rule to an explicitly exact near-special input merely because it is close. Preserve the free parameters unless the operation explicitly fits them.
3. For any proximity check specify scale, units, boundary and behaviour at zero. Minimise (Δr − n)ᵀG(Δr − n) over integer n for a physical periodic distance. Rounding each coordinate independently can fail in a skew cell. At γ = 60° with unit edges, (0.49,0.49) is closer to (1,0) than to (0,0). Keep approximate comparisons out of equality and hashing.
4. Give callers a way to read back exact positions and translations, including after transformation and inversion. Test re-entry through the public interface. The floating views described in [A2](AUDIT.md) and [ARCHITECTURE, line 96](ARCHITECTURE.md) cannot round-trip every rational. Narrow the blanket NumPy scalar-to-float instruction in [§6.9](CLAUDE.md) to avoid discarding integer or extended precision first.

### F5 · A denominator limit is also hiding a group-size problem

[ARCHITECTURE, lines 76–89](ARCHITECTURE.md) describes eager enumeration and a full multiplication table. [ADR-0001](decisions/adr/ADR-0001-exact-symmetry.md) proposes general exact arithmetic. Neither document says how invalid or very large generator sets terminate. These are design risks inferred from the documents.

- A pure translation by reduced p/q has order q modulo the cell. If admitted as a **generator**, 0.3333 gives order 10,000 and a complete table has 100 million entries. As a **site coordinate**, the same decimal creates no such group. A finite operation such as inversion with an arbitrary rational shift still squares to identity. A maximum denominator alone measures the wrong thing.
- An integral shear with rows (1,1,0), (0,1,0), (0,0,1) has determinant +1 and infinite order. Even two involutions can generate it. Take D = diag(−1,1,1) and D times the shear. Testing each generator's order alone misses this case.

Specify a finite-group check or bounded construction with a diagnostic before allocating a full table. Distinguish invalid symmetry from a valid group exceeding resources. Check exact products for integer overflow if fixed-width matrices are used. Include denominators 8, 9 and 12 from [D1](QESPACE2CRYST.md) as examples, with no whitelist. Test parsing, direct construction, composition, inverse and serialisation separately. For example, inversion with a shift of 1/12 gives a two-operation test group.

**Track the parser report independently.** [QESPACE, lines 236–242](QESPACE2CRYST.md) reports that `x+1/2+1/2` loses a term. Either consume the complete expression and reduce its sum to x modulo one, or reject it with a precise diagnostic. Accepting half of it is a silent change even with flawless rational arithmetic. Include negative shifts, whole cells, `1/12`, trailing junk and a noncommuting operation pair. The exactness claim in ADR-0001 line 19 also needs to acknowledge the inverse path already described in A15.

## Lattice and instrument integration

### F6 · Keep the crystal frame distinct from the choice of cell

[CONV-0004, options 1 and 2](decisions/conventions/CONV-0004-cartesian-frames.md) gets the triangular forms right for right-handed bases. I recommend **a along +x, c\* along +z**, y completing the right-handed frame. It preserves the behaviour reported in [A8](AUDIT.md) and matches the [magCIF Cartesian moment definition](https://www.iucr.org/__data/iucr/cifdic_html/3/MAGNETIC_CIF/Iatom_site_moment.Cartn.html), the [wwPDB standard SCALE convention](https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html) and the [DIALS orthogonalisation axes](https://dials.github.io/documentation/conventions.html). DIALS writes B without 2π. Matching axes alone does not make the numerical matrices interchangeable. Option 2 remains a coherent [Busing–Levy](https://journals.iucr.org/paper?buy=yes&cnor=a05492) choice.

The distinction behind [C7](QESPACE2CRYST.md) matters when reusing orientation data. Let S be a proper rotation converting old crystal Cartesian components into new ones, and M denote UB for the same mounting and sample axes.

| Change | Transformation | Invariant |
|---|---|---|
| Reattach Cartesian axes only | A′ = SA, B′ = SB, U′ = USᵀ | M′ = M for the same indices |
| Also change the right-handed cell by P | A′ = SAP, B′ = SBP⁻ᵀ, h′ = Pᵀh | M′ = MP⁻ᵀ and M′h′ = Mh |

Here h is a column of reciprocal coordinates. For the second row, express the mounting directions in the new indices as well. If the origin shifts by p in old fractional coordinates, r′ = P⁻¹(r − p). Cartesian moments change by S and second-rank Cartesian tensors by S T Sᵀ. A change of setting **can** turn the attached axes. An origin shift alone does not. Restrict the UB invariance in [CONV-0005, lines 40–41](decisions/conventions/CONV-0005-crystal-orientation.md) to the first row.

#### Reciprocal geometry and phases

- Keep [CONV-0001](decisions/conventions/CONV-0001-vectors-and-matrices.md) and [CONV-0003](decisions/conventions/CONV-0003-reciprocal-2pi.md). State that MᵀM is the Gram matrix for columns expressed in orthonormal coordinates. In oblique coordinates with ambient metric H it is MᵀHM. The inverse of a Cartesian rotation is its transpose. Fractional W generally needs an inverse.
- With B = 2πA⁻ᵀ, h can be any real triple for geometry. Restrict the plane-spacing claim to nonzero plane indices. At h = 0 the norm is zero and no direction is defined. The reciprocal volume formula concerns the dual of the **specified cell**. For a centred cell, integral indices alone do not ensure a reciprocal-lattice node of the full translation lattice. See [International Tables A, §1.3.2.5](https://it.iucr.org/Ac/ch1o3v0001/sec1o3o2o5.pdf) and [IUCr reflection conditions](https://dictionary.iucr.org/Reflection_conditions).
- Scope h′ = W⁻ᵀh to the **geometrical** reciprocal vector in [CONV-0006, lines 22 and 51–53](decisions/conventions/CONV-0006-symmetry-operations.md). This covers continuous instrument points too. For the hexagonal threefold of A11, (1,0,0) goes to (−1,1,0). Using W gives (0,1,0), a different vector of the same length. A norm-only test misses it.
- For the full affine image before folding, **h′ᵀr′ = hᵀr + h′ᵀw**. Only the linear parts guarantee dot-product invariance. A twofold screw along b with a half shift changes the phase at (0,1,0) by π. Folding r′ by an integer vector preserves the exponential for integral h′, with no such guarantee at a general scan point. [C4 and C6](QESPACE2CRYST.md) are useful scope notes. Conjugating a plane wave under time reversal introduces an additional minus sign in its wavevector. This does not change the geometric index rule. Keep excitation dynamics and scattering sign with their owners. Distinguish cycles hᵀr from the radian phase 2πhᵀr when using [CONV-0002](decisions/conventions/CONV-0002-units.md).

### F7 · Test orientation with signed vectors and independent numbers

**Calculated.** I used the [instrument example, lines 133–160](INSTR2CRYSTALLOGRAPHY.md), with lengths (4,5,7) Å, angles (85,100,115)°, o₁ = (1,1,0) and o₂ = (−1,2,1). In [CONV-0005](decisions/conventions/CONV-0005-crystal-orientation.md) make explicit that the directions and cross product are Cartesian, evaluated after mapping the reciprocal coordinates through B.

One construction takes p = Bo₁, q = Bo₂, x = p/‖p‖, z = (p × q)/‖p × q‖ and y = z × x. The **rows** of U are xᵀ, yᵀ and zᵀ. A separate calculation uses only the lattice parameters and H = (2π)²G⁻¹. Form G using G₁₂ = ab cos γ, G₁₃ = ac cos β, G₂₃ = bc cos α and squared lengths on the diagonal. Set v = o₂ − o₁(o₁ᵀHo₂)/(o₁ᵀHo₁) and n = o₁ × o₂ in index coordinates. The three rows of UB are the transposes of the following vectors.

    Ho₁ / √(o₁ᵀHo₁)       Hv / √(vᵀHv)       2π n / √(nᵀGn)

Here n is a normal in the dual coordinates of index space, used only in the metric formula. The two routes give the following reference in Å⁻¹, rounded here to 15 decimals.

     1.541866812225951   1.107158617246191   0.084070470066402
    -0.780841855450878   0.780841855450878   0.191814423489660
     0.295722982811185  -0.295722982811185   0.887168948433556

| Independent check | Result |
|---|---|
| Largest entry difference between the two routes | 2.22 × 10⁻¹⁶ Å⁻¹ |
| Largest entry change on switching CONV-0004 options with U recomputed | 4.44 × 10⁻¹⁶ Å⁻¹ |
| Maximum absolute entry of (UB)ᵀUB − H | 4.44 × 10⁻¹⁶ Å⁻² |
| det(UB) | +1.98534543617923 Å⁻³ |
| UB o₁ and UB o₂, rounded | (2.6490254295, 0, 0) and (0.7565208923, 2.5343399898, 0) Å⁻¹ |
| Signed azimuth of o₂ and −o₂ in the same mounting | +73.3792121° and −106.6207879° |
| Fractional scan point (0.5, 0, 1.25) | (0.8760214937, −0.1506528984, 1.2568226769) Å⁻¹, norm 1.5393872789 Å⁻¹ |

All four handoff norms and azimuths agree at the displayed precision. Its six-decimal matrix differs by up to **4.70 × 10⁻⁷ Å⁻¹** per entry. For example, summing its first two columns gives 2.649026 along x, while the exact calculation rounds to 2.649025. The reported 10⁻¹² agreement requires unrounded data. Use the independent formula or sufficient precision for tight tests. Compare rounded displays at their own precision.

This separates a rounding effect from the **reported A9 discrepancy of up to 0.0098 Å⁻¹**. A proper rotation about x after mounting o₁ can still put o₂ on the wrong side of the plane while preserving both the metric and determinant. Check y > 0 and z ≈ 0 for o₂ and the sign of a third, off-plane point. Reversing the *mounting* o₂ should flip sample y and z. Reversing only a *query* should negate all three components. Azimuth comparisons require a nonzero in-plane projection and reduction modulo 360°.

### F8 · Turn the instrument wishes into explicit acceptance checks

[Instrument N1–N8 and Q1–Q3](INSTR2CRYSTALLOGRAPHY.md) are requests. None has been adopted by editing this report. I recommend that crystallography own two-reflection UB and the sample-frame vector. That fits [the stated scope](CLAUDE.md) and requires no knowledge of beams or instrument settings.

| Need | Proposed check before substitution |
|---|---|
| N1, N7 · valid cell | Finite positive lengths, angles strictly between 0° and 180°, positive-definite G. The triple (60°,60°,170°) gives determinant −0.96225 for the normalised metric. Reject it, zero volume, nonfinite values and negative lengths. Include valid oblique cells and accidental equalities of parameters. |
| N2, N4 · lengths and components | For real h, verify ‖UBh‖² = hᵀHh, signed components from F7, a zero query and an off-plane point. Return the geometric vector. Instrument owns accessibility, the plane tolerance, azimuth policy and the choice of missing result. |
| N3, N7 · orientation | Reject zero, parallel, antiparallel and nonfinite mounting vectors. Decide how to handle near-collinearity using ‖p × q‖/(‖p‖‖q‖) for nonzero vectors. Positive rescaling must preserve the mounting. Give a clear diagnostic for an ill-conditioned case. |
| N5 · arrays | Specify `(..., 3) → (...)` for the norm and `(..., 3) → (..., 3)` for components, including scalar output for a single norm. Compare a multidimensional batch with pointwise results, including a non-symmetric 3 × 3 batch and a wrong last axis. Mathematical column vectors permit this storage convention. |
| N6 · consistency | Prefer an immutable value with a convenient changed copy. Alternatively prove that every permitted change refreshes A, B, U, UB and derived values together. Exercise changes to lengths, angles and either orientation, including mutations through the original inputs and returned arrays. A rejected change must leave a usable previous state. |
| N8 · light import | In a clean core-only environment, exercise import without output, logging reconfiguration, table reads or optional libraries. The logging concern in [AUDIT, lines 229–240](AUDIT.md) is reported and still unverified here. Confirm the two distribution issues below. |

N5 and N6 belong in a design decision or documented interface examples. The physics statement alone cannot settle them. Keep monochromator table ownership (Q3), detector geometry, mosaic and resolution outside this first task. Treat the reported instrument regression suite as the consumer's final check against its own baseline. Its historical count of 267 is not a result of this audit.

**Resolve A20 alongside the numerical work.** [CITATION.cff, lines 10–13](CITATION.cff) and [project rules, line 131](CLAUDE.md) give GPL-3.0-or-later. N8 reports GPL-2.0-only on the instrument side. The [GNU compatibility guide, p. 4](https://www.gnu.org/licenses/quick-guide-gplv3.pdf#page=4) distinguishes GPLv2-only from GPLv2 with a later-version option. The stated grants offer no common version for distribution as a single combined work. Verify the actual rights, inherited material and intended distribution with both maintainers before promising a direct dependency. A metadata edit alone cannot supply permissions. This is a distribution risk assessment, with no determination of the legal status of a particular deployment.

The [documented floors](README.md) are Python 3.9 and NumPy 1.23.3. N8 asks for Python 3.10 and NumPy 1.21.3. The Python floor fits. The NumPy ranges overlap, but a direct dependency would drop the interval from 1.21.3 up to 1.23.3. Agree whether the consumer can raise its floor or the library should investigate a lower tested floor. Keep the annotation rationale in [ARCHITECTURE, lines 142–152](ARCHITECTURE.md) as a claim to reproduce in isolation before changing either promise.

## Public interface and release policy

### F9 · A basis suffix needs an accompanying contract

[ADR-0002, lines 36–70](decisions/adr/ADR-0002-explicit-basis-in-names.md) is a useful safeguard, especially for A11. Three decisions remain beyond the name of the triplet constructor.

- **What carries a suffix?** As written, the rule also captures A, B and UB, which hold vectors as columns. Exempt conventional matrix symbols explicitly and document their input and output spaces. Cover properties, keyword arguments, translations, orientation vectors and aliases. The distinction between `_xyz` and `_sample` must survive a conversion. Include two examples of equal-shaped vectors with different meanings. A name scan can check spelling only.
- **What can an operation compute alone?** A fractional operation alone has no A from which to form R. A Cartesian moment transformation needs the lattice or a bound frame. Say where that information comes from before renaming any method. Cite CONV-0006 alongside 0004 and 0005. Derive the physical meaning of m from the conventions. Keep the public representation choice in the ADR. Decide separately whether a generic axial vector changes sign with time.
- **What survives a rename?** I favour “triplet” for the operation expression, retaining the conventional fractional symbols x,y,z inside the string. Show the old and proposed public spellings side by side, including `Atom(r=...)` and `MSG.from_xyz_strings` from the README. Test old and new calls, duplicate old/new keywords, warning behaviour and a stated removal release. The one-minor-version alias promise first appears in the draft.

[CONV-0002, lines 12–18](decisions/conventions/CONV-0002-units.md) should label Cartesian positions as lengths and put dimensionless fractional positions, translations and reciprocal indices directly in the table. The present distinction is split between the table and line 35. Keep moment units separate from the magnitude and sign of spin. [A17](AUDIT.md) is a live ownership issue despite the deferral in the plan. Specify whether the package accepts only a nonnegative spin magnitude and who owns the g-tensor default before changing it.

### F10 · Give numerical changes a migration path

[A10](AUDIT.md) reports radian outputs where the proposed convention requires degrees. For its stated cell and wavelength I calculate 2θ = 1.1342263653 rad = 64.9863837°. For the same cell the reciprocal volume is 3.5410309 Å⁻³, consistent with A8. A rename alias that changes the returned unit silently can multiply old results by 57.3. Decide separately which angular quantities remain in scope under [§3.4](CLAUDE.md). For retained ones I recommend an explicit degree interface and a warning period preserving the old units on legacy entry points, or one announced breaking switch with a conversion example. Document any transition exception to the convention.

[DEV, lines 53–75](DEV.md) distinguishes physics corrections and convention changes, then applies a special rule during 0.y.z. [CLAUDE, lines 244–252](CLAUDE.md) requires breaking-change signalling for any computed-result change. A commit warning and a release level answer different questions. Publish a small mapping before the first numerical release.

| Change | Recommended release treatment |
|---|---|
| A9, previously documented orientation restored | Identify as a correction and show a before/after oblique example. Decide explicitly whether numerically affected consumers trigger a 0.y minor release. |
| A10, radians to degrees on an existing call | Breaking. During 0.y use a minor bump under the existing policy. Give the conversion and affected names. |
| A14–A16, changed site counts or errors on formerly accepted inputs | Treat as potentially breaking. Include a multiplicity example, the input policy and a way to preserve intended rational sites. |
| ADR-0002 aliases and eventual removals | Give introduction, deprecation and removal versions. Keep old calls in the compatibility checks until the promised removal. |

Also decide whether every unprefixed import really is public before removing inherited helpers or tables. [DEV, line 56](DEV.md) currently makes that a broad promise.

## Documentation and plan

### F11 · Separate observations, proposals and acceptance

[PLAN, lines 10–49 and 53–91](PLAN.md) asks for measured current behaviour, forbids state in a CONV, requests a commit-specific rationale and asks for current behaviour in open options. These instructions cannot all be followed literally. CONV-0002 proposes degrees despite A10. CONV-0005 prescribes a mounting contradicted by A9. The desired physics is defensible in both cases.

Use three places consistently. Keep **intended physics** and references in the CONV, **observed behaviour at a revision** in the audit or branch report, and **decision status plus the next check** in the plan. A recorded preference such as “settled” for 0003 or “chosen” for exactness still awaits the acceptance mechanism in [§§4, 8 and 11](CLAUDE.md). Give accepted records precedence and distinguish permission to trial a draft from acceptance. Clarify who records the outcome of an ADR trial when the implementer may not decide open questions.

| Document | Specific correction or follow-up |
|---|---|
| [ARCHITECTURE, lines 51–64 and 135–140](ARCHITECTURE.md) | The “no CONV” note is obsolete. Link all six drafts now and mark 0004 open. The hierarchy and the claim of a separate MSG algorithm contradict one another. Reconcile against A1–A6 before retaining design notes, especially ordering, public versus stored coordinates and SG typing. This cleanup can proceed while the frame is open. |
| [AUDIT, lines 8–15, 94–103 and 159–197](AUDIT.md) | Scope the opening revision to the early findings. Later entries cite other revisions. Mark A7 partially addressed, A14–A16 awaiting the decision and trials, A13 narrowed by the two examples. Separate an anticipated disagreement with a draft from a current defect. A18 already implicates the public validation rule in §6.6. A19 matters for N6. Retain the evidence when reprioritising. |
| [README, lines 19–48](README.md) | Show the expected four-site result, link the draft index and warn about affected orientations and angle units until fixed. Add the tested-version table or point to its agreed home. For reproducible consumers give a tag or revision example once one is selected. |
| [DEV, lines 13–51](DEV.md) | Ordinary `uv run` may refresh the lock. Use `uv run --locked pytest` for a check that should fail on stale metadata. The shown `--no-build-package numpy` limits NumPy builds only. Narrow the “wheels only” claim. Resolve the missing matrix markers before asking a contributor to regenerate that table. See [uv locking](https://docs.astral.sh/uv/concepts/projects/sync/) and [command reference](https://docs.astral.sh/uv/reference/cli/). |
| [Project rules, lines 189–229](CLAUDE.md) | Distinguish exact comparisons, scale-relative numerical noise and geometric uncertainty. Specify the zero scale and equality at the threshold. In particular evaluate an expected zero UB component relative to a nonzero vector scale. Name the minimum supported pair and a NumPy 2 pair in the required checks. `in1d` was [deprecated in NumPy 2.0](https://numpy.org/doc/2.0/reference/generated/numpy.in1d.html). Keep the avoidance rule and distinguish deprecations from removals. |
| [Diagram](pkg_structure.drawio) and [scope](CLAUDE.md) | The diagram still advertises SpinW, couplings, modulation and dispersion plots. Label it as historical or replace it with a map of this package's responsibilities. Decide the status of graphics, tables and inherited utilities together with R2, A5 and the broad public API policy. |

**Reference checks.** [International Tables A, notation](https://it.iucr.org/Ac/pre6v0001/) confirms the point-coordinate column and reciprocal-index row. [Volume A contents](https://it.iucr.org/Ac/contents/fullindex.html) locates matrix–column pairs in §1.2.2 and changes of coordinates in §1.5. [Volume B](https://it.iucr.org/Bb/contents/fullindex.html) locates the reciprocal lattice in §1.1.2 and Cartesian coordinates in §3.3.1.1.1. [Volume D](https://it.iucr.org/Db/contents/fullindex.html) locates orthonormal frames in §1.1.2.3. These last pointers verify subject headings only. Avoid attributing a universal choice of axes or matrix layout to the whole series. The explicit IUCr, magCIF and DIALS definitions above are stronger support for the respective claims.

### F12. Proposed work order

The current [plan](PLAN.md) is a documentation task for the advisor and explicitly excludes code and tests. Its remaining architecture commit is a sensible end to that branch. Step 5 does not yet provide the scope required by [the implementer instructions, lines 279–297](CLAUDE.md). I recommend the following order. Each implementation step needs its own approved scope, file list, branch and acceptance checks. No change of scope is implied for the current branch.

| Order | Work and owner | Evidence to bring to review |
|---|---|---|
| 1 | **Advisor and maintainer** finish the drafts and architecture links. Record dispositions for C1–C7 and D1–D4, distinguish open from accepted, and retain the handoffs as dated inputs. | One row per decision naming its owner, status, relevant audit items and planned test. Preserve the integer domain. Defer settings catalogues and propagation models as proposed in D4. |
| 2 | **Both maintainers** resolve distribution and minimum-version expectations in parallel. **Crystallography maintainer** picks the N6 model and specifies legacy angle behaviour. | A recorded integration decision, supported environment pairs, and examples of changing a mounted sample and reading angles. |
| 3 | **First implementation task** covers lattice and orientation only, starting with A9, A18 and A19. Separate the state-model change if it changes the public interface. | A failing oblique example before the fix, then F7 and N1–N7 passing, a clean import check and results for the agreed NumPy 1 and 2 environments. No dependency on atom renames or decimal recognition. |
| 4 | **Symmetry task** covers valid generators, complete triplet parsing, exact products and inverses, and bounded group construction. Then trial the site-input rules and stabiliser checks against F3–F5 before accepting ADR-0001. | Exact identity and closure, both magnetic examples, a rejected inconsistent moment, the Mn₃Sn alternatives, a deliberately displaced site that stays displaced, origin/cell boundary cases, and before/after time and memory for a large group. |
| 5 | **Public migration and consumer check** apply ADR-0002 and approved unit changes with the release policy. Let the instrument project exercise its own angles, resolution and convolutions when distribution is cleared. | Old and new usage examples, deprecation tests, changed results with magnitudes, tested floors, and a consumer report tied to both revisions. |

Give each accepted CONV a test naming its ID as required by §7.6. A compact set would use a non-symmetric basis for 0001, a known angle for 0002, the phase and reciprocal volume for 0003, an oblique orientation of **A and B separately** for 0004, the signed sample vectors for 0005 and a non-orthogonal magnetic orbit for 0006. A UB test alone cannot distinguish the two crystal frames. Use a strict expected failure only for a reproduced mismatch against an agreed result. In particular, R5's missing test needs an assertion before an expected failure can provide useful evidence.

**Bottom line.** The most useful first numerical deliverable is a trustworthy mounted lattice. The most consequential design decision is how to recognise an intended special site without silently changing the structure. Each has an independent reference case above, so progress on one need not wait for the other.
