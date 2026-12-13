---
id: CONV-0007
title: Space-group settings and magnetic-group notation
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A space group or magnetic space group is described by its operations in a
stated setting: the basis and origin to which the operations refer.

MS: whenever we define symmetry, we use operations directly. In the future we will implement tables such that calling a group number returns list of symmetry operations. I think this again belongs in adr, where is physics here?
OPEN: which setting is the reference when a group is named by its symbol or
number (Options A1, A2 below).

OPEN: which notation names and numbers magnetic space groups, and in which
setting their operations are given (Options B1, B2 below).

## Options

### Settings

**A1. Standard settings of the International Tables.** A group named by its
symbol or number is in the standard setting of the International Tables;
where two origins are given, origin choice 2 (inversion centre at the
origin); rhombohedral groups on hexagonal axes.
- Matches the default of the Bilbao Crystallographic Server and of most
  structure papers; a group from a table is unambiguous.
- Structures in other settings are transformed where they are read, with
  the transformation stated.

**A2. No reference setting.** A group is always given by its operations, in
whatever setting the user chooses, and the package never assumes one.
- No transformation on input; nothing is lost from the source.
- A group cannot be named by symbol or number alone; comparing two groups
  needs their operations, not their names.
- The code does this at `e548372`: groups are built from given operations
  only; there are no group tables (the spglib wrapper was removed), and a
  test uses a non-standard setting.

### Magnetic notation

**B1. BNS (Belov–Neronova–Smirnova).** Symbols and numbers refer to the
lattice of the magnetic group itself, including anti-translations, and the
operations are given in that lattice's setting.
- The notation of magnetic CIF files, of MAGNDATA and of the magnetic tools
  of the Bilbao Crystallographic Server; magnetic structures are read with
  their operations as published there.
- Black-white lattices (with anti-translations) get their own lattice
  symbol; the setting can differ from that of the parent space group.

**B2. OG (Opechowski–Guccione).** Symbols and numbers refer to the lattice of
the parent (family) space group; anti-translations appear as primed
translations of that lattice.
- Closer to the parent structure's setting, often used in older magnetic
  structure papers.
- Symbols and numbers differ from BNS for black-white lattices; data from
  mCIF or MAGNDATA are converted where they are read.

### Recommendation

A1 with B1 (the advisor's): both are the defaults of the Bilbao
Crystallographic Server and of magnetic CIF files, the main sources of
magnetic structures. Until group tables exist in the package, groups are
still built from operations (A2 in practice), with the setting stated.

## Rationale

The setting and the notation matter wherever a group is named rather than
listed, and for magnetic groups with anti-translations, where BNS and OG
differ. The code at `e548372` names no group: operations are given by the
user, and the documentation of the magnetic space group says groups with
time-reversal translations do not yet work as expected (`AUDIT.md` A13).

References (OPEN: to check, the chapter of the International Tables from the
advisor's memory):
- International Tables for Crystallography, Vol. A (6th ed., 2016), the
  guide to the space-group tables in Part 2: standard settings and origin
  choices.
- D. B. Litvin, *Magnetic Group Tables* (IUCr, 2013): both BNS and OG
  symbols, numbers and operations.
- J. M. Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015),
  DOI 10.1146/annurev-matsci-070214-021008: the BNS description used by the
  Bilbao Crystallographic Server and mCIF.
- S. V. Gallego et al., J. Appl. Cryst. 49, 1750 (2016),
  DOI 10.1107/S1600576716012863: MAGNDATA, magnetic structures in BNS
  settings.

## Consequences

Downstream packages that name groups use the chosen setting and notation;
any other is transformed where it is read, with the transformation stated.

The test of this CONV checks, for the chosen options, one group per crystal
family against the operations of the International Tables or the Bilbao
Crystallographic Server, and one black-white magnetic group (with
anti-translations) against its operations in the chosen notation.
