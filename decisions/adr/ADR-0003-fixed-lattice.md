---
id: ADR-0003
title: A lattice is fixed once it is made
status: accepted         # draft | accepted | superseded
date: 2026-12-14
supersedes:
superseded_by:
---

## Context

A lattice holds six parameters, and everything else (A, B, the metric tensors,
for a mounted crystal also U and UB) follows from them and the orientation. If
the parameters can change, every derived quantity has to follow. Before this
ADR they didn't: after a change of a, |Q| was new and UB old (`AUDIT.md` A19). In a
crystal the atoms and the symmetry depend on the lattice as well. It builds on
CONV-0004 and CONV-0005.

## Options

1. **Fixed, with a changed copy.** Parameters and orientation are set when the
   object is made. A change gives a new object.
   - Easier: derived quantities are never old; input is checked in one place; an
     object can be shared without surprises.
   - Harder: `lattice.a = 5` no longer works; code that fits parameters makes
     many objects.
2. **Changeable, everything calculated anew.**
   - Easier: no change for users.
   - Harder: each new derived quantity must remember to follow, and a crystal
     would have to check its symmetry and atoms on every change.

## Decision

Option 1 (maintainer, 2026-12-14).

- It holds for the parameters and for the orientation of a mounted crystal,
  since UB depends on both.
- Nothing handed out can be used to change the object: matrices are handed out
  as read-only copies. A read-only flag alone isn't enough, since numpy makes
  copied and unpickled arrays writeable again.
- A lattice offers a copy with some parameters changed, a mounted crystal also
  one with another orientation. The copy is checked like a new object.
- A copy keeps the orientation as it was given: with new parameters, two
  reflections are put in the plane again, while a given U stays the same. No
  orientation means U = 1, not "keep the old one".
- A crystal has no such copy: its atoms and symmetry belong to its lattice. It
  is made anew.

## Consequences

- Setting a parameter, and updating the orientation in place, raise an error.
  This breaks the public API (CLAUDE.md 9.2).
- The atoms of a crystal can still be changed; this ADR doesn't cover them.
- Tests: every way to change a lattice fails and leaves it as it was, also
  through the returned matrices and the caller's own input; a changed copy
  equals a lattice made with the new values, and the original stays the same.
- A crystal is a kind of lattice in the code, so it has to refuse the copy
  explicitly.
- A mounted crystal behaves differently, depending on how U was given. A copy
  with new parameters puts two reflections in the plane again, so U changes;
  a given U stays, so the reflections move. Not liked, kept for now
  (maintainer, 2026-12-15).
- To watch: the time to make a lattice, for fits. It is about 0.1 ms, 0.5 ms with
  an orientation.
