# From `04-claude-sf-and-untouched`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 3. Orthogonal: a universe with a positive-definite metric, as an engine
Egan's trilogy runs physics with signature (+,+,+,+): no universal speed limit, light whose speed depends on colour, plants that emit light to gain energy, stars visible as rainbow trails. He published the derivations on his site, chapter by chapter.
- **Source.** HN 39322496 (2024-02-10): "I just really like the care he puts into constructing these universes, from how planets form (the worlds in Dichronauts are infinite hyperboloids instead of spheres), to how scientific discovery progresses (as a result of the physics in Orthogonal, light of different frequencies travel at different speeds and visually separate" (quote cut mid-sentence). The notes: gregegan.net/ORTHOGONAL/ORTHOGONAL.html, chapters "Riemannian Electromagnetism", "Riemannian Thermodynamics", "Riemannian Quantum Mechanics".
- **Why not then.** One author with Mathematica. No one else checked it and no one simulated it beyond his applets.
- **What changed.** Mathlib has enough differential geometry and Lie theory to state the field equations; a GPU renders the optics.
- **The crack.** Formalise the Riemannian analogues of Maxwell, Dirac and the thermodynamics (where temperature can be negative and energy is unbounded below) in Lean; find where Egan's derivations need a hypothesis he did not state; then a playable engine for the 4-Euclidean world and for *Dichronauts*' (2,2) world. The check: every equation on his site is a theorem or a counterexample.
- **Opens.** "Alternative physics as a library": the same machinery asks what chemistry exists under any signature or dimension, which is a question physicists wave at and nobody computes.
