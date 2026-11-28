# Start

## The first hard problem

Read gregegan.net/ORTHOGONAL chapters 02 to 07 and gregegan.net/DICHRONAUTS 00 to 03 in full and confirm or correct the two claims above against his text before anything else; they come from a reader, not from us.

## Starting notes

Formalise the physics of a universe with metric signature (+,+,+,+) from Egan's published notes and find
where the derivations need a hypothesis he did not state.

**From the catalogues:** `crawl/04` find 3; `crawl/24` item 28; neighbours: Dichronauts (`crawl/12` 57,
`crawl/14` 33), Incandescence (`crawl/12` 69, `crawl/14` 32), Scale (`crawl/12` 59), the relativistic hoop
(`crawl/03` 25).

**Primary source:** gregegan.net/ORTHOGONAL/ORTHOGONAL.html and its chapters (Riemannian electromagnetism,
thermodynamics, quantum mechanics); his Usenet posts under `gregegan@netspace.net.au` in sci.physics.research.

**On this machine:** nothing specific. Mathlib has the differential geometry and Lie theory to state field
equations; `~/dev/obend/lean/Obend/Geometry/` has discrete exterior calculus but no real numbers.

**First hard problem:** deciding what counts as the theory. Egan derives by analogy from Lorentzian physics
with signs changed; the formal object is "the same Lagrangian with a positive-definite metric", and each
chapter is then a theorem, a counterexample, or a place where the analogy needs an extra choice.

**Added from the Carbon reader (`promising/03-carbon-sf.md`, item 6; unverified until checked against Egan's
pages):** in `03/Waves.html` the Riemannian scalar wave equation is elliptic (all second derivatives the same
sign, plus a mass term), so plane waves have real frequency only for wavenumber |k| ≤ ω_m and the initial-value
problem is ill-posed above it. In `07/QMExtra.html` Egan quantises the free field on that band-limited ball
and sets nonlinear evolution aside. The sharp question: when two in-band modes interact through a bilinear
current, their sum can leave the ball. Does the interacting theory have a well-posed band-projected evolution,
or does it exist only as a four-dimensional boundary-value problem? Start in 1+1 dimensions.
