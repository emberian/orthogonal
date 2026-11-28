# Wave-2 Worker Reports (GPT-6.2 Astra)

> **Provenance:** final reports written by **GPT-6.2 Astra** (`codex exec`, reasoning effort xhigh) at the end of each Wave-2 expedition, 2026-11-28, copied from the supervising session's scratch directory. Each worker ran in its own git worktree; the supervising Gemini 4 Carbon session then cherry-picked the commits onto `dev`. GitHub links that pointed at worker-branch commits (never pushed) have been rewritten to the equivalent `dev` commit: e9c00d0 -> 331fc4d (A), ec5aaf7 -> 8afa827 (B), b2c6b1f -> 7493be5 (C), 3e8fa3d -> c608e46 (D), 9720035 -> 36e778d (F), a8f239e -> 8a2fc19 (C pass 2). Local paths and host names are redacted. Test timings are the worker's own claims.
>
> Pass 2 of expeditions A, B, D and F was cut off when the Astra quota ran out (about 05:41 local); those passes were finished by Gemini 4 Carbon subagents, whose reports are in [`wave2-gemini-pass2-completion.md`](./wave2-gemini-pass2-completion.md). Expedition E was the read-only framing critique ([`wave2-blind-astra-framing.md`](./wave2-blind-astra-framing.md)).

## Expedition A, pass 1: quantised k=0 Dirac-Proca and ignition

**Pauli exclusion cures the homogeneous runaway. A spatial chain of Pauli-capped wells can still flare across its entire length.** The proofs, solvers, and tests are on the a-ignition worktree branch in commit `e9c00d0`. [Mathematical note](https://github.com/emberian/orthogonal/blob/331fc4d/notes/orthogonal-ignition.md) · [Solvers](https://github.com/emberian/orthogonal/blob/331fc4d/orthogonal/quantum_and_ignition.py) · [Tests](https://github.com/emberian/orthogonal/blob/331fc4d/tests/test_quantum_and_ignition.py)

### The four quantum branches

| Branch | Result |
|---|---|
| **Ia · canonical fermions** | The Hamiltonian is essentially self-adjoint and bounded below. Starting in either \(00\) or \(11\) with zero photons gives a Poisson photon distribution and an exact revival after \(2\pi/m_{\rm ph}\). The global ground switches from the bare \(01\) state to a displaced doublet at \(e^2=m m_{\rm ph}^2L_x\). Vacuum emission varies smoothly through that crossing. |
| **Ib · positive-energy fermions** | One well gives the quantum Rabi model with a unique ground state. For many wells the Gauss term decides the outcome. One homogeneous \(A_t\) keeps ground-state photon occupation \(O(1)\). Independent onsite Gauss squares permit a Dicke transition and extensive photon occupation. |
| **II · bosonic spinors** | The energy is unbounded below even at exactly zero charge. Self-adjoint extensions exist. Essential self-adjointness remains unresolved. Late photon occupation is strongly cutoff-sensitive, and the computed deficiency bounds do not determine the infinite-cutoff limit. |
| **III · ghost fermions** | Opposite-signature levels provably split into a complex-conjugate pair at \(2m=m_{\rm ph}\), for arbitrarily weak nonzero coupling. One eigenmode’s amplitude grows exponentially. |

### Rock versus flare

At \(\alpha=1/137,\ S=4,\ W=1\), an FCC crystal near the opening of Egan’s stability window sits **422-fold below** the classical number-density scale and **211-fold below** the energy-density scale in rest energy. The verdict depends on \(W\) and the mass ratio. For Egan’s two-particle atom, the gap condition instead puts the requested \(Z/a_0^3\) core estimate **over 1,429-fold above** the classical density scale. A large quantum gap and a high classical density can coexist. [Egan’s solid](https://www.gregegan.net/ORTHOGONAL/07/QM.html#QSOLIDS) · [Egan’s atom](https://www.gregegan.net/ORTHOGONAL/07/QM.html#ATOMS)

For **commuting matter**, the note proves localized finite-time blowup on a sufficiently coarse fixed staggered lattice. The central density grows comparably to \((t_*-t)^{-4}\), while cells at least four steps away remain below both saddle scales. A fixed Fourier band forbids the corresponding isolated singularity with a bounded exterior on an open interval.

For **Pauli-saturated matter**, a compact spark in a linearly unstable background drove all 48 sites across both light and matter thresholds by \(t=60.43\). The measured light-threshold speeds were \(2.08\) and \(1.22\) in the two directions and reproduced on a 64-site ring. In the stable-background run, only the original site crossed the matter threshold through \(t=70\). This establishes a propagating transient flare in the specified chain. A steady detonation into stable rock remains unproved.

**Verification:** All 24 tests passed in **4.267 seconds** on the build host and **56.328 seconds** in the loaded local worktree. The 15-second target was met on the build host. The commit is unsigned under the authorized 1Password fallback.

## Expedition B, pass 1: Dichronauts crystals, free surfaces, arches

**A gapped crystal cannot use internal bond tension to evade Theorem 3.2 at zero macroscopic stress. A crystal with gapless internal modes can.** The distinction follows from the relaxed cell energy. With an invertible optical block, its Hessian is the acoustic Schur complement and it retains frame indifference, so the zero-stress obstruction applies. For the singular case, I constructed a four-sublattice pair crystal with zero total stress and twelve positive long-wave branches. [Theorems and proofs](https://github.com/emberian/orthogonal/blob/8afa827/notes/dichronauts-crystal-and-arch.md)

**The sharp prestress condition** is that some nonzero null covector \(\ell\) satisfies \(\ell^T S\ell>0\). This is necessary and sufficient for the *existence* of an objective tangent with uniformly positive, diagonalizable bulk speeds. Negative-semidefinite compression and pure hydrostatic stress \(S=-p g^{-1}\) both fail. Rank-one tension and mixed rank-two stress can succeed, including at a traction-free face.

**Gravity supplies a possible planetary load, but leaves the microscopic law undetermined.** The unit-source symmetric Green function is \(-\mathbf1_{D<0}/(4\pi\sqrt{-D})\). The coefficient in the prompt gives twice the source. The corresponding isolated positive-mass pair repels in the dark cone. For Egan’s extended world, I derived an anisotropic stress that balances its inward gravity, has zero traction on both hyperboloids, and satisfies the null-covector criterion everywhere except the center. Egan’s equations leave open which microscopic material, if any, realizes that stress. [Egan’s gravitational field](https://www.gregegan.net/DICHRONAUTS/01/WorldExtra.html#GRAVITY)

**The free surface changes the stability verdict.** Under fixed nominal loading, Astra’s solid develops a growing surface wave for every oblique tangential direction on either spacelike-normal coordinate face. At equal tangential components and unit wavenumber, the growth rates are \(0.05014\) on the \(x\)-face and \(0.02190\) on the \(y\)-face. The \(u\)-face has no growing root, but an imaginary-axis radiation zero defeats uniform Kreiss–Lopatinskii stability. A separate rank-two example has genuinely zero equilibrium traction and an exact growing mode reproduced by slab time-stepping.

The 3D simulations used no compensating free-face forces. [Solver](https://github.com/emberian/orthogonal/blob/8afa827/dichronauts/crystal_and_arch.py)

| Structure | Result |
|---|---|
| Standing block | The lowest \(x\)-polarized \(\omega^2\) changed from \(-0.09768\) with base support alone to \(+2.36782\) with explicit grips. |
| Slope | The deformable slab slid uphill on the shallow \(u\)-ramp and downhill on the steep \(u\)-ramp and the \(x\)-ramp. |
| Masonry arch | Both spans carried the full static load in compression. Both amplified the transverse perturbation by **3.1171×** in one time unit, matching the predicted buckling rate. |

Pushed unsigned commit `ec5aaf7` to the b-crystal-arch worktree branch after 1Password rejected signing. Only the three requested files changed. **All 24 tests passed in 3.65 seconds wall time on the build host.** The contended local workstation took 57.7 seconds for the pre-existing tests alone. [Verification tests](https://github.com/emberian/orthogonal/blob/8afa827/tests/test_crystal_and_arch.py)

## Expedition C, pass 1: (u, t) rotation, ultrahyperbolic waves, rotating hoop

The compact rotation theorem gives an exact lab-time limit for a strictly hyperbolic relativistic solid. The unprojected cubic field also admits a small-data scattering theorem on \(\mathbb R^{2,2}\). The proposed universal bounded-center theorem for the quadratic field fails on the massless torus.

I pushed commit `b2c6b1f` to the c-ut-rotation worktree branch. It adds only the [derivations and proofs](https://github.com/emberian/orthogonal/blob/7493be5/notes/dichronauts-two-time-physics.md), [numerical solvers](https://github.com/emberian/orthogonal/blob/7493be5/dichronauts/two_time_physics.py), and [focused tests](https://github.com/emberian/orthogonal/blob/7493be5/tests/test_two_time_physics.py). The worktree is clean. The commit is unsigned under the authorized fallback after 1Password rejected signing.

### Relativistic solid

Lab time is a hyperbolic direction exactly while
\[
\tan\theta<1/c_{\max,u'}.
\]
At equality, one axial frequency escapes to infinity. Beyond it, axial waves still have real frequencies, while an open set of transverse wavevectors has exponential growth in lab time. For an ellipsoidal acoustic sheet the exact discriminant is
\[
\Delta=4\!\left[c_u^2k_u^2+
(\cos^2\theta-c_u^2\sin^2\theta)(c_x^2k_x^2+c_y^2k_y^2)\right].
\]
For a general strictly hyperbolic grain, the proof finds a tangent to the outer characteristic sheet and shows that displacing the tangent line produces nonreal roots.

The covariant action gives \(\mu=n(\epsilon H^{-1}+\tau)\). For the Wave 1 grained material, reference rest energy \(e>3\) preserves the two positive and one negative inertial directions and gives \(v_{\rm crit}=\sqrt{(e-3)/5}\). In a supported acceleration experiment the axial pulse reaches a maximum in **lab time** and continues smoothly in **body time**. Halving the spatial step reduced its maximum error from \(0.00806\) to \(0.00201\). The transverse simulation crossed the same angle with relative energy drift \(6.0\times10^{-12}\).

### Interacting ultrahyperbolic waves

Quadratic and cubic interactions generically generate forbidden frequencies. Explicit protected data refute universal leakage. For the cone-projected defocusing cubic, the mass-inclusive quadratic form and a finite-time \(L^2\) estimate give global \(H^1\times L^2\) well-posedness.

For the **unprojected cubic on \(\mathbb R^{2,2}\)**, spacetime restriction estimates control the two-sided evanescent inverse even near zero decay rate. This gives an analytic graph over the full oscillatory sector, uniformly bounded traces, and scattering in both time directions. The proof uses a critical trace norm with a different weight near the cone boundary from the Craig–Weinstein linear energy. [Uniform Sobolev estimate used in the proof](https://arxiv.org/abs/1510.05741)

For the **massless quadratic on the torus**, the spatial mean satisfies \(\bar\phi''=-\lambda\langle\phi^2\rangle\). A mean bounded on the entire time axis must therefore be constant, forcing \(\phi=0\). With a mass gap, the note constructs a local center graph and proves global boundedness in an invariant sector. Halving the amplitude of computed periodic orbits reduced the first evanescent harmonic by factors of **4.035** for the quadratic and **7.991** for the cubic.

### Rotating hoop

The coupled radial–longitudinal dispersion factors into a stationary shape root and a cubic. Its principal part gives the signal fronts. Its discriminant detects finite-wavelength instability, including a causal example with \(\operatorname{Im}(\omega R)=0.185831\) at azimuthal mode two.

For Egan’s law, the curved-hoop longitudinal front reaches light speed at stretch \(Q/(\sqrt3K)\), before longitudinal inertia vanishes at \(Q/K\). Egan subsequently published his own curved-hoop analysis and pulse simulations. The note also gives a competing law with strictly subluminal fronts at every finite tensile stretch and an exact limiting tension for dilution. Finite-stretch fracture requires a constitutive failure law. [Egan’s curved-hoop analysis](https://www.gregegan.net/SCIENCE/Rings/Rings.html)

**Verification:** All 22 tests passed with `python3 -m unittest discover -s tests -v`. The full command took **3.09 seconds wall time on the build host**, meeting the 20-second target. The heavily loaded workstation also passed, in 58.28 seconds wall time.

## Expedition C, pass 2: boundary-driven slab, common clocks, sliding contact

Committed Pass 2 locally as `a8f239e` on the c-ut-rotation worktree branch. The worktree is clean, and the commit touches only the three requested files. All 16 tests passed in 2.78 seconds.

- **Boundary-driven slab.** With \(J_A=0\), the free face fixes the conserved flux \(L\rho'(s)=eL(\ell)\). For the modified grain with \(S^0=\mathrm{diag}(3,3,0)\) and \(b_{33}=-1\), the sharp limit is **\(a\ell_{\max}=1/(6e)\)**. The longitudinal sound speed vanishes first at the driven face while inertia remains invertible. Below the limit, a transverse shear pulse evolves smoothly through every local lab-clock wall. The modification matters because the original grain already loses axial hyperbolicity at its free face.
- **Common clocks.** The minimum number of suitably oriented identical bodies that excludes every common affine clock is **\(\lceil\pi/(2\arctan c_*)\rceil\)**. Equally spaced bodies attain the bound, including equality at \(N=3,\ c_*=1/\sqrt3\). For the diagonal grains, tilting the hyperplane into \(x,y\) cannot restore a clock.
- **Sliding contact.** Two identical subluminal grains under compressive pressure have no growing surface mode at zero slip. At relative angle **\(0.979915\) radians**, their frictionless interface has a mode with growth rate **\(0.003196865\)** at \(k_x=k_u=1\), while both bulks still admit the midpoint clock. The rate scales linearly with wavenumber. The test reconstructs both decaying fields and verifies traction matching on the moving face. This establishes slip-induced instability at that angle without claiming an exact onset angle.

## Expedition D, pass 1: resonant torus bifurcations and local arrows of time

**A globally periodic nonlinear field can have a local arrow of time.** On a sourceless \(T^2\) branch, coarse-grained slice entropy strictly increases for one quarter-period, while energy flows outward from the source region for the entire half-period. The flow reverses in the mirror epoch. On \(T^4\), a branch involving all 1,872 shell modes also has a proven interval of simultaneous entropy growth and outward flux. These results establish reversible transport and growth of a specified participation entropy. Thermalisation of interacting matter remains open.

**The bifurcation counts are**

| Shell and symmetry | Branch pairs modulo overall field sign |
|---|---:|
| \(T^2\), \(R^2=1,5,25\), fixed center of inversion | Exactly 4, 40, and 364 |
| \(T^4\), \(R^2=90\), full \(B_4\) symmetry | At least 715 |
| \(T^4\), \(R^2=90\), spatial \(O_h\) symmetry and time reversal | At least 1,144, including 429 that break \(B_4\) |

The planar counts exhaust the small branches in the stated fixed space. In four dimensions, integer enumeration gives **80,871,696 ordered resonant quartets**. Rational contraction bounds certify distinct simple roots, and the continuum implicit function theorem lifts them to branches. The exhaustive four-dimensional count remains open. [Egan’s shell construction](https://www.gregegan.net/ORTHOGONAL/04/EMExtra.html#FTORSP)

Three calculations change the physical conclusions.

- **Off-shell feedback selects phases.** The projected cubic acquires a quintic correction. On the eight-mode circle it rules out some cubic critical directions and leaves four full-support phase locks modulo translations. On the 25-shell, axial forcing produces a secondary bifurcation into a mixed \((5,0)\)–\((3,4)\) branch.
- **Dirac–Proca branches can move in opposite mass directions at the same photon mass.** At \(m_{\rm ph}^2=2.5\), the exact plane branch moves above \(m=1\), while the standing branch moves below it. Dealiased pseudo-arclength continuation verifies the predicted shift.
- **The arrow and its leakage are measurable.** The nonlinear square gives an entropy rise from \(0.26351\) to \(\log 2\) nats. A reciprocal two-body solution gives positive work at the emitter and negative work at the absorber with exactly shell-orthogonal forcing. Individual evanescent channels have an exponentially decaying precursor, while nonlinear conversion can carry a larger signal into an oscillatory channel.

Pushed the three requested files to the d-torus-arrow worktree branch in commit `3e8fa3d`. **All 22 tests passed in 4.260 seconds** on the build host with warnings treated as errors. [Research note and proofs](https://github.com/emberian/orthogonal/blob/c608e46/notes/orthogonal-resonant-torus.md) · [Solvers](https://github.com/emberian/orthogonal/blob/c608e46/orthogonal/resonant_torus.py) · [Verification tests](https://github.com/emberian/orthogonal/blob/c608e46/tests/test_resonant_torus.py)

## Expedition F, pass 1: Lean formalisation

Expedition F is complete and pushed to the f-lean worktree branch. The remote Lean 4.35.0 build passed with **zero warnings, zero admissions, and zero new axioms**. The worktree is clean. [Commit `9720035`](https://github.com/emberian/orthogonal/commit/36e778d) is unsigned under the authorized 1Password fallback.

- **Planar elasticity.** Lean proves the no-go for every symmetric real \(3\times3\) modulus in the original \(g=\operatorname{diag}(1,-1)\) coordinates. The sharpness witness has positive real eigenvalues at every nonzero rational and integer direction. Its determinant vanishes precisely at the two slopes \((-3\pm\sqrt5)/2\). [Planar proofs](https://github.com/emberian/orthogonal/blob/36e778d/lean/Orthogonal/DichronautsContinuum.lean#L204)
- **Prestress and damping.** The strain energy and prestress yield the 3D acoustic tensor and \(1\le\omega_3^2<\omega_2^2<\omega_1^2\) on the unit sphere. Every characteristic root of the passive scalar damper has positive real part, and its fast real root satisfies \(s(r)\ge\eta r^2/(2m)\) at sufficiently large frequency. [Prestress and damper proofs](https://github.com/emberian/orthogonal/blob/36e778d/lean/Orthogonal/DichronautsContinuum.lean#L304)
- **Dirac–Proca blowup.** Lean derives the Duhamel identity and the conserved spin constraint from the full ODE. For the supplied data, strict comparison excludes continuation through \(T=1/2\) for **every \(k\le4\)**, including \(0\) and \(1/2\). A separate explicit data family covers every real \(k\). [Comparison and nonexistence theorems](https://github.com/emberian/orthogonal/blob/36e778d/lean/Orthogonal/DiracBlowup.lean#L291)

All **18 compile-time axiom guards** passed. Removing `Classical.choice` from the planar theorem’s expected list made the default `lake build` fail at that guard. Restoring the list returned the build to green. [Axiom audit](https://github.com/emberian/orthogonal/blob/36e778d/lean/Orthogonal/AxiomAudit.lean)

