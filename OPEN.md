# Open

The hard things that remain. A milestone counts only if it closes or narrows one of these.

## Dichronauts $(+,+,-,-)$

1. **A stable solid from the world's own field, with a grain that is free to turn.** [notes/dichronauts-own-force-law.md](notes/dichronauts-own-force-law.md) shows that extensive static matter must be made of neutral non-radiating clouds $\rho=L\gamma$ and that Gaussian ones give no stable crystal: free-standing oblique lattices exist and are all unstable; held tetragonal lattices are stable only for $\sigma=+1$ with the grain frozen, and never once the clouds may rotate. Open: (a) a proof or a counterexample for general $\gamma$ and for two species; (b) whether any such matter under any load has $\ell^TS\ell>0$ on a null covector *and* moduli of the right sign (Gaussian $\sigma=-1$ matter has the first and never the second); (c) a mechanism that pins the grain at the atomic scale, since a pinned grain is the only route to stability found.
2. **The field's own dynamics in $t$ in place of the static pair law.** Theorem 3 of that note (a pole of the dynamical matrix on every resonance cone) is exact for the instantaneous law. With the denominator $Q^*(\kappa)-\omega^2$ the pole becomes a coupling to field modes, and in the dark cone to the sector Craig and Weinstein's constraint removes. The coupled matter-and-field spectrum of a crystal of radiating clouds has not been computed, so it is not known whether Egan's "binding along the cone" survives as a liquid.
3. **A finite free body.** A free body has $\int S\,dV=0$. Does a self-equilibrated residual stress exist with $\ell(x)^TS(x)\ell(x)>0$ for some null $\ell(x)$ at every point, traction-free on the boundary? If not, no finite solid of freely turning constituents is stable at all. The free-surface determinant of wave two was computed for hand-chosen moduli; it has not been computed for the frozen-grain Gaussian solid, the one derived material that is stable in bulk.
4. **Egan's infinite hyperboloid under its own gravity.** The long-wave term of Theorem 3 with $\sigma=+1$ is Jeans growth at every wavelength, with polarization $g k$. The world is infinite along its sheets. Whether elastic stiffness and the planetary prestress $S=\frac12\rho\alpha(XX^T-Dg)$ of wave two stabilize it has not been examined.
5. **A body tumbling past $\theta_*=\arctan(1/c_*)$ without a guide** (unchanged from wave two): the nonlinear fate of a free body whose parts cross each other's clock walls.
6. **Fritz John 1938 has still not been read.** Two attempts to obtain it failed; what the repository says about it rests on Helgason's account.

## Orthogonal $(+,+,+,+)$

7. **A steady ignition front into stable rock.** With field damping the front is steady at 0.6191 in every run ([recomputation](reviews/wave3-flare-front-recomputation.md)); nobody has solved for the travelling-wave profile $a(j,t)=A(j-ct)$ directly, so existence is unproved. Without damping the front is irregular and then locks at 0.6356: whether that locked state is periodic in the co-moving frame, and whether it persists beyond 576 cells, is unknown. The boundary of propagation failure in cell size (between 2.4 and 2.8) is unresolved.
8. **Finite-amplitude solutions on $T^4(90)$ with their tails enclosed.** The branch counts are counts of zeros of reduced cubic systems plus the implicit function theorem at small amplitude; no finite-amplitude solution with its infinite-dimensional remainder has been enclosed, and the counts modulo the symmetry group of the torus have been computed only on $T^2$ (2, 10, 64).
9. **A local arrow of time that is more than a finite epoch of a periodic solution**, and a quantum theory on $T^4$ that does not choose a time axis (both unchanged from wave two).
10. **The translation-invariant quantum Dirac–Proca chain.** Every ignition result is for product states of pinned wells coupled to a classical field.

## Lean

11. The Lean files prove algebraic and one-dimensional facts next to the physics (see [reviews/wave3-lean-statement-audit.md](reviews/wave3-lean-statement-audit.md)). Not in Lean: any ODE existence, the material pencil behind the rotation theorem, the all-dimension zero-stress obstruction, the null-covector criterion, and everything in the wave-three note.
