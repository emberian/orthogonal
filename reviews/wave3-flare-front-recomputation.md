# Wave 3: independent recomputation of the three-level ladder ignition front

Scope: `notes/orthogonal-ignition.md`, "Three-level bistable wells and nucleation into linearly stable rock".
Every number below is printed by `python3 orthogonal/flare_front_check.py` (one core, about 15 minutes, 917 s
on the run reported here). The script integrates the note's equations with its own right-hand side and adaptive
DOP853; the repository integrator is called only in its last section, as a time-step convergence cross-check.
Status: (a)-(e) were all measured. What is not done is listed at the end.

## Model
Ring of N cells of length dx; one normalised three-level well (u, v, w) with energies (0, m, 2m) per cell,
dipoles d (0-1) and f (1-2), coupled to a classical massive field pair (a, F):

    da/dt = F + (F[j+1] - 2F[j] + F[j-1]) / (dx M)^2      dF/dt = -M^2 a - e J/dx - gamma F
    i d(u,v,w)/dt = [[0, e d a, 0], [e d a, m, e f a], [0, e f a, 2m]] (u,v,w),   J = 2 Re(conj(d u + f w) v)

m = e = dx = 2.1, M = 1, (d, f) = (0.66, 2). Cold rock: u = 1. Spark: F = I0 in one cell. Front: first time
|v|^2+|w|^2 >= 0.3 (matter) or a^2 >= 1 (light). Speed = dx * cells / time, in units where the continuum field
has unit limiting velocity. Static numbers reproduced: V''(0) = 0.1288, a_bar = 0.21170, dx V_bar = 3.0810e-3,
a_* = 2.06686, dx V_* = -1.85659; well populations (0.108, 0.531, 0.360).

Integrator checks (all runs): energy balance |H + bath - H(0)| <= 3.5e-5, site norm error <= 3.8e-8,
left/right hit-time asymmetry 0.0.

## (a) Linear stability of cold rock: confirmed, with one correction
Full 8N x 8N Jacobian, all wavenumbers, N = 48 and 160.
| gamma | max Re(eigenvalue) | detail |
|---|---|---|
| 0 | 5.7e-15 | frequencies match the closed-form quartic to 9.1e-14; smallest frequency 0.1084 |
| 0.16 | -1.442e-3 over the 4N coupled (v, a, F) modes | 2N w modes stay at +-2m i, undamped; 2N zero modes (u) |
The energy Hessian block in (a, Re v) has eigenvalues 0.1858 and 6.1142, so cold rock is a strict local energy
minimum. Correction to the note: with damping the w modes are neutral, so "exponentially asymptotically stable
in every Bloch mode except the global phase of u" overstates it; the w modes do not decay at linear order.

Linear speeds on this lattice: free field maximum group speed 0.7298 (the note's "0.6951" is the expression
1 - sqrt(1 - 4/dx^2), which is not that speed). With the wells attached, the two dressed branches have
frequencies in [0.1084, 0.3273] and [2.1192, 2.3028] and maximum group speeds 0.2409 and 0.1928.

## (b) Front position versus time, I0 = 0.22
Windows in cells from the spark, h = N/2: early [10, 0.4h], late [0.5h, 0.9h]. The two fronts meet at cell h.
| gamma | N | early v | early chunk range | late v | late chunk range |
|---|---|---|---|---|---|
| 0 | 160 | 0.5730 | 0.5679..0.5772 | 0.5878 | 0.5828..0.5946 |
| 0 | 320 | 0.5898 | 0.5719..0.6046 | 0.6342 | 0.6336..0.6347 |
| 0 | 640 | 0.6056 | 0.5678..0.6323 | 0.6354 | 0.6351..0.6355 |
| 0 | 1280 | 0.6274 | 0.5587..0.6355 | 0.6356 | 0.6355..0.6357 |
| 0.16 | 160 | 0.6191 | 0.6191..0.6194 | 0.6191 | 0.6190..0.6192 |
| 0.16 | 320 | 0.6191 | 0.6191..0.6192 | 0.6191 | 0.6191..0.6192 |
| 0.16 | 640 | 0.6191 | 0.6191..0.6192 | 0.6191 | 0.6191..0.6192 |
Damped (gamma = 0.16): ballistic at 0.6191 from cell 10 on, identical hit times for N = 160, 320, 640
(cells 0..70: 7.28 40.76 74.66 108.58 142.50 176.42 210.34 244.26) and for tolerances 1e-8 and 1e-12
(40.755, 210.337, 495.261 at cells 10, 60, 144). Ten-cell intervals 33.904..33.924.

Conservative (gamma = 0): not one speed. The front first moves irregularly, then locks onto a faster regular
mode at 0.6356. On N = 1280 at tolerance 1e-12:
| cells | v | 10-cell chunk range |
|---|---|---|
| 10-100 | 0.5868 | 0.5658..0.6126 |
| 100-200 | 0.6313 | 0.6162..0.6347 |
| 200-300 | 0.6353 | 0.6352..0.6356 |
| 300-400 | 0.6355 | 0.6354..0.6357 |
| 400-500 | 0.6356 | 0.6355..0.6357 |
| 500-576 | 0.6356 | 0.6354..0.6357 |
The irregular stage is sensitive to round-off. Hit time at cell 10 is 41.604 in every run, but at cell 60 it
is 221.737 / 220.159 / 221.507 for tolerances 1e-8 / 1e-10 / 1e-12 (N = 320), and five runs with I0 changed by
k * 1e-9 give 226.6, 232.2, 249.7, 231.8, 226.7. The cell where the front locks varies run to run: 50, 70,
120, 120, 160 in that ensemble; 100 and 150 on N = 1280 at tolerances 1e-10 and 1e-12; not yet locked by
cell 144 on N = 320 at 1e-12. Mean speed before locking: 0.52 to 0.61. Individual hit times beyond about
cell 20 are therefore not reproducible quantities at gamma = 0; the locked speed 0.6356 is.

Is it a linear precursor? No. Both speeds (0.6191, 0.6356) are 2.6 times the largest group speed of the
dressed linear lattice (0.2409) and below the bare field's 0.7298. Nothing linear in the coupled system
travels that fast, and crossings of a^2 at levels 1e-12 and 1e-6 move at the same speed as the matter front.

## (c) Self-sustaining or decaying
Amplitude at the front versus distance (peak |a| within 15 time units of the matter crossing):
| run | bins of cells | peak abs(a) per bin | peak excited population |
|---|---|---|---|
| gamma 0, N 1280 | 10-86, 86-162, ..., 467-544 | 2.765, 2.802, 2.796, 2.796, 2.796, 2.797, 2.797 | 0.987..0.989 |
| gamma 0.16, N 640 | 10-47, ..., 234-272 | 2.657, then 2.656 in all six later bins | 0.985 |
No decay over 544 cells (gamma 0) or 272 cells (gamma 0.16).

State left behind (time mean over 40..140 time units after the front passes; energies per cell):
| run | field kinetic | field potential | bare matter | interaction | total | populations u, v, w | rms a |
|---|---|---|---|---|---|---|---|
| gamma 0, cells 467-544 | 0.387 | 3.647 | 2.205 | -6.555 | -0.317 | 0.246, 0.458, 0.296 | 1.864 |
| gamma 0.16, cells 234-272 | 0.003 | 4.137 | 2.533 | -8.280 | -1.607 | 0.140, 0.513, 0.347 | 1.985 |
The matter does not return to cold rock: ground-level population behind the front is 0.25 (conservative) and
0.14 (damped). In the damped wake (N = 640, t = 1124) a keeps one sign over cells 10..160 with |a| in
[1.976, 2.007] (a_* = 2.0669; residual |F| 1.7e-2, so it is still relaxing). In the conservative wake a changes sign
from cell to cell and in time (cell-to-cell rms of the time-mean 1.2 to 1.5).

Energy per cell swept (difference of ring totals between two front positions, divided by cells swept):
| run | field energy gained | matter + interaction lost | handed to the bath |
|---|---|---|---|
| gamma 0, front from cell 128 to 512 | +3.064 (kinetic 0.296, potential 2.768) | 3.064 (bare +2.004, interaction -5.068) | 0 |
| gamma 0.16, front from cell 64 to 256 | +4.156 (all potential) | 5.773 (bare +2.519, interaction -8.293) | 1.618 |
"Exothermic" is measurable in this sense: each cell swept gives the field 3.06 (conservative) or 4.16 plus
1.62 to the bath (damped). The bare matter energy goes up, not down; the release is interaction energy. Static
well depth for comparison: dx |V_*| = 1.857 per cell. N = 160 bath total at t = 240: 214.42.

Threshold (N = 96, T = 300, ignition = cell 20 crosses), bisection:
| gamma | I0 threshold | H(0) / (dx V_bar) there | just below threshold |
|---|---|---|---|
| 0 | 0.0941..0.0944 | 1.66 | no cell ever crosses; max abs(a) 0.208; by t in [250,300] max abs(a) 0.042 |
| 0.16 | 0.1431..0.1438 | 3.85 | no cell ever crosses; max abs(a) 0.220; by t in [250,300] max abs(a) 1e-4 |
The rigorous trapping bound H(0) < dx V_bar corresponds to I0 < 0.0733, below both measured thresholds, as
it must be. I0 = 0.035: max |a| 0.0612 (gamma 0) and 0.0420 (gamma 0.16), no crossings.

## (d) Wrap-around
Every fit ends at 0.9h or earlier, where h = N/2 is the cell at which the two fronts meet. Hit times at cells
0..60 agree across N = 160..1280 at gamma = 0.16 to all printed digits; at gamma = 0 they agree up to cell 20
and then differ because of the sensitivity in (b), not because of wrap-around.

## (e) Spark shape, crossing level, cell size, damping
Crossing level: late-window speed is 0.6356 (gamma 0) and 0.6191 (gamma 0.16) for matter levels
0.01, 0.1, 0.3, 0.6, 0.9 and light levels 1e-6, 0.04, 1, 3.

Spark shape (N = 320, late window cells 80..144):
| spark | gamma 0 late v | gamma 0.16 late v |
|---|---|---|
| F kick 0.22, one cell | 0.6342 | 0.6191 |
| F kick 0.60, one cell | 0.6349 | 0.6191 |
| F kick 2.00, one cell | 0.6340 | 0.6191 |
| Gaussian F kick, amplitude 0.15, sigma 3 cells | 0.6356 (locked from cell 10) | 0.6191 |
| a displaced to 1.0 in one cell | 0.6350 | 0.6191 |
| one well in (u+v)/sqrt2, field zero | 0.6345 | 0.6191 |
| three cells placed exactly in the polarised well | no front; a changes by 1e-7 | no front; a changes by 9e-8 |
The last row: cells coupled only through the field's kinetic term have no static force between neighbours, so
a polarised domain at rest next to cold rock is an exact equilibrium. The front is driven by motion, not by
the energy difference alone.

Cell size (dx sets the density of wells, so it is a model parameter, not a resolution; I0 = 0.6):
| dx | V''(0) | dx V_* | gamma 0 late v | gamma 0.16 late v |
|---|---|---|---|---|
| 2.05 | +0.108 | -1.966 | 0.5356 (early 0.5038, irregular) | 0.6173 (early 0.6262) |
| 2.20 | +0.168 | -1.653 | 0.6101 | 0.5868 |
| 2.40 | +0.238 | -1.300 | 0.5410 | 0.4904 |
| 2.80 | +0.347 | -0.755 | no front (9 cells cross) | no front (1 cell crosses) |
At dx = 2.8 the polarised state is still lower in energy than cold rock and no front propagates.

Damping (dx = 2.1): gamma 0.01: 0.5804, still irregular (chunks 0.5676..0.5941); gamma 0.04: 0.6320;
gamma 0.32: 0.5976 for I0 = 0.22 and 2.0; gamma 0.64: no ignition at I0 = 0.22, front at 0.5431 for I0 = 2.0;
gamma 2.0, I0 = 2.0: 110 of 145 cells crossed by t = 700 (slower front or stalled: not determined).

## Comparison with the two earlier passes
First pass ("a steady detonation into stable rock remains unproved"): that sentence was about the two-level
chain. For the three-level chain it is still unproved; what exists is numerical evidence.

Second pass and the note:

- Agree: static potential numbers; H(0) values; sub-threshold maxima 0.0611/0.0419 (here 0.0612/0.0420);
  damped speed 0.6190 (here 0.6191); ten-cell interval 33.93 +- 0.01 (here 33.90..33.92); bath 214.4 at t = 240.
- Damped hit-time table is the dt = 0.04 Strang result and is off by up to 0.15 from the converged values
  (40.80, 74.73, 108.67, 142.61, 176.55, 210.49 versus 40.75, 74.66, 108.58, 142.50, 176.42, 210.34).
- Damped wake: note says a = 1.99 and excited population 0.65-0.96 at t = 240; here |a| in [1.976, 2.007] and
  population 0.74-0.98 at t = 1124 on N = 640. Consistent.
- Conservative hit-time table (5.31, 41.66, 76.96, 113.05, 149.80, 185.69, 222.60) is not converged and
  cannot be: the repository's own integrator gives 78.56, 77.91, 78.01 at cell 20 and 220.68, 220.31, 221.83
  at cell 60 for dt = 0.02, 0.005, 0.00125. "Verified against dt = 0.02" does not hold beyond cell 10.
- Conservative energy error at dt = 0.04: the note says about 0.06; measured max |H(t) - H(0)| is 0.28
  (0.078 at dt = 0.02, 0.0004 at dt = 0.00125).
- Conservative speed "about 0.58": that is the irregular early stage on a ring too short to see the locked
  mode. The asymptotic speed is 0.6356.
- "Below the 0.6951 free group bound": the free lattice maximum group speed is 0.7298.
- "Latent potential drop |dx V(a_*)| stays trapped behind the front" (gamma 0): the conservative wake holds
  total energy -0.32 per cell in the window measured, not -1.857, and a does not sit in one well.
- The test `test_ladder_strang_order_and_bistable_nucleation` asserts only that all 48 cells cross and that
  hit times are monotone and symmetric; it does not test a speed, steadiness, or anything past wrap-around
  (48 cells, t = 100).

## Verdict
- Linearly stable rock: true (w modes neutral, not damped).
- A super-threshold spark produces a front that is not a linear precursor, does not decay over 544 cells,
  leaves the matter polarised, and releases interaction energy into the field: true.
- gamma = 0.16: steady front at 0.6191, independent of ring size, tolerance, spark shape and crossing level.
  "v = 0.619" is right for the damped chain at dx = 2.1 only; it is 0.49 to 0.62 over dx = 2.05..2.4 and
  0.54 to 0.63 over gamma = 0.04..0.64.
- gamma = 0: the front is not steady in the travelling-wave sense. It has an irregular round-off-sensitive
  stage of 50 to 160 cells and then a locked speed of 0.6356 with an irregular wake.
- "Steady front into stable rock" is supported numerically for the damped chain and unproved analytically.

Not done: no travelling-wave profile was solved for directly (a(j, t) = A(j - ct) as a boundary-value problem
with the cold state ahead), which is what would turn the damped result into a statement about existence and
would give the speed without time integration; no test of whether the gamma = 0 locked mode persists beyond
576 cells or is periodic in the co-moving frame; the propagation-failure boundary in dx (between 2.4 and 2.8)
and the gamma = 2 case were not resolved; all long runs were on this one parameter family.
