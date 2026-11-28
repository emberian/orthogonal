# Wave 3: independent recomputation of the three-level ladder ignition front

Scope: `notes/orthogonal-ignition.md`, "Three-level bistable wells and nucleation into linearly stable rock".
Every number below is printed by `python3 orthogonal/flare_front_check.py` (one core, 917 s). It integrates
the note's equations with its own right-hand side and adaptive DOP853; the repository integrator is called
only in its last section, as a time-step cross-check. (a)-(e) are all measured; what is not done is at the end.

## Model

Ring of N cells of length dx; one normalised three-level well (u, v, w) with energies (0, m, 2m) per cell,
dipoles d (0-1) and f (1-2), coupled to a classical massive field pair (a, F):

    da/dt = F + (F[j+1] - 2F[j] + F[j-1]) / (dx M)^2      dF/dt = -M^2 a - e J/dx - gamma F
    i d(u,v,w)/dt = [[0, e d a, 0], [e d a, m, e f a], [0, e f a, 2m]] (u,v,w),   J = 2 Re(conj(d u + f w) v)

m = e = dx = 2.1, M = 1, (d, f) = (0.66, 2). Cold rock: u = 1. Spark: F = I0 in one cell. Front: first time
|v|^2+|w|^2 >= 0.3 (matter) or a^2 >= 1 (light). Speed = dx * cells / time, in units where the continuum field
has unit limiting velocity. Static numbers reproduced: V''(0) = 0.1288, a_bar = 0.21170, dx V_bar = 3.0810e-3,
a_* = 2.06686, dx V_* = -1.85659. Integrator checks over the ring-size runs: energy balance
|H + bath - H(0)| <= 3.5e-5, site norm error <= 3.8e-8, left/right hit-time asymmetry 0.0.

## (a) Linear stability of cold rock: confirmed, with one correction

Full 8N x 8N Jacobian, all wavenumbers, N = 48 and 160. At gamma = 0: max |Re| = 6.4e-15, frequencies match
the closed-form quartic to 9.1e-14, smallest frequency 0.1084. At gamma = 0.16: max Re = -1.442e-3 over the 4N
coupled (v, a, F) modes; the 2N w modes stay at +-2m i, undamped; 2N zero modes (u). The energy Hessian block
in (a, Re v) has eigenvalues 0.1858 and 6.1142. Correction: with damping the w modes are neutral, so the note's
"exponentially asymptotically stable in every Bloch mode except the global phase of u" overstates it.

Linear speeds: free field maximum group speed 0.7298 (the note's 0.6951 is 1 - sqrt(1 - 4/dx^2), not that
speed). With wells attached the dressed branches have maximum group speeds 0.2409 and 0.1928.

## (b) Front position versus time, I0 = 0.22

Windows in cells from the spark, h = N/2: early [10, 0.4h], late [0.5h, 0.9h]. Ranges are 10- or 20-cell chunk speeds.

| gamma | N | early v | early chunk range | late v | late chunk range |
|---|---|---|---|---|---|
| 0 | 160 | 0.5730 | 0.5679..0.5772 | 0.5878 | 0.5828..0.5946 |
| 0 | 320 | 0.5898 | 0.5719..0.6046 | 0.6342 | 0.6336..0.6347 |
| 0 | 640 | 0.6056 | 0.5678..0.6323 | 0.6354 | 0.6351..0.6355 |
| 0 | 1280 | 0.6274 | 0.5587..0.6355 | 0.6356 | 0.6355..0.6357 |
| 0.16 | 160 | 0.6191 | 0.6191..0.6194 | 0.6191 | 0.6190..0.6192 |
| 0.16 | 320 | 0.6191 | 0.6191..0.6192 | 0.6191 | 0.6191..0.6192 |
| 0.16 | 640 | 0.6191 | 0.6191..0.6192 | 0.6191 | 0.6191..0.6192 |

Damped (gamma = 0.16): ballistic at 0.6191 from cell 10 on. Hit times are identical for N = 160, 320, 640
(cells 0..70: 7.28 40.76 74.66 108.58 142.50 176.42 210.34 244.26) and for tolerances 1e-8 and 1e-12
(40.755, 210.337, 495.261 at cells 10, 60, 144). Ten-cell intervals 33.904..33.924.

Conservative (gamma = 0): not one speed. The front moves irregularly, then locks onto a faster regular mode.
N = 1280 at tolerance 1e-12, v by window of cells (10-cell chunk range): 10-100: 0.5868 (0.5658..0.6126);
100-200: 0.6313 (0.6162..0.6347); 200-300: 0.6353 (0.6352..0.6356); 300-400: 0.6355 (0.6354..0.6357);
400-500: 0.6356 (0.6355..0.6357); 500-576: 0.6356 (0.6354..0.6357).

The irregular stage is sensitive to round-off. The hit time at cell 10 is 41.604 in every run; at cell 60 it is
221.737 / 220.159 / 221.507 for tolerances 1e-8 / 1e-10 / 1e-12 (N = 320), and five runs with I0 changed by
k * 1e-9 give 226.6, 232.2, 249.7, 231.8, 226.7. The cell where the front locks varies: 160, 120, 70, 50, 120 in
that ensemble; 100 and 150 on N = 1280 at tolerances 1e-10 and 1e-12; not locked by cell 144 on N = 320 at
1e-12. Mean speed before locking: 0.52 to 0.61. Hit times beyond about cell 20 are not reproducible quantities
at gamma = 0; the locked speed 0.6356 is.

Is it a linear precursor? No. Both speeds are 2.6 times the largest group speed of the dressed linear lattice
(0.2409) and below the bare field's 0.7298. Crossings of a^2 at levels 1e-12 and 1e-6 move at the front speed.

## (c) Self-sustaining or decaying

Peak |a| within 15 time units of the matter crossing, in seven distance bins. gamma 0, N 1280, cells 10-86
to 467-544: 2.765, 2.802, 2.796, 2.796, 2.796, 2.797, 2.797. gamma 0.16, N 640, cells 10-47 to 234-272:
2.657, then 2.656 six times. Peak excited population 0.985..0.989 in every bin. No decay with distance.

State left behind, time mean over 40..140 time units after the front passes, per cell (field kinetic, field
potential, bare matter, interaction, total; populations u, v, w; rms a). gamma 0, cells 467-544: 0.387, 3.647,
2.205, -6.555, -0.317; 0.246, 0.458, 0.296; 1.864. gamma 0.16, cells 234-272: 0.003, 4.137, 2.533, -8.280,
-1.607; 0.140, 0.513, 0.347; 1.985.
The matter does not return to cold rock. In the damped wake (N = 640, end of run) a keeps one sign over cells
10..160 with |a| in [1.976, 2.007] and excited population 0.736..0.979 (static well: a_* = 2.0669, populations
0.108, 0.531, 0.360; residual |F| 1.7e-2). In the conservative wake a does not settle in one well: the
cell-to-cell rms of its time mean is 1.2 to 1.5 against rms a of 1.7 to 1.9.

Energy per cell swept (difference of ring totals between two front positions, divided by cells swept).
gamma 0, front from cell 128 to 512: field gains 3.064 (kinetic 0.296, potential 2.768); matter plus
interaction lose 3.064 (bare +2.004, interaction -5.068). gamma 0.16, front from cell 64 to 256: field gains
4.156 (all potential), bath receives 1.618, matter plus interaction lose 5.773 (bare +2.519, interaction -8.293).
That is the measurable meaning of "exothermic"; bare matter energy rises, the release is interaction energy.
Static well depth for comparison: dx |V_*| = 1.857 per cell. Bath total on N = 160 at t = 240: 214.42.
Threshold by bisection (N = 96, T = 300, ignition = cell 20 crosses matter level 0.3): I0 in 0.0941..0.0944 at
gamma 0 (H(0) = 1.66 dx V_bar) and 0.1431..0.1438 at gamma 0.16 (3.85 dx V_bar). Just below, no cell ever
crosses; max |a| is 0.208 and 0.220, and for t in [250, 300] it is 0.042 and 1e-4. The rigorous trapping bound
H(0) < dx V_bar is I0 < 0.0733, below both. I0 = 0.035: max |a| 0.0612 and 0.0420.

## (d) Wrap-around
Every fit ends at 0.9h or earlier; the fronts meet at cell h = N/2. At gamma = 0.16 hit times at cells 0..70
agree across N = 160..640 to all printed digits. At gamma = 0 they agree to cell 20, then differ because of (b).

## (e) Spark shape, crossing level, cell size, damping

Crossing level: late-window speed is 0.6356 (gamma 0) and 0.6191 (gamma 0.16) for matter levels 0.01 to 0.9
and light levels 1e-6 to 3 (light 1e-12 at gamma 0: 0.6355).
Spark shape (N = 320, late window cells 80..144). gamma 0.16: 0.6191 for every igniting spark. gamma 0:
F kick 0.22 in one cell 0.6342; F kick 0.60: 0.6349; F kick 2.00: 0.6340; Gaussian F kick (amplitude 0.15,
sigma 3 cells) 0.6356, locked from cell 10; a displaced to 1.0 in one cell 0.6350; one well in (u+v)/sqrt2
with zero field 0.6345. Three cells placed exactly in the polarised well produce no front at either gamma
(a changes by 1e-7): cells interact only through the field's kinetic term, so a polarised domain at rest next
to cold rock is an equilibrium. The front is driven by motion, not by the energy difference alone.

Cell size (dx sets the density of wells, so it is a model parameter, not a resolution; I0 = 0.6, N = 320),
late v at gamma 0 / gamma 0.16: dx 2.05: 0.5356 (early 0.5038) / 0.6173; dx 2.2: 0.6101 / 0.5868; dx 2.4:
0.5410 / 0.4904; dx 2.8: no front (9 cells cross / 1 cell crosses) although dx V_* = -0.755 < 0 there.
Damping (dx = 2.1): gamma 0.01: 0.5804, still irregular (chunks 0.5676..0.5941); 0.04: 0.6320; 0.32: 0.5976
for I0 = 0.22 and 2.0; 0.64: no ignition at I0 = 0.22, 0.5431 at I0 = 2.0; gamma 2.0, I0 = 2.0: 110 of 145
cells crossed by t = 700 (slow or stalled: not determined).

## Comparison with the two earlier passes

First pass: "a steady detonation into stable rock remains unproved" was about the two-level chain; for the
three-level chain it is still unproved, with numerical evidence only. Second pass and the note:

- Agree: static potential numbers; H(0) values; sub-threshold maxima 0.0611 / 0.0419 (here 0.0612 / 0.0420);
  damped speed 0.6190 (here 0.6191); ten-cell interval 33.93 +- 0.01 (here 33.90..33.92); bath 214.4 at t = 240;
  damped wake at t = 240 on N = 160 (note: a = 1.99, population 0.65-0.96; here cells 0..50 have |a| in
  [1.851, 2.048], population 0.621..0.977).
- The damped hit-time table is the dt = 0.04 Strang result, off by up to 0.15 from converged values
  (40.80, 74.73, 108.67, 142.61, 176.55, 210.49 versus 40.75, 74.66, 108.58, 142.50, 176.42, 210.34).
- The conservative hit-time table (5.31, 41.66, 76.96, 113.05, 149.80, 185.69, 222.60) is not converged. The
  repository integrator itself gives 78.56, 77.91, 78.01 at cell 20 and 220.68, 220.31, 221.83 at cell 60 for
  dt = 0.02, 0.005, 0.00125. "Verified against dt = 0.02" does not hold beyond cell 10.
- Conservative energy error at dt = 0.04: the note says about 0.06; max |H(t) - H(0)| measured with the
  repository integrator is 0.28 (0.078 at dt = 0.02, 0.0004 at dt = 0.00125).
- Conservative speed "about 0.58" is the irregular early stage on a ring too short to show the locked mode.
  The asymptotic speed is 0.6356.
- "Below the 0.6951 free group bound": the free lattice maximum group speed is 0.7298.
- "The latent potential drop stays trapped behind the front" (gamma 0): the conservative wake holds total
  energy -0.32 per cell in the measured window, not -1.857, and a does not sit in one well.
- The test `test_ladder_strang_order_and_bistable_nucleation` asserts that all 48 cells cross and that hit
  times are monotone and symmetric near the spark. It asserts no speed and no steadiness.

## Verdict
- Linearly stable rock: true (w modes neutral, not damped).
- A super-threshold spark makes a front that is not a linear precursor, does not decay over 544 cells, leaves
  the matter polarised and moves interaction energy into the field: true.
- gamma = 0.16: steady front at 0.6191, independent of ring size, tolerance, spark shape and crossing level.
  0.619 belongs to dx = 2.1 and gamma = 0.16 only (0.49..0.62 over dx, 0.54..0.63 over gamma).
- gamma = 0: irregular stage of 50 to 160 cells, then locked speed 0.6356 with an irregular wake; not a
  steady travelling profile. "Steady front into stable rock": numerical for the damped chain, unproved.

Not done: a direct solve for a travelling profile a(j, t) = A(j - ct) with cold rock ahead (existence, and c
without time integration); the gamma = 0 locked mode beyond 576 cells; the propagation-failure boundary in dx
between 2.4 and 2.8; the gamma = 2 case; any other (m, e, d, f).
