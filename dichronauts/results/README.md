# Stored search output for notes/dichronauts-own-force-law.md

Produced on the build host by `dichronauts/greens_crystal_search.py` (numpy 2.5.5, scipy 1.18.1, one thread per process).

- `greens-held_B.json`: `python3 -m dichronauts.greens_crystal_search held B` for B = 0.3, 0.6, 2.0, 4.0, 8.0.
- `greens-stationary_N.json`, N = 0..9: `python3 -m dichronauts.greens_crystal_search stationary A2 B SEED 400` with
  (A2, B) = (1, 0.3), (1, 0.6), (1, 1.8), (1, 4), (0.5, 1.6), (2, 0.5), (0.4, 2.5), (0.7, 0.2), (1.5, 3), (0.3, 0.6)
  and SEED = 100 + N.

In each lattice record `frozen` and `rotating` give the range of Re(omega^2)/c over the sampled wavevectors, the
largest imaginary part relative to the largest modulus, and the two verdicts (`stable_c_plus`: all omega^2 >= 0 and
real for c > 0; `stable_c_minus`: the same after the overall sign change for c < 0).
