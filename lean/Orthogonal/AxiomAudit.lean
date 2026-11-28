module

public import Orthogonal.DichronautsContinuum
public import Orthogonal.DiracBlowup
public import Orthogonal.DiracQuantum

/-! # Compile-time axiom checks for the continuum and finite-time theorems -/

/-- info: 'Orthogonal.Dichronauts.strain_null_coordinates' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.strain_null_coordinates

/-- info: 'Orthogonal.Dichronauts.acoustic_null_invariants' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.acoustic_null_invariants

/-- info: 'Orthogonal.Dichronauts.stress_free_plane_no_go' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.stress_free_plane_no_go

/-- info: 'Orthogonal.Dichronauts.sharp_zero_slopes' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.sharp_zero_slopes

/-- info: 'Orthogonal.Dichronauts.sharp_rational_directions' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.sharp_rational_directions

/-- info: 'Orthogonal.Dichronauts.sharp_integer_directions' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.sharp_integer_directions

/-- info: 'Orthogonal.Dichronauts.grain_acoustic_from_energy' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.grain_acoustic_from_energy

/-- info: 'Orthogonal.Dichronauts.prestressed_grained_solid_3d' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.prestressed_grained_solid_3d

/-- info: 'Orthogonal.Dichronauts.passive_damper_roots' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.passive_damper_roots

/-- info: 'Orthogonal.Dichronauts.passive_damper_uv' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.passive_damper_uv

/-- info: 'Orthogonal.Dichronauts.nonpos_prestress_plane_no_go' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.nonpos_prestress_plane_no_go

/-- info: 'Orthogonal.Dichronauts.compressive_ring_prestress' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compressive_ring_prestress

/-- info: 'Orthogonal.Dichronauts.compressive_arch_transverse_buckling' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compressive_arch_transverse_buckling

/-- info: 'Orthogonal.Dichronauts.compact_rotation_subcritical' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compact_rotation_subcritical

/-- info: 'Orthogonal.Dichronauts.compact_rotation_characteristic' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compact_rotation_characteristic

/-- info: 'Orthogonal.Dichronauts.compact_rotation_supercritical_axial' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compact_rotation_supercritical_axial

/-- info: 'Orthogonal.Dichronauts.compact_rotation_supercritical_wedge' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.compact_rotation_supercritical_wedge

/-- info: 'Orthogonal.Dichronauts.pure_transverse_in_wedge' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.pure_transverse_in_wedge

/-- info: 'Orthogonal.Dichronauts.quarter_turn_disjoint_clocks' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dichronauts.quarter_turn_disjoint_clocks

/-- info: 'Orthogonal.Dirac.procaKernel_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.procaKernel_nonneg

/-- info: 'Orthogonal.Dirac.proca_duhamel' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.proca_duhamel

/-- info: 'Orthogonal.Dirac.StokesOn.duhamel' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.StokesOn.duhamel

/-- info: 'Orthogonal.Dirac.StokesOn.spin_invariant' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.StokesOn.spin_invariant

/-- info: 'Orthogonal.Dirac.stokes_barrier_persists' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.stokes_barrier_persists

/-- info: 'Orthogonal.Dirac.stokes_strict_comparison' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.stokes_strict_comparison

/-- info: 'Orthogonal.Dirac.explicit_stokes_blowup' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.explicit_stokes_blowup

/-- info: 'Orthogonal.Dirac.every_mode_stokes_blowup' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.every_mode_stokes_blowup

/-- info: 'Orthogonal.Dirac.displaced_oscillator_completion' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.displaced_oscillator_completion

/-- info: 'Orthogonal.Dirac.fermion_proca_lower_bound' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.fermion_proca_lower_bound

/-- info: 'Orthogonal.Dirac.noncommuting_quantum_counterexample' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.noncommuting_quantum_counterexample

/-- info: 'Orthogonal.Dirac.circular_spinor_currents' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.circular_spinor_currents

/-- info: 'Orthogonal.Dirac.exact_periodic_dirac_proca' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs (whitespace := lax) in
#print axioms Orthogonal.Dirac.exact_periodic_dirac_proca
