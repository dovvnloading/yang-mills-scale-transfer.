import YangMillsScaleTransfer.WilsonControl

/-! Finite incidence hypotheses and exact constants for the single-link
conditional-variance calculation. The conditional probability law,
spherical integrals and asymptotic arguments are handwritten. -/
namespace YangMillsScaleTransfer.ConditionalVariance
open WilsonControl

def multiplicity (e : Link) (es : List Link) : Nat :=
  (es.filter (fun f => f == e)).length

def sixLinearStaples (e : Link) : Bool :=
  let ps := incident e
  ps.length == 6 && ps.eraseDups.length == 6 &&
    ps.all (fun p => multiplicity e (edges p) == 1)

theorem wilson_hidden_single_link :
    multiplicity right0 W = 1 ∧
    coarseExteriorLink right0 = false ∧
    coarsePathLink right0 = true ∧
    sixLinearStaples right0 = true := by decide

def validUnretained (es : List Link) (e : Link) : Bool :=
  !(coarsePathLink e) && multiplicity e es == 1 && sixLinearStaples e

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem each_detour_has_six_linear_staples :
    detourCases.all (fun jk =>
      let es := loopLinks jk
      es.any (validUnretained es)) = true := by decide

-- Exact arithmetic of the conservative probability and separation bounds.
theorem interval_one_mass_denominator : (16 : Nat) * 8 * 4 * 4 = 2048 := by decide
theorem interval_two_mass_denominator : (16 : Nat) * 4 * 2 * 4 = 512 := by decide
theorem radial_bound_denominator : (2048 : Nat) * 512 * 4^2 = 2^24 := by decide
theorem tangent_bound_denominator : (512 : Nat) * 6 = 3072 := by decide
theorem common_denominator : (3072 : Nat) ≤ 2^24 := by decide

-- Gamma(3/2, 1) second central moment:
-- 15/4 − (3/2)^2 = 3/2; sharp local leading constant (3/2)/6² = 1/24.
theorem gamma_variance_arithmetic : (15 : Nat) = 3^2 + 2*3 := by decide
theorem sharp_local_coefficient : (3 : Nat) * 24 = 2 * 6^2 := by decide

end YangMillsScaleTransfer.ConditionalVariance
