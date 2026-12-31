import YangMillsScaleTransfer.LocalDefect

/-! Exact discrete energy-growth and locality ingredients for the
handwritten adaptive defect estimate. No analytic Gibbs measure or
conditional probability is defined in this certificate. -/
namespace YangMillsScaleTransfer.AdaptiveDefect
open WilsonControl FibreGeometry NonlinearFibre

-- 1/40 - 15/2400 - (5/2)/400 - 15/2400 = 1/160.
-- The same calculation without truncating fractional denominators:
-- denominator 1600: 40 - 10 - 10 - 10 = 10.
theorem reset_margin : (40 : Nat) - 10 - 10 - 10 = 10 := by decide
theorem comparison_ball_slack : (50 : Nat)^2 ≥ 2400 := by decide

/-- Every prefix and swapped plaquette is within the local path box
[0,2]^4; we check the actual path edge tails in the table. -/
def pathTailLocal (r : Pattern) : Bool :=
  match execute r, prefixWeights r with
  | some (_,ps), some (_,es) =>
    ps.all (fun p => (edges p).all (fun e => dirs.all (fun j => coord e.p j ≤ 2))) &&
    es.all (fun (e,_) => dirs.all (fun j => coord e.p j ≤ 2))
  | _, _ => false

theorem all_path_tails_local :
    patterns.all pathTailLocal = true := by decide

/-- Discrete shell growth: if each step increases energy by at least
1/2400 of its current value, a run of 2400 steps at least doubles it.
The real-valued argument is the same addition/comparison and remains
handwritten. -/
theorem growth_linear (E : Nat → Nat) (k t : Nat)
    (h : ∀ i, k ≤ i → i < k+t → 2400*E i + E i ≤ 2400*E (i+1)) :
    2400*E k + t*E k ≤ 2400*E (k+t) := by
  induction t with
  | zero => simp
  | succ t ih =>
    have h0 : ∀ i, k ≤ i → i < k+t → 2400*E i + E i ≤ 2400*E (i+1) :=
      fun i a b => h i a (by omega)
    have e0 := ih h0
    have e1 := h (k+t) (by omega) (by omega)
    have em : E k ≤ E (k+t) := by omega
    change 2400*E k + (t+1)*E k ≤ 2400*E (k+t+1)
    rw [Nat.add_mul, Nat.one_mul]
    omega

theorem growth_doubles (E : Nat → Nat) (k : Nat)
    (h : ∀ i, k ≤ i → i < k+2400 → 2400*E i + E i ≤ 2400*E (i+1)) :
    2*E k ≤ E (k+2400) := by
  have hh := growth_linear E k 2400 h
  omega

theorem growth_iterated (E : Nat → Nat) (n : Nat)
    (h : ∀ i, i < 2400*n → 2400*E i + E i ≤ 2400*E (i+1)) :
    2^n * E 0 ≤ E (2400*n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hprev : ∀ i, i < 2400*n → 2400*E i + E i ≤ 2400*E (i+1) :=
      fun i a => h i (by omega)
    have hp := ih hprev
    have hd := growth_doubles E (2400*n) (fun i _ b => h i (by omega))
    rw [Nat.pow_succ, Nat.mul_assoc]
    have hh : 2^n * (2 * E 0) = 2*(2^n * E 0) := by
      simp [Nat.mul_left_comm]
    rw [hh]
    have hn : 2400 * (n+1) = 2400*n+2400 := by omega
    rw [hn]
    omega

theorem width_linear_bound (m : Nat) :
    4*(2400*(128+8*m))+1 ≤ 2^21*(m+1) := by omega

theorem one_plus_le_pow_two (m : Nat) : m+1 ≤ 2^m := by
  induction m with
  | zero => decide
  | succ m ih =>
    rw [Nat.pow_succ]
    omega

theorem radius_exponent_slack (m : Nat) : 88+4*m < 128+6*m := by omega

theorem named_seed_cube_factor : (2 : Nat)*2^4=32 := by decide
theorem tv_score_constant : (160 : Nat)*24^2 = 92160 := by decide
theorem tv_core_neighbour_bound : (4 : Nat)*18 = 72 := by decide
theorem tv_radius_exponent : (2000 : Nat)/400 = 5 := by decide

end YangMillsScaleTransfer.AdaptiveDefect
