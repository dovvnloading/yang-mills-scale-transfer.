import YangMillsScaleTransfer.FibreGeometry

/-! Finite prefix-weight certificate and rational scalar bounds for the
handwritten nonlinear Wilson-action Hessian argument. No probability
or analytic Hessian theorem is formalized in this module. -/
namespace YangMillsScaleTransfer.NonlinearFibre
open WilsonControl FibreGeometry

def prefixLinks : Point → List Nat → List Link
  | _, [] => []
  | p, d :: ds => ⟨p,d⟩ :: prefixLinks (shift p d 1) ds

/-- Each adjacent swap uses the preceding path as conjugating prefix.
The weight is number of swaps on the entire path times prefix length. -/
def prefixWeights (r : Pattern) : Option (List Nat × List (Link × Nat)) :=
  r.swaps.foldl (fun st i => do
    let (ds,es) ← st
    let (next,_) ← swapStep ds i
    let pref := ds.take i
    let w := r.swaps.length * pref.length
    pure (next, (prefixLinks origin pref).map (fun e => (e,w)) ++ es))
    (some (startSteps r,[]))

def allPrefixWeights : List (Link × Nat) :=
  patterns.flatMap (fun r =>
    match prefixWeights r with
    | some (_,es) => es
    | none => [])

def prefixWeight (p : Point) (d : Nat) : Nat :=
  ((allPrefixWeights.filter (fun (e,_) => parity e.p == p && e.d == d)).map Prod.snd).sum

theorem prefix_replay_agrees :
    patterns.all (fun r =>
      match prefixWeights r with
      | some (ds,_) => ds == targetSteps r
      | none => false) = true := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem prefix_overlap_85 :
    allParities.all (fun p => dirs.all (fun d => prefixWeight p d ≤ 85)) = true := by decide

theorem prefix_overlap_attained : prefixWeight origin 0 = 85 := by decide

-- Scalar estimates after clearing positive denominators.
-- δ=1/2048, sqrt(85)≤10, 2δ sqrt(85)≤1/64.
theorem prefix_error_small : (85 : Nat) ≤ 10^2 ∧ 2*10*64 ≤ 2048 := by decide
-- (63/64)^2 / 20 - 36/2048 ≥ 1/40, denominator 81920.
theorem action_hessian_lower : (63 : Nat)^2 ≥ 36*40 + 2048 := by decide
-- Upper: 32 + 36/2048 ≤ 33.
theorem action_hessian_upper : (32 : Nat)*2048+36 ≤ 33*2048 := by decide
-- For β≥240, β/40 − 3 ≥ β/80.
theorem haar_penalty_absorbed (beta : Nat) (h : 240 ≤ beta) :
    3*80 ≤ beta := by exact h
theorem restricted_condition_number : (33 : Nat)*80 = 2640 := by decide
theorem cube_geometry_factor : (2640 : Nat)*2^4 = 42240 := by decide
-- At most 18 neighbouring links and weight exponent 1/400.
theorem weighted_hessian_error : (18 : Nat)*33*160 ≤ 400^2 := by decide
-- Four factors, each at most 5a/2, with a=δ/32.
theorem chart_box_collar_slack : (10 : Nat)*2 ≤ 32 := by decide

end YangMillsScaleTransfer.NonlinearFibre
