import YangMillsScaleTransfer.ConditionalVariance

/-! Finite checks for the reflected plaquette source array and oriented
loop replacement. The probability and partition arguments remain handwritten. -/
namespace YangMillsScaleTransfer.WeakVarianceWindow
open WilsonControl

def reflectPositions (w : Nat) (active : Bool) (xs : List Nat) : List Nat :=
  xs ++ xs.map (fun x => 2*w - x - (if active then 1 else 0))

def positions (k : Nat) (active : Bool) : List Nat :=
  (List.range k).foldl (fun xs i => reflectPositions (2^(i+1)) active xs)
    [if active then 0 else 1]

def tileCondition (k : Nat) (active : Bool) : Bool :=
  let xs := positions k active
  let tiles := xs.map (fun x => x / 2)
  let n := 2^(k+1)
  xs.length == 2^k && tiles.eraseDups.length == xs.length &&
    xs.all (fun x => x < n && (active || x % 2 == 1))

theorem dyadic_axis_fixtures :
    [3,4,5,6].all (fun k => tileCondition k true && tileCondition k false) = true := by decide

def perRetained (n : Nat) : Nat := 4*n^4 - (n^4-1)
def openRetained (n : Nat) : Nat := 4*(n-1)*n^3 - (n^4-1)

theorem retained_gap (n : Nat) (h : 2 ≤ n) :
    perRetained n - openRetained n = 4*n^3 := by
  unfold perRetained openRetained
  have hp : n^4 = n*n^3 := by rw [Nat.pow_succ']
  have hpos : 0 < n^3 := Nat.pow_pos (by omega)
  have hbig : 2*n^3 ≤ n^4 := by
    rw [hp]
    exact Nat.mul_le_mul_right _ h
  have hrel : 4*(n-1)*n^3 = 4*n^4 - 4*n^3 := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_sub_right_distrib]
    simp [Nat.mul_assoc, ← hp]
  rw [hrel]
  omega

theorem source_count_16 : (16/2 : Nat)^4 = 4096 := by decide
theorem boundary_exponent_constant : (3 : Nat) * 4 * 16 = 2*96 := by decide
theorem per_link_energy_factor : (4 : Nat) * 6 = 24 := by decide
theorem lower_partition_constant : (64 : Nat) * 25 * 5 = 8000 := by decide

def replaceForward (os : List OrientedLink) (e : Link) (j : Nat) :
    List OrientedLink :=
  os.flatMap (fun o => if o.e == e && o.positive then negDetour e j else [o])

def outerWord : List OrientedLink :=
  [forward (lk 0 0 0 0 0), forward (lk 1 0 0 0 0), forward right0, forward right1,
   backward (lk 1 2 0 0 0), backward (lk 0 2 0 0 0),
   backward (lk 0 1 0 0 1), backward (lk 0 0 0 0 1)]

theorem outer_replacement_words :
    detourCases.all (fun (j,k) =>
      replaceForward (replaceForward outerWord right0 j) right1 k ==
      detourWord j k) = true := by decide

def firstStrip : List OrientedLink := detourLoop (0,0)

theorem first_strip_is_H :
    oddEdges (firstStrip.map OrientedLink.e ++ H) = [] ∧
    firstStrip.length = H.length := by decide

theorem strip_contracts_after_two_more_detours :
    reduceWord (replaceForward (replaceForward firstStrip (lk 1 0 0 0 1) 0)
                               (lk 1 1 0 0 1) 0) = [] := by decide

end YangMillsScaleTransfer.WeakVarianceWindow
