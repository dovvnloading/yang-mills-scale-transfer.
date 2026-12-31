import YangMillsScaleTransfer.WilsonControl

/-! Exact finite path-reordering certificate for a length-two block.
The geometric metric estimate, Gaussian covariance result and buffered
conditional split are derived separately; no measure-theoretic proof in Lean. -/
namespace YangMillsScaleTransfer.FibreGeometry
open WilsonControl

structure Pattern where
  p : Point
  d : Nat
  swaps : List Nat
  deriving DecidableEq, BEq, Repr

def origin : Point := ⟨0,0,0,0⟩

def startSteps (r : Pattern) : List Nat :=
  (dirs.filter (fun j => coord r.p j == 1)) ++ [r.d]

def targetSteps (r : Pattern) : List Nat :=
  if coord r.p r.d == 1 then
    [r.d,r.d] ++ dirs.filter (fun j => j != r.d && coord r.p j == 1)
  else dirs.filter (fun j => j == r.d || coord r.p j == 1)

def prefixPoint (ds : List Nat) : Point :=
  ds.foldl (fun p d => shift p d 1) origin

/-- Swap adjacent, distinct steps. Record the actual supporting elementary plaquette. -/
def swapStep (ds : List Nat) (i : Nat) : Option (List Nat × Plaquette) :=
  match ds.drop i with
  | a :: b :: rest =>
    if a == b then none else
      let pre := ds.take i
      some (pre ++ [b,a] ++ rest, ⟨prefixPoint pre,min a b,max a b⟩)
  | _ => none

def execute (r : Pattern) : Option (List Nat × List Plaquette) :=
  r.swaps.foldl (fun st i => do
    let (ds,ps) ← st
    let (next,p) ← swapStep ds i
    pure (next,p::ps)) (some (startSteps r,[]))

def patterns : List Pattern := [
  ⟨⟨0,0,0,0⟩,0,[]⟩,
  ⟨⟨0,0,0,0⟩,1,[]⟩,
  ⟨⟨0,0,0,0⟩,2,[]⟩,
  ⟨⟨0,0,0,0⟩,3,[]⟩,
  ⟨⟨1,0,0,0⟩,0,[]⟩,
  ⟨⟨1,0,0,0⟩,1,[]⟩,
  ⟨⟨1,0,0,0⟩,2,[]⟩,
  ⟨⟨1,0,0,0⟩,3,[]⟩,
  ⟨⟨0,1,0,0⟩,0,[0]⟩,
  ⟨⟨0,1,0,0⟩,1,[]⟩,
  ⟨⟨0,1,0,0⟩,2,[]⟩,
  ⟨⟨0,1,0,0⟩,3,[]⟩,
  ⟨⟨1,1,0,0⟩,0,[1]⟩,
  ⟨⟨1,1,0,0⟩,1,[0,1]⟩,
  ⟨⟨1,1,0,0⟩,2,[]⟩,
  ⟨⟨1,1,0,0⟩,3,[]⟩,
  ⟨⟨0,0,1,0⟩,0,[0]⟩,
  ⟨⟨0,0,1,0⟩,1,[0]⟩,
  ⟨⟨0,0,1,0⟩,2,[]⟩,
  ⟨⟨0,0,1,0⟩,3,[]⟩,
  ⟨⟨1,0,1,0⟩,0,[1]⟩,
  ⟨⟨1,0,1,0⟩,1,[1]⟩,
  ⟨⟨1,0,1,0⟩,2,[0,1]⟩,
  ⟨⟨1,0,1,0⟩,3,[]⟩,
  ⟨⟨0,1,1,0⟩,0,[1,0]⟩,
  ⟨⟨0,1,1,0⟩,1,[1]⟩,
  ⟨⟨0,1,1,0⟩,2,[0,1]⟩,
  ⟨⟨0,1,1,0⟩,3,[]⟩,
  ⟨⟨1,1,1,0⟩,0,[2,1]⟩,
  ⟨⟨1,1,1,0⟩,1,[0,2,1]⟩,
  ⟨⟨1,1,1,0⟩,2,[1,0,2,1]⟩,
  ⟨⟨1,1,1,0⟩,3,[]⟩,
  ⟨⟨0,0,0,1⟩,0,[0]⟩,
  ⟨⟨0,0,0,1⟩,1,[0]⟩,
  ⟨⟨0,0,0,1⟩,2,[0]⟩,
  ⟨⟨0,0,0,1⟩,3,[]⟩,
  ⟨⟨1,0,0,1⟩,0,[1]⟩,
  ⟨⟨1,0,0,1⟩,1,[1]⟩,
  ⟨⟨1,0,0,1⟩,2,[1]⟩,
  ⟨⟨1,0,0,1⟩,3,[0,1]⟩,
  ⟨⟨0,1,0,1⟩,0,[1,0]⟩,
  ⟨⟨0,1,0,1⟩,1,[1]⟩,
  ⟨⟨0,1,0,1⟩,2,[1]⟩,
  ⟨⟨0,1,0,1⟩,3,[0,1]⟩,
  ⟨⟨1,1,0,1⟩,0,[2,1]⟩,
  ⟨⟨1,1,0,1⟩,1,[0,2,1]⟩,
  ⟨⟨1,1,0,1⟩,2,[2]⟩,
  ⟨⟨1,1,0,1⟩,3,[1,0,2,1]⟩,
  ⟨⟨0,0,1,1⟩,0,[1,0]⟩,
  ⟨⟨0,0,1,1⟩,1,[1,0]⟩,
  ⟨⟨0,0,1,1⟩,2,[1]⟩,
  ⟨⟨0,0,1,1⟩,3,[0,1]⟩,
  ⟨⟨1,0,1,1⟩,0,[2,1]⟩,
  ⟨⟨1,0,1,1⟩,1,[2,1]⟩,
  ⟨⟨1,0,1,1⟩,2,[0,2,1]⟩,
  ⟨⟨1,0,1,1⟩,3,[1,0,2,1]⟩,
  ⟨⟨0,1,1,1⟩,0,[2,1,0]⟩,
  ⟨⟨0,1,1,1⟩,1,[2,1]⟩,
  ⟨⟨0,1,1,1⟩,2,[0,2,1]⟩,
  ⟨⟨0,1,1,1⟩,3,[1,0,2,1]⟩,
  ⟨⟨1,1,1,1⟩,0,[3,2,1]⟩,
  ⟨⟨1,1,1,1⟩,1,[0,3,2,1]⟩,
  ⟨⟨1,1,1,1⟩,2,[1,0,3,2,1]⟩,
  ⟨⟨1,1,1,1⟩,3,[2,1,0,3,2,1]⟩
]

def successful (r : Pattern) : Bool :=
  match execute r with
  | none => false
  | some (ds,ps) => ds == targetSteps r && ps.length == r.swaps.length

theorem complete_patterns :
    patterns.length = 64 ∧
    (patterns.map (fun r => (r.p,r.d))).eraseDups.length = 64 := by decide

theorem all_paths_reorder : patterns.all successful = true := by decide
theorem maximum_six_swaps : patterns.all (fun r => r.swaps.length ≤ 6) = true := by decide

def parity (p : Point) : Point := ⟨p.x%2,p.y%2,p.z%2,p.t%2⟩
def allParities : List Point :=
  [0,1].flatMap (fun x => [0,1].flatMap (fun y =>
    [0,1].flatMap (fun z => [0,1].map (fun t => ⟨x,y,z,t⟩))))

def planes : List (Nat × Nat) :=
  dirs.flatMap (fun a => (dirs.filter (fun b => a < b)).map (fun b => (a,b)))

theorem all_domains_covered :
    allParities.all (fun p => dirs.all (fun d =>
      patterns.any (fun r => r.p == p && r.d == d))) = true := by decide

def weightedPatterns : List (Plaquette × Nat) :=
  patterns.flatMap (fun r =>
    match execute r with
    | none => []
    | some (_,ps) => ps.map (fun p => (p,r.swaps.length)))

def weight (p : Point) (ab : Nat × Nat) : Nat :=
  ((weightedPatterns.filter (fun (q,_) =>
    parity q.p == p && q.a == ab.1 && q.b == ab.2)).map Prod.snd).sum

theorem total_swap_count : weightedPatterns.length = 96 := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem weighted_overlap_bound :
    allParities.all (fun p => planes.all (fun ab => weight p ab ≤ 20)) = true := by decide

theorem weighted_overlap_attained : weight origin (0,1) = 20 := by decide

-- In each 16-site block, 64 edges minus 15 tree edges minus 4 straight
-- path constraints leave 45 free additive fiber coordinates.
theorem free_coordinate_count : (64 : Nat) - 15 - 4 = 45 := by decide
theorem upper_curl_bound : (4 : Nat) * 6 = 24 := by decide
theorem condition_number_bound : (20 : Nat) * 24 = 480 := by decide
-- For spectrum [1/20,24], optimal scalar inverse step 40/481
-- gives contraction 479/481 and tail prefactor 20.
theorem neumann_left_endpoint : (481 : Nat) - 40/20 = 479 := by decide
theorem neumann_right_endpoint : (40 : Nat) * 24 - 481 = 479 := by decide
theorem neumann_tail_prefactor : (20 : Nat) * (481 - 479) = 40 := by decide

-- The support of each local quadratic curl row has tails in a unit cell.
theorem shared_plaquette_locality :
    planes.all (fun (a,b) =>
      (edges ⟨origin,a,b⟩).all (fun e => dirs.all (fun j => coord e.p j ≤ 1))) = true := by decide

def collarCount (n : Nat) : Nat := (n+2)^4-n^4
theorem collar_count_fixtures :
    [4,8,16,32].map collarCount = [1040, 5904, 39440, 287760] := by decide

end YangMillsScaleTransfer.FibreGeometry

namespace YangMillsScaleTransfer.FibreGeometry

/-- In shifted fine coordinates, an arbitrary tail in an inner coarse
2-cell is inside the enlarged cube. This covers both link-tail parities
and both fine-origin phases in every coordinate, without fixed-size enumeration.
Periodic reduction can be applied to the represented interval afterward. -/
theorem inner_cell_tail_in_buffer (n r i p w : Nat)
    (hi : i < n) (hp : p ≤ 1) (hw : w ≤ 1) (hr : 1 ≤ r) :
    2*i+p+w+r < 2*n+2*r := by omega

/-- The same tail is at least r-1 sites from either endpoint. -/
theorem inner_cell_tail_margin (n r i p w : Nat)
    (hi : i < n) (hp : p ≤ 1) (hw : w ≤ 1) (hr : 1 ≤ r) :
    r-1 ≤ 2*i+p+w+r ∧ 2*i+p+w+r+(r-1) < 2*n+2*r := by omega

end YangMillsScaleTransfer.FibreGeometry
