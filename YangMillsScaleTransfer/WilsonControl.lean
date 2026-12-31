/-!
Finite certificate for a particular four-dimensional periodic lattice geometry.
This checks combinatorics and degree-two quaternion quadrature arithmetic only;
it does not formalize Wilson measures, conditional expectations or analytic limits.
-/
namespace YangMillsScaleTransfer.WilsonControl

structure Point where
  x : Nat
  y : Nat
  z : Nat
  t : Nat
  deriving DecidableEq, BEq, Repr

structure Link where
  p : Point
  d : Nat
  deriving DecidableEq, BEq, Repr

structure Plaquette where
  p : Point
  a : Nat
  b : Nat
  deriving DecidableEq, BEq, Repr

def side : Nat := 16

def coord (p : Point) (d : Nat) : Nat :=
  match d with
  | 0 => p.x
  | 1 => p.y
  | 2 => p.z
  | _ => p.t

def shift (p : Point) (d s : Nat) : Point :=
  match d with
  | 0 => { p with x := (p.x + s) % side }
  | 1 => { p with y := (p.y + s) % side }
  | 2 => { p with z := (p.z + s) % side }
  | _ => { p with t := (p.t + s) % side }

def lk (x y z t d : Nat) : Link := ⟨⟨x,y,z,t⟩,d⟩

def dirs : List Nat := [0,1,2,3]

/-- Cube of side four, at origin (2,0,0,0); links assigned by tail. -/
def fineInterior (p : Point) : Bool :=
  decide (((p.x + side - 2) % side < 4) ∧ p.y < 4 ∧ p.z < 4 ∧ p.t < 4)

/-- A link is in an untouched length-two path iff its transverse coordinates
are even and neither constituent of that path lies in the fine cube. -/
def coarseExteriorLink (e : Link) : Bool :=
  let aligned := dirs.all (fun j => j == e.d || coord e.p j % 2 == 0)
  let start := shift e.p e.d (side - coord e.p e.d % 2)
  aligned && !(fineInterior start) && !(fineInterior (shift start e.d 1))

def edges (p : Plaquette) : List Link :=
  [⟨p.p,p.a⟩, ⟨shift p.p p.a 1,p.b⟩, ⟨shift p.p p.b 1,p.a⟩, ⟨p.p,p.b⟩]

/-- All six elementary plaquettes incident to one positive directed link. -/
def incident (e : Link) : List Plaquette :=
  (dirs.filter (fun j => j != e.d)).flatMap (fun j =>
    [⟨e.p, min j e.d, max j e.d⟩,
     ⟨shift e.p j (side-1), min j e.d, max j e.d⟩])

def W : List Link :=
  [lk 0 0 0 0 0, lk 1 0 0 0 0, lk 2 0 0 0 1, lk 2 1 0 0 1,
   lk 0 2 0 0 0, lk 1 2 0 0 0, lk 0 0 0 0 1, lk 0 1 0 0 1]

def H : List Link :=
  [lk 0 0 0 0 0, lk 1 0 0 0 1, lk 1 1 0 0 1,
   lk 0 2 0 0 0, lk 0 0 0 0 1, lk 0 1 0 0 1]

def right0 : Link := lk 2 0 0 0 1
def right1 : Link := lk 2 1 0 0 1

def candidates : List (Plaquette × Plaquette) :=
  (incident right0).flatMap (fun p => (incident right1).map (fun q => (p,q)))

/-- Mod-two occurrence support. SU(2) fundamental traces change sign
when exactly one constituent link is multiplied by the central -I. -/
def oddEdges (es : List Link) : List Link :=
  es.foldl (fun acc e => if acc.contains e then acc.erase e else e :: acc) []

def jointOK (pq : Plaquette × Plaquette) : Bool :=
  (oddEdges (W ++ H ++ edges pq.1 ++ edges pq.2)).isEmpty

def conditionalOK (pq : Plaquette × Plaquette) : Bool :=
  (oddEdges (W ++ edges pq.1 ++ edges pq.2)).all coarseExteriorLink

theorem exterior_witness : H.all (fun e => !(fineInterior e.p)) = true := by decide

theorem missing_links : W.filter (fun e => !(coarseExteriorLink e)) = [right0,right1] := by decide

theorem distinct_missing_links : right0 ≠ right1 := by decide

theorem no_single_plaquette_covers_both :
    (incident right0).all (fun p => !( (edges p).contains right1)) = true := by decide

theorem candidate_count : candidates.length = 36 := by decide

theorem conditional_second_order_vanishes :
    candidates.filter conditionalOK = [] := by decide

theorem unique_joint_pair :
    candidates.filter jointOK =
      [(⟨⟨1,0,0,0⟩,0,1⟩,⟨⟨1,1,0,0⟩,0,1⟩)] := by decide

/-- Local integration region for the conditional numerator. Every link is
outside untouched coarse paths. -/
def adjacentSupport : List Link :=
  ((incident right0 ++ incident right1).flatMap edges).eraseDups

def localC : List Link :=
  adjacentSupport.filter (fun e => !(coarseExteriorLink e))

def patchSupport : List Link :=
  ([0,1].flatMap fun x => [0,1].flatMap fun y =>
    edges ⟨⟨x,y,0,0⟩,0,1⟩).eraseDups

/-- Local integration region for the joint moment; includes the full patch. -/
def localJ : List Link := (adjacentSupport ++ W ++ H ++ patchSupport).eraseDups

def affected (es : List Link) : List Plaquette :=
  (es.flatMap incident).eraseDups

theorem c_region_is_hidden :
    localC.all (fun e => !(coarseExteriorLink e)) = true := by decide

theorem c_region_covers_missing :
    localC.contains right0 && localC.contains right1 = true := by decide

theorem joint_region_covers_loops :
    (W ++ H ++ patchSupport).all localJ.contains = true := by decide

theorem local_c_count : localC.length = 26 := by decide
theorem local_j_count : localJ.length = 37 := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem local_c_plaquettes : (affected localC).length = 108 := by decide
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem local_j_plaquettes : (affected localJ).length = 144 := by decide

/-- Verify parity cancellation using only the conditional integration set,
not by integrating the entire torus. -/
def conditionalLocalOK (pq : Plaquette × Plaquette) : Bool :=
  !(oddEdges (W ++ edges pq.1 ++ edges pq.2)).any localC.contains

def jointLocalOK (pq : Plaquette × Plaquette) : Bool :=
  !(oddEdges (W ++ H ++ edges pq.1 ++ edges pq.2)).any localJ.contains

theorem local_conditional_cancellation :
    candidates.filter conditionalLocalOK = [] := by decide

theorem local_unique_joint_pair :
    candidates.filter jointLocalOK =
       [(⟨⟨1,0,0,0⟩,0,1⟩,⟨⟨1,1,0,0⟩,0,1⟩)] := by decide

/-- Signed coordinate quaternion points. Their first and second moments
agree with uniform measure on the unit 3-sphere; the finite sums below
are exact. The measure-equivalence argument is presently informal. -/
structure Quaternion where
  r : Int
  i : Int
  j : Int
  k : Int
  deriving DecidableEq, Repr

def mul (p q : Quaternion) : Quaternion :=
  ⟨p.r*q.r-p.i*q.i-p.j*q.j-p.k*q.k,
   p.r*q.i+p.i*q.r+p.j*q.k-p.k*q.j,
   p.r*q.j-p.i*q.k+p.j*q.r+p.k*q.i,
   p.r*q.k+p.i*q.j-p.j*q.i+p.k*q.r⟩

def units : List Quaternion :=
  [⟨1,0,0,0⟩,⟨-1,0,0,0⟩,⟨0,1,0,0⟩,⟨0,-1,0,0⟩,
   ⟨0,0,1,0⟩,⟨0,0,-1,0⟩,⟨0,0,0,1⟩,⟨0,0,0,-1⟩]

def sum4 (f : Quaternion → Quaternion → Quaternion → Quaternion → Int) : Int :=
  (units.map fun a => (units.map fun b => (units.map fun c =>
    (units.map fun d => f a b c d).sum).sum).sum).sum

def outer (a b c d : Quaternion) : Int := (mul (mul (mul c a) d) b).r

def strip (a b : Quaternion) : Int := (mul a b).r

def momentNumerator : Int := sum4 (fun a b c d => outer a b c d * strip a b * c.r * d.r)
def outerVarianceNumerator : Int := sum4 (fun a b c d => outer a b c d * outer a b c d)
def stripVarianceNumerator : Int := sum4 (fun a b _ _ => strip a b * strip a b)

-- No native evaluation: the kernel checks these finite arithmetic certificates.
set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem exact_joint_moment : momentNumerator = 64 := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem exact_outer_second_moment : outerVarianceNumerator = 1024 := by decide

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem exact_strip_second_moment : stripVarianceNumerator = 1024 := by decide

theorem quadrature_denominator : units.length ^ 4 = 4096 := by decide

-- Numerical constants as integer cross-multiplications, rather than floats.
theorem moment_fraction : (64 : Nat) * 64 = 4096 := by decide
theorem leading_projection_fraction :
    (64 : Nat)^2 = 16*256 := by decide

end YangMillsScaleTransfer.WilsonControl

