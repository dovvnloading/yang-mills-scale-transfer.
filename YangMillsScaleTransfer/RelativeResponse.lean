import YangMillsScaleTransfer.WilsonControl

/-! Discrete premises and exact rational response arithmetic for the local
relative-cube calculation. The complete 943-equation residual is independently
checked by the pure Python certificate verifier; no Lean claim is made for it.
The probability and relative Laplace argument is handwritten. -/
namespace YangMillsScaleTransfer.RelativeResponse
open WilsonControl

def cubeLinks : List Link :=
  [2,3,4,5].flatMap (fun x => dirs.flatMap (fun y =>
    dirs.flatMap (fun z => dirs.flatMap (fun t =>
      dirs.map (fun d => lk x y z t d)))))

def relativeTree (e : Link) : Bool :=
  decide (e.d = 0 ∧ 2 ≤ e.p.x ∧ e.p.x ≤ 4 ∧
    1 ≤ e.p.y ∧ e.p.y ≤ 3 ∧
    1 ≤ e.p.z ∧ e.p.z ≤ 3 ∧
    1 ≤ e.p.t ∧ e.p.t ≤ 3)

def exteriorEdge : Link := lk 1 0 0 0 1

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem relative_counts :
    cubeLinks.length = 1024 ∧
    (cubeLinks.filter relativeTree).length = 81 ∧
    (cubeLinks.filter (fun e => !(relativeTree e))).length = 943 := by decide

theorem exterior_unretained :
    fineInterior exteriorEdge.p = false ∧ coarsePathLink exteriorEdge = false ∧
    W.contains exteriorEdge = false := by decide

theorem right_links_free :
    cubeLinks.contains right0 = true ∧ cubeLinks.contains right1 = true ∧
    relativeTree right0 = false ∧ relativeTree right1 = false := by decide

/-- Exact arithmetic on the two entries of the independently verified
rational response vector. -/
def den : Int := 1068179601720201949772920819579622893999714920623471135065121381662055527890228
def response0 : Int := -240128510198691643594875100794366495717992676438368024221825798429967482587904
def response1 : Int := 19045988787264627816842183367292067507256281757311068816111654039359400968768
def numerator : Int := -(response0 + response1)

theorem rational_response_numerator :
    numerator = 221082521411427015778032917427074428210736394681056955405714144390608081619136 := by decide

theorem rational_response_gt_one_fifth :
    den > 0 ∧ 5*numerator > den := by decide

-- η=(3/2)a⁴/s² > 1/15000, since a>1/5 and s≤6.
theorem eta_denominator : (2 : Nat) * 5^4 * 6^2 = 3 * 15000 := by decide

end YangMillsScaleTransfer.RelativeResponse
