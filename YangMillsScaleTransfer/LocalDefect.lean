import YangMillsScaleTransfer.NonlinearFibre

/-! Exact scalar and finite-incidence ingredients for the handwritten
one-link tail and local exceptional-region estimates. These are not
formal statements of conditional probabilities or the mass gap. -/
namespace YangMillsScaleTransfer.LocalDefect
open WilsonControl FibreGeometry

theorem chart_cap_radius_denominator : (2048 : Nat)*32 = 4*16384 := by decide
theorem cap_growth_rate_denominator : (16384 : Nat)^2 = 268435456 := by decide
theorem free_links_per_cell : (4 : Nat)*16-15-4=45 := by decide

-- For sigma, eta <= r/200, sigma+4eta <= r/40.
theorem clean_collar_ratio : (1 : Nat)+4=5 ∧ 5*40=200 := by decide
-- (1/40 - 6/40^2) >= 1/50.
theorem dense_region_energy_gap : ((40 : Nat)-6)*50 ≥ 40^2 := by decide

/-- At most six plaquettes containing an oriented link. This enumerates
all parities and directions; the general periodic count is geometric. -/
theorem incident_six :
    allParities.all (fun p => dirs.all (fun d =>
      (incident ⟨p,d⟩).eraseDups.length == 6)) = true := by decide

-- Each of six plaquettes gives at most three other links.
theorem neighbour_count : (6 : Nat)*3=18 := by decide
theorem connected_walk_factor : (18 : Nat)^2=324 := by decide
theorem geometric_tail_cutoff : (2 : Nat)*324=648 := by decide
-- Four possible edge tails at a site and geometric tail at most twice q.
theorem anchored_union_factor : (4 : Nat)*2=8 := by decide
theorem density_penalty_factor : (2 : Nat)*8=16 := by decide

/-- Fixed tree and pivot ownership in the canonical gauge. -/
def canonicalFree (e : Link) : Bool :=
  let tree := (coord e.p e.d % 2 == 0) &&
    dirs.all (fun j => j ≤ e.d || coord e.p j % 2 == 0)
  let pivot := (coord e.p e.d % 2 == 1) &&
    dirs.all (fun j => j == e.d || coord e.p j % 2 == 0)
  !(tree || pivot)

/-- N=16 embedding of the exact dirty-boundary witness found by
independent mod-two elimination at N=4. -/
def dirtyTarget : Link := lk 0 0 1 1 0
def dirtyExteriorFlips : List Link :=
  [lk 0 0 0 1 0, lk 0 0 1 0 0, lk 0 0 1 1 1,
   lk 0 0 1 1 2, lk 0 0 1 1 3, lk 0 (side-1) 1 1 0]

theorem dirty_target_and_flips_free :
    canonicalFree dirtyTarget = true ∧
    dirtyExteriorFlips.all canonicalFree = true ∧
    dirtyExteriorFlips.contains dirtyTarget = false := by decide

/-- Every incident plaquette has an odd number of fixed exterior
central negatives before the target is flipped, and even afterwards. -/
theorem dirty_boundary_signs :
    (incident dirtyTarget).all (fun p =>
      ((edges p).filter (fun e => dirtyExteriorFlips.contains e)).length % 2 == 1 &&
      ((edges p).filter (fun e => (dirtyTarget::dirtyExteriorFlips).contains e)).length % 2 == 0) = true := by decide

end YangMillsScaleTransfer.LocalDefect
