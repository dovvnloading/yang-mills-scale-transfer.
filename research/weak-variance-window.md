# Matching variance scale on a growing dyadic Wilson torus

**Status:** candidate handwritten analytic derivation, with a finite Lean geometry/count certificate and independent enumeration. No new claim about the conditional mixed moment or the mass gap. The chessboard/partition method is classical; the purpose is to establish the needed normalization for our particular Wilson witnesses.

## 1. Target and result

Use exactly the previous SU(2) Wilson convention, with fine side N=2^k ≥16, β≥1, normalized trace X(U) and plaquette deficit D_p=1−X(U_p). Let W denote the aligned 2×2 trace and H_jk the nine separate exterior detour traces. Center W against C and each H_jk against C or Q as in [single-link conditional variance](conditional-variance.md).

For a constant A independent of N and β, the candidate upper control is
```
Eβ[D_p²] ≤ A (1 + (log β)/N)² / β²,
Eβ[(W−P_C W)²] ≤ 4⁴ A (1 + (log β)/N)² / β².
```
The analogue for each centered detour trace holds with 6⁴ in place of 4⁴. In conjunction with the single-link lower bound and its large-β coefficient, this gives the **matching Θ(β⁻²) conditional variance scale** for these observables in the joint regime β→∞, N dyadic, N≥max(16,log β). The condition is sufficient, not necessary. It matters: the argument does not give the matching upper scale as β→∞ at fixed N.

We use the classical reflection/dissemination and factorized partition comparison ideas, e.g. Faria da Veiga and O'Carroll, [arXiv:2205.07376v2](https://arxiv.org/pdf/2205.07376), Theorems 1–4 and proof of Theorem 4. That paper concentrates on U(N) and an imaginary-trace plaquette source, which is identically zero for SU(2). Nor do its periodic free-energy estimates automatically remove the boundary-size correction at fixed lattice side. We give a direct SU(2) calculation for the **real trace deficit**, retaining that correction explicitly, and do not assume its generating-function theorem applies to our observable.

## 2. Exact volume bookkeeping for a partition sandwich

Let V=N⁴ and `z(b)=∫exp(−b(1−X(U))) dHaar(U)` on SU(2). The deficit partition function is Z_N(β)=∫exp(−β Σ_p D_p)dHaar. The constant action shift does not change the normalized Wilson law.

In the open box of the same N⁴ sites, take the axial spanning tree containing each positive direction-j edge (nonwrapping) whose earlier coordinates 0,…,j−1 are all zero. Every nonorigin vertex has a unique tree predecessor obtained by reducing its first nonzero coordinate. Gauge fix these V−1 tree links to identity. Haar invariance gives product Haar measure on the remaining open or periodic links for gauge-invariant integrands; the gauge variables integrate to one.

There are R_per=3V+1 periodic non-tree links. The chordal quaternion distance `|U−1|` is bi-invariant and invariant under inversion. Thus for any plaquette,
```
D_p = |U_p−1|²/2 ≤ 4 Σ_(e∈p) (1−X(U_e)).
```
Each positive link belongs to six plaquettes, and tree links have zero deficit. Consequently Z_N(β)≥z(24β)^R_per.

For the upper bound discard all periodic wrap plaquettes. On the open box choose one plaquette for each non-tree positive edge e=(x,j): let i<j be the first earlier coordinate with x_i>0, and choose the (i,j) plaquette with lower corner x−e_i. Its two direction-i edges are tree edges, and the two direction-j edges have tails x and x−e_i. The latter is the preceding value on the same axial fiber. The plaquette trace in this gauge is the normalized trace of the quotient of these two direction-j links, with orientation irrelevant. All selected plaquettes are distinct (each has its own upper direction-j edge), and the relation is triangular: ordering by the sum of the earlier coordinates, each quotient involves a pivot and a strictly lower coordinate or a tree link. Sequential Haar changes of variables transform these quotients to independent Haar variables; equivalently integrate the pivots in descending order. Dropping every other nonnegative plaquette deficit therefore gives
```
Z_N(b) ≤ z(b)^R_open,
R_open=4(N−1)N³−(V−1)=3V−4N³+1.
```
Periodic wrap links not in the retained open action integrate out. The difference R_per−R_open=4N³ is essential and cannot be silently omitted.

From the single-link density calculation in the previous note (before normalization of the tilt),
```
(1/64)(1+b)^(-3/2) ≤ z(b) ≤ 16(1+b)^(-3/2)  (b≥0).
```
Indeed the Haar radial normalization is 2/π, the unnormalized denominator is at most 16(1+b)^(-3/2), and its lower bound on the second interval is (1/32)(1+b)^(-3/2). In particular, for β≥1, z(β/2)≤48β^(-3/2), z(24β)≥β^(-3/2)/8000.

## 3. Disseminate an energy source using site reflections

For clarity restrict to dyadic N. Use the reflected source f=exp((β/2)D_p) located at a plaquette in a 2×2×2×2 *cell* block (closed vertex coordinates [0,2] in each direction). By translation and cubic symmetry take its direction plane to be (0,1) and lower corner (0,0,1,1). Its transverse coordinates are strictly between the block faces. Reflections through integer-coordinate site planes are sufficient; no link-reflection character expansion is needed for this estimate.

For a reflection across a pair of antipodal site planes, let B be all links lying in either fixed plane. The strict half-tori have disjoint link variables given B. Every elementary plaquette is contained in one closed half or in a fixed plane: its coordinate span in the normal direction is just one edge, so it cannot touch both strict halves. The conditional Wilson densities on the two halves therefore factor and are reflected copies, since the reflection reverses link orientations as necessary, preserves Haar, and leaves the real plaquette trace invariant. (The fixed-plane action belongs to B.) For any real bounded F₊ supported in one closed half,
```
Eβ[F₊ θF₊ | B] = Eβ[F₊ | B]²,
(Eβ[F₊])² ≤ Eβ[F₊ θF₊].
```
Here θ is the site reflection. This follows from conditional independence and ordinary Jensen, avoiding any appeal to a gauge choice at the reflecting boundary.

Starting with a width-two occupied block in one direction, reflect through its right face (and the antipodal site plane). The occupied slab lies entirely in the closed half so long as its width w≤N/2. Its reflected copy occupies the adjacent width-w slab. Repeat for w=2,4,…,N/2, then do the same in the other three directions. Each step doubles the number of source factors and halves the exponent on the right-hand expectation. In an active plaquette direction reflection maps a unit interval within a width-two cell to a unit interval within the reflected cell; in a transverse direction the midpoint maps to the midpoint of the reflected cell. Thus no source plaquette is duplicated on a fixed plane. The final array P' contains exactly one plaquette per cell block, M=(N/2)^4=V/16 distinct source plaquettes. We obtain
```
Eβ[exp((β/2) D_p)]
 ≤ (Eβ[exp((β/2) Σ_(p∈P') D_p)])^(1/M)
 ≤ (Z_N(β/2)/Z_N(β))^(1/M).
```
The last step uses nonnegativity of every D_p and hence follows by weakening the coupling on every plaquette instead of only the array. This is an exact estimate for this dyadic geometry, not a Gaussian expansion. The finite certificate checks the coordinate reflection and counting premises at named sizes; the conditional-independence argument and dyadic iteration remain handwritten.

## 4. Weak-coupling moment bounds, with the boundary correction visible

Combining the partition comparison and source dissemination gives
```
Eβ exp(β D_p/2) ≤ exp(K_N(β)),
K_N(β) = 48 log 48 + 64 log 8000 + 96 (log β)/N.
```
To see the last coefficient, the ratio has an extra factor β^((3/2)(R_per−R_open)), and raising to 1/M yields exponent (3/2)·4N³·16/N⁴ = 96/N. For the first two constants use R_open≤3V and R_per≤4V. Constants here are conservative; no numerical sharpness is claimed.

Let Y=βD_p≥0. Markov's inequality gives P(Y>y)≤min(1, exp(K_N−y/2)). Integrating the tail (split at 2K_N) yields
```
E[Y²] = ∫₀^∞ 2y P(Y>y)dy
      ≤ 4K_N²+8K_N+8.
```
It follows that E[D_p²]≤A(1+(logβ)/N)²/β² with a finite absolute A. In particular, for N≥logβ, the upper moment bound is genuinely volume-uniform O(β⁻²). At fixed N the logarithm in this estimate remains, and must not be discarded.

## 5. Transfer the energy bound to the coarse and exterior observables

A single elementary edge detour replaces one link in an oriented loop by the complementary three-edge path around an adjacent plaquette. In the chordal SU(2) metric the distance between the original loop holonomy and the modified holonomy equals the distance of that plaquette holonomy from identity, by left/right multiplication invariance and inversion. For W one may replace both right boundary links by the detours toward the left, reducing to the left-strip loop; replacing the two middle links in the same way then reduces the loop to backtracking, hence to identity. This is a sequence of four plaquette operations. For a detour loop H_jk, add its two definition detours in reverse before applying the same four operations. At most six operations lead to identity and each is a plaquette of the actual lattice. The finite certificate checks the oriented path reductions.

Thus for a loop L considered here with m=4 or m≤6, respectively,
```
sqrt(1−X(L)) ≤ Σ_i sqrt(D_(p_i)),
(1−X(L))² ≤ m³ Σ_i D_(p_i)².
```
The first follows from the triangle inequality for |U−1|/sqrt(2); the second is Cauchy–Schwarz twice (or power mean). Translation/cubic symmetry makes every plaquette second moment identical. Finally for any sigma-algebra A, E[(X(L)−P_A X(L))²]≤Var(X(L))≤E[(1−X(L))²]. This proves the upper estimates above, with factors 4⁴ or 6⁴.

## 6. What has been narrowed

Combining with the previous single-link lower variance estimate leaves an explicit, physically relevant growing-box test:
```
c ≤ β² E[g²], β² E[h²] ≤ C   (β large, N dyadic ≥max(16,logβ)).
```
The exact conditional covariance identity now shows that a volume-uniform nonzero lower bound on |β² Eβ[gh]| for an exterior-centered witness h would yield a nonvanishing leakage lower control. This is **not** established by the variance bounds: the mixed moment can vanish even when both normalized variances are bounded and nondegenerate. The new result isolates that mixed term instead of silently assuming a Gaussian approximation or an unproved fixed-volume upper estimate. The collective (D) estimate, fibre coercivity, coarse-start bound and physical gap are separate.


## Reproducibility and proof status

The Lean module `WeakVarianceWindow.lean` proves the retained-link count difference for every integer side n≥2 by arithmetic, validates the reflected tile-axis occupancy at N=16,32,64,128, and checks the oriented edge replacements and contraction to the identity. The count theorem uses only Lean's three allowed standard axioms; the finite reflection and contraction theorems have no axiom dependencies. The local Lean 4.37.0 build passed 13 jobs. This verifies the stated discrete ingredients, not the measure identities, the general dyadic iteration, or the resulting analytic inequalities.

Run `python research/check-weak-variance-window.py` for an independent open-box lattice enumeration in dimensions 2,3,4 at N=2,4,8,16 and a full reflected-array check at N=4,8,16,32. At d=4, N=16 it checks 180,225 distinct triangular open-box plaquette pivots, and at N=32 exactly 65,536 distinct reflected source plaquettes. This is geometry bookkeeping, not a Monte Carlo or a numerical estimate of the Wilson variance.
