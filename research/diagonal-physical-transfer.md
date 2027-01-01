# A shorter diagonal path to the physical gap

**Conditional research reduction, not a solution.** The objective is a
nontrivial continuum theory with positive physical mass gap. The v7 paper,
immediately after Corollary 166, already suggests simultaneous removal
of cutoff and volume to avoid its fixed-cutoff infinite-volume coarsest
bound, but leaves the replacement continuum step open. We give a
candidate replacement via raw Wilson locality and covariance in the
limit, not a spectral gap of a finite-time torus transfer matrix.

This is an alternative to the current fixed-cutoff all-torus goal;
it does not change or "close" that goal. If the desired continuum
construction is compatible with the diagonal below, the deep
collective posterior estimates need not be solved for this alternative.

## 1. Intermediate start on selected actual tori

Fix a0>0, n0>=2; a_k=2^(-k)a0, n_k=2^k n0, ell=n0 a0.
Take even fine side L_k=6 R_k n_k with R_k positive integral, growing
polynomially in k (for example R_k=k+1). The physical torus side is
6 R_k ell and diverges. Assume the original Wilson coupling
beta_k<=C(k+1) for a fixed C. This is a trajectory hypothesis, not
a proof that the indicated trajectory constructs the desired theory.

Choose the dyadic b_k=2^s_k in [A(k+1)^2,2A(k+1)^2), with
A>(4C+1)(4 log 2+2). Eventually b_k divides n_k and L_k,
s_k<k, and the intermediate matched width n'_k=n_k/b_k>=2.
Use v7 Theorem 161 on the **actual** length-b_k straight-path
pushforward nu_k of the original Wilson law. The published
single-link conditional density bound is

    |p_e-1|<=eta_b = 48(1+6 beta_k)^2 q_W^(b_k-2),
    q_W=4 beta_k/(4 beta_k+1).

The normalizations agree: the paper's beta_W/2 times ReTr on SU(2)
equals beta_W times the normalized real trace. The same density
bounds hold conditional on a subset of other effective links by
conditioning down. The full density relative to product Haar on
the M_k=4(L_k/b_k)^4 effective links is consequently within

    (1-eta_b)^M_k <= d nu_k/d Haar <= (1+eta_b)^M_k.

This is a finite-dimensional comparison on a particular growing
torus, not a claim of a global comparison for unbounded L at fixed k.

Since log q_W<=-1/(4 beta_k+1) when beta_k>0, eta_b times M_k
is bounded by a polynomial in k times
exp(4k log 2 - (A/(4C+1))(k+1)+O(1)), which goes to zero.
The beta=0 case is Haar. Product Haar normalized translated cube
form has BP constant >=1 by its orthogonal product decomposition:
each nonconstant component is hit by at least n'^4 translated
n'-tail cubes. The usual comparison of conditional variance
minimizations and global variance gives BP_nu_k(n'_k,omega'_k)
with

    omega'_k >= ((1-eta_b)/(1+eta_b))^M_k -> 1.

The known bounded-volume smoothing is not claimed as our result.
The concrete use here is at an intermediate b of order k²,
rather than depth 2^k of the entire tower.

## 2. Actual remaining transfer obligation

There are two sufficient variants, neither proved here.

**Single jump (shortest precise target):** find fixed a_*,c_*>0
independent of k, and for every centered gauge-invariant f of
the actual finest Wilson links on the selected torus prove

    D_raw,n_k(f) >= a_* ||f-Q_b f||²
                    + c_* D_nu_k,n'_k(Q_b f).             (JUMP)

Here Q_b is conditional expectation on the actual length-b_k
straight-path products (lifted when taking norms). Because n_k=b_k n'_k,
no cube normalization ratio is missing. Orthogonality and start BP
give raw BP constant at least min(a_*,c_* omega'_k), eventually
bounded below by a strictly positive constant. One transfer
does **not** need a near-unit coefficient or a summable product
of losses. It needs uniformly positive coefficients for this
growing block length and matched physical width. Neither F
for these long-block fibres nor the combined inequality is
established by single-link smoothing.

**Shallow tower alternative:** instead prove the factor-two splits
on the same tori for s_k=log2 b_k=O(log k) transitions closest to
the raw lattice, with fibre constants bounded away from zero and
a uniform positive lower bound on the product of the coarse
coefficients. The actual intermediate BP above supplies the
start, so all deeper transitions and the infinite-volume
terminal BP are avoided. Use the prior-art upward step (v7
Theorem 101), or repeatedly use the same variance decomposition.
In this variant mere per-step constant loss is not sufficient;
s_k diverges.

Thus a selected-diagonal approach can focus work on JUMP rather
than assuming it necessary to close every abstract F/X/D
obligation on arbitrary tori. We have not proved JUMP; the
finite-volume density comparison does not apply to the raw law.

## 3. Finite-torus BP yields a support-size-free Euclidean covariance bound

Assume on an actual raw Wilson torus of side L, n>=2, L/n an
integer multiple of 3 and at least 6, that normalized translated
n-tail-cube BP(n,omega) holds on gauge-invariant tests. We use
only this torus, not an infinite-volume limit at fixed n.

For each grid anchor z=n x, x in (Z/(L/n))^4, let B_z be the
tail cube of side 2n and P_z its actual conditional expectation
on all links outside. Every n-tail cube whose origin is in the
n^4-origin cell at z is contained in B_z. The normalized sum
of their conditional variances is at most that of B_z.
Summing over z obtains the operator inequality in quadratic forms

    H = sum_z (I-P_z) >= D_raw,n,

so H has lower bound omega on centered gauge-invariant L2.
We use the gauge-invariant subspace: each P_z preserves it
by invariance of the Wilson law and of the exterior sigma
algebra under every gauge transformation. Each preserves constants.

Wilson plaquettes touch only tails separated by at most one
in sup distance. If two grid anchors differ by cyclic grid
distance at least 3 in some coordinate, their updated cubes
are separated by at least n+1 tail units. No raw action term
contains an updated coordinate of both cubes. Their conditional
laws factor given the common exterior, so the two conditional
expectations commute exactly. This gives degree at most
g=5^4-1=624 for noncommuting projections (a conservative count,
also on the smallest allowed grid). Color anchors by all four
residues mod 3, well-defined at the periodic seam. There are
3^4=81 layers of mutually separated cubes.

Let A multiply the layer projection products in a fixed order.
Use Lemma 2 and Corollary 3 of Anshu–Arad–Vidick
(arXiv:1602.01210), with Q_z=I-P_z; the finite-family proof
uses only Hilbert-space projection identities and norm
inequalities, so applies on this possibly infinite-dimensional
L2 subspace. The common kernel of all Q_z on that subspace
is constants by BP. On centered gauge-invariant functions,

    ||A|| <= (1+omega/g²)^(-1/2),   ||A* A|| <= s=(1+omega/g²)^(-1).

The operator A and its reverse A* have a strict finite light
cone on functions of deterministic link supports: P_z fixes
a function if its support misses the updated set, otherwise
its new support is contained in the original support plus
the one-tail exterior collar of B_z. This is the actual
Wilson Markov property, not an assumed locality of an
effective action. An active update expands support by at
most 2n+1<=3n in tail sup distance. In a single color layer
one update cannot activate another: its collar is disjoint
from the other updated cubes. Thus a sweep, in either order,
expands support by at most v=243n.

For centered gauge-invariant F,G with deterministic tail
supports separated by cyclic sup distance d, every one of
t sweeps on G with tv<d preserves its pairing with F at each
individual projection. An inactive projection fixes the
current G. An active one misses F and fixes F, so by
self-adjointness also preserves the pairing. Therefore
Cov(F,G)=<F,A^t G> (with a complex conjugate in the inner
product), and the same statement holds for any sequence of
forward and reverse sweeps obeying the support condition.

We can use the known Chebyshev polynomial acceleration idea
from Section IV of the same projection paper: let
B=A* A, whose centered spectrum is in [0,s]. On the full
gauge-invariant space B fixes the constants. Set

    p_t(x)=T_t(2x/s-1)/T_t(2/s-1), p_t(1)=1.

Here T_t is the Chebyshev polynomial of the first kind. Every
monomial B^j, 0<=j<=t, consists of at most 2t sweeps. If
2tv<d, their pairings with centered F are all <F,G>. Because
the coefficients of p_t sum to one, thus

    Cov(F,G) = <F,p_t(B)G>.

The spectral bound and |T_t|<=1 on [-1,1] imply

    |Cov(F,G)| <= 2 exp(-t arcosh(1+2 omega/g²))
                      ||F||_2 ||G||_2.                    (COV)

This uses centered norms. Even the unaccelerated exponential
sweep bound would suffice; acceleration is a standard
polynomial method, not claimed here as new. The important
feature is that the prefactor does not contain the number
of links in either support, L, or a cutoff-dependent sup norm.
This addresses precisely the issue with passing the existing
support-count bound to growing local lattice approximants.
It says nothing about the finite-torus spectrum of a physical
transfer matrix.

## 4. From selected raw tori to a specified physical continuum limit

Given uniform raw BP(n_k,omega) on the above diagonal, suppose
there is a **specified** compatible nontrivial continuum limit
whose reflection-positive reconstruction provides a strongly
continuous semigroup exp(-t H_phys), vacuum Ω, and a dense
family of centered positive-time vectors Ψ_F. Assume that for
each F in this family there are gauge-invariant lattice F_k
on the selected tori, with deterministic supports in a fixed
bounded physical region, such that:

* The centered Euclidean L² norms of F_k are bounded uniformly
  in k.
* At every fixed physical time separation t>=0 the centered
  reflected covariances of F_k converge to
  <Ψ_F,exp(-t H_phys) Ψ_F>. For translations at non-lattice
  spacings choose integer ticks tending to t in physical units.
* The **same** sequence F_k works for every fixed t, not an
  unrelated choice optimized for each separation. The centered
  vectors span a dense subspace orthogonal to Ω. The limit
  satisfies the required QFT existence/identification axioms.

At sufficiently large fixed t, the supports of the reflected
F_k and translated F_k have distance at least
(t-c_F-o(1))/a_k along the time axis, since L_k a_k->infinity
and the support is bounded in physical space. There is no wrap
for fixed t and sufficiently large k. Choose the polynomial
degree just below d/(486n_k); using n_k a_k<=ell in (COV)
gives, after the k limit at each fixed t,

    0 <= <Ψ_F,e^(-t H_phys) Ψ_F>
       <= C_F exp(-m_* t),
    m_* = arcosh(1+2 omega/g²)/(486 ell) > 0.

Enlarge C_F for bounded t by the finite vector norm. The
spectral-support criterion (continuous-time version of v7
Proposition 669, same elementary spectral measure argument)
now excludes spectral mass on [0,m_*) on the orthogonal
complement of Ω: any positive mass below m_*−δ would give
slower exponential decay, contradicted for all large t.
Density excludes that spectral projection globally, including
additional zero modes. This obtains a physical gap for the
specified limit, not for all sequences or all lattice volumes.

**How the norm hypothesis can be discharged in an appropriate
random-field construction.** If the specified continuum is a
reflection-positive probability law of local random fields,
and one has joint convergence of gauge-invariant local
smeared variables (on this very diagonal, including their
reflected/translational copies), bounded continuous cylinder
functions of finitely many such variables have automatically
uniform centered L² norms and convergent reflected
covariances. If these variables generate the positive-time
physical observable sigma field, their bounded cylinder
functions are dense in Euclidean L² by conditional
expectation onto increasing finite sigma fields and density
of bounded continuous functions for each finite-dimensional
law. The OS map is contractive from Euclidean L² since
reflection preserves the probability law and Cauchy–Schwarz
bounds the reflected quadratic form. Thus the cylinder
vectors are OS-dense. This is a sufficient concrete route
to the approximation assumptions, not a claim that an
existing Yang–Mills construction already supplies those
variables on our chosen diagonal. Nonlocal flow approximants
would additionally need uniform local approximation; a
diverging-contact unbounded field does not itself satisfy
the norm hypothesis. One observable cannot replace density.

## 5. What this would change

On this alternative diagonal route, the outstanding mass-gap
estimate is JUMP (or the short shallow tower), not uniform
effective-law X/F/D across every arbitrarily large fixed-cutoff
torus. The covariance-to-spectral link is conditional only on
the stated selected BP and continuum approximation; it avoids
a finite-time torus physical-gap theorem and infinite-volume
then cutoff order. The coarsest starting bound is paid on this
diagonal using published path smoothing. There are **two**
essential unfulfilled obligations: JUMP (or shallow transfer)
and the nontrivial compatible continuum construction/physical
local approximation. The full Clay statement for every
compact simple gauge group is not settled by this SU(2)
criterion. This route does not negate the prior fixed-cutoff
obstructions, and we do not assert equality of their limits.

Sources: Bhattacharjee et al. v7 Theorems 64/66, 101, 161,
Corollary 166 and its following discussion, Proposition 669;
Anshu–Arad–Vidick arXiv:1602.01210 Lemma 2, Corollary 3,
Section IV. We apply known bounded-volume comparison and
projection tools to the specific diagonal gap interface;
no claim of research priority or kernel-verified proof.
