# Reflection interpolation removes the uniform cutoff L² requirement

**Conditional continuum-interface improvement, not a raw gap or
existence proof.** The current analytic bottleneck remains the
actual off-path W marginal block gap of aligned-jump-residual.
A separate necessary issue is that the diagonal physical
criterion used uniformly bounded centered Euclidean L² norms
of lattice approximants. Renormalized fields need not possess
such a bound. The following replacement uses finite-torus
reflection positivity and the actual locality-based decay
already proved conditionally on raw BP.

## 1. Finite-torus log-convexity at even ticks

On an even periodic Wilson time lattice of length L at a>0
and beta>=0, let theta reflect time through the site slice
at zero; the other fixed slice is L/2. Use the usual site
reflection positivity of the Wilson gauge-invariant algebra.
For a gauge-invariant local complex F with deterministic
support in the positive half, within physical times [0,H],
set F0=F-mu(F). For integer translations r write

    c(r) = mu(theta(conj(F0)) tau_r F0).

For nonnegative integers u,v such that both translated F0
supports remain in the positive half (with any discretization
margin), stationarity and reflection give

    mu(theta(conj(tau_u F0)) tau_v F0) = c(u+v).

The left hand side is the reflection-positive sesquilinear
form. In particular c(2u)>=0 and its Cauchy-Schwarz inequality
gives

    |c(u+v)|² <= c(2u)c(2v).

Taking u=j-1,v=j+1 proves c(2j)^2 <= c(2j-2)c(2j+2)
throughout the allowed interval. Thus the sequence at even
ticks is nonnegative and log-convex. If an endpoint is zero
then intermediate indices between that endpoint and another
are zero by repeated Cauchy-Schwarz (interior positive values
would force both immediate neighbors positive).
Equivalently, on a positive segment log c(2j) is convex.
For endpoints j0<j1 and j in between,

    c(2j) <= c(2j0)^(1-lambda) c(2j1)^lambda,
    lambda=(j-j0)/(j1-j0).                               (INTERPOLATE)

No monotonicity is claimed on a periodic time lattice and no
positive finite-temperature transfer-matrix energy gap is
assumed. This proof uses actual finite-torus reflection
positivity, not a lattice-to-infinite-time interchange.

## 2. Use the long-distance estimate to absorb a diverging prefactor

Suppose the raw BP on our chosen tori has uniform lower constant
omega>0 at physical widths bounded above by a fixed ell.
Diagonal-physical-transfer gives, on each such torus, the
support-size-free centered bound from its projection sweep and
polynomial,

    |Cov(F,G)| <= C exp(-m_* d_phys) ||F-mu(F)||_2 ||G-mu(G)||_2,

where m_*>0 and C are independent of k, provided separation is
measured in the actual torus. Round the number of sweeps down
(as in that proof). For reflected and time-translated F, whose
support occupies a bounded physical region independent of k,
and separations in [t0,T_k/4], with T_k=L_k a_k the physical
time circumference, this gives for large k

    0 <= c_k(r) <= C_F exp(-m_* r a_k) ||F0_k||_2²

on the admissible even ticks, with C_F independent of k
depending on the fixed support width. Wraparound is harmless
in this interval once T_k is much larger than the support:
the alternate cyclic time distance is at least 3T_k/4-O(H).

Weaken the earlier continuum norm assumption to

    log^+(||F0_k||_2²) = o(T_k).                         (GROWTH)

It permits any power of the inverse cutoff on, for example,
physical tori growing polynomially in log(1/a_k) with degree
strictly greater than one. Fix a physical anchor t0>0 and choose
even ticks r0,k with r0,k a_k -> t0. Assume the centered reflected
covariances there converge to a finite limit. Pick even r1,k
so r1,k a_k ~ T_k/4. These shifts fit the positive half
used in section 1, since r1,k/2 is at time T_k/8 and F's
support has fixed extent. For any fixed physical t>t0 choose
even r_k with r_k a_k -> t. For large k they lie between
the endpoints. In INTERPOLATE use
lambda_k=(r_k-r0,k)/(r1,k-r0,k). Then lambda_k tends to
zero, lambda_k r1,k a_k -> t-t0 and, by GROWTH,

    lambda_k log^+(||F0_k||_2²) -> 0.

Choose M_F finite bounding c_k(r0,k) (at least one if needed).
Substitution yields

    limsup_k c_k(r_k) <= M_F exp(-m_* (t-t0)).          (LIMIT)

If the anchor limit is zero, use
any positive M_F, since all sufficiently late anchors are below
it, to obtain zero for all t>t0. Zeros at the far end also cause
no problem by INTERPOLATE. This proves cancellation of the
potentially divergent Euclidean norm prefactor in the limiting
correlation. We require the same approximants for each fixed
separation and actual convergence (or integrated convergence
with justified regularity). A uniform Euclidean L² bound is
not required. If log^+ norm² / (T_k/4) has limsup d<m_*,
the same argument gives rate m_*-d, not m_*. If it is >=m_*,
this interpolation alone gives no positive rate.

Apply the standard continuum spectral-support argument to
LIMIT on a dense positive-time family, as in
diagonal-physical-transfer: for any t>t0 positive spectral
mass below m_*-epsilon contradicts the exponential bound as
t tends to infinity. This needs a compatible OS or Wightman
physical identification, not just expectation of one
observable or a bound for the classical heat-bath generator.
The genuine new use of the standard log-convexity inequality
here is interpolation **before** cutoff removal, between a
fixed separated anchor and a macroscopic time on a periodic
torus. The usual infinite-time log-convex spectral measure
alone would not justify that interchange.

## 3. Existing construction interface: exact ordered limit, not yet our diagonal

Inspected the actual public October 28 construction, not merely
its reputation. In PublicWilson.lean WilsonFamily supplies a
strictly increasing integer period p and denominator D_N, Wilson
law on side period*D_N, and insertion for each token.
WilsonFamily.Converges gives for each separated test a row of
full mesh limits at suitable fixed periods, then convergence of
those rows on the extracted volume order. ChallengeSpec.lean
WilsonRegularity gives a finite stencil for each token,
continuity/gauge invariance and logarithmic running uniformly
in volume; it does not assert a polynomial cutoff bound on
insertion sup norms. JointExistence takes one family before
every requested strictly increasing volume order and produces a
refinement with a hierarchy. The public Reconstructed root
identifies the selected phase analytic continuation; the
wilson moment limit in Properties instead uses the
unselected hierarchy. The documented construction is not a
statement about arbitrary Wilson diagonals or arbitrary meshes.

For a countable list of separated tests, plain diagonal
selection at sufficiently late cutoff for each successive fixed
period can approximate the iterated limit: for step j choose an
extracted period late enough for the first j row limits and a
mesh fine enough to approximate those j rows. But nothing in
this abstract quantifier pattern forces period to grow fast
enough compared with log D_N. For example, the array
a(N,p)=1 if N<p², otherwise 0, has inner limit zero at every
fixed p and outer limit zero, yet along any diagonal p/N->infinity
it is identically one eventually. Taking D_N=2^N also shows
that the growth condition period >> log D_N cannot be inferred
from ordered convergence alone. Nor does strict increase of
D_N assert any dyadic divisibility pattern. In addition,
separated-test distribution convergence is not itself pointwise
convergence at chosen discrete translations; any smearing,
uniformity, or pointwise upgrade required in LIMIT must be
justified for the actual approximating family, not assumed.

The concrete compatibility obligation now is a prescribed
Wilson-family diagonal satisfying the selected-torus geometry
(or an audited generalization), separated reflected
approximations to a dense physical family and GROWTH for their
actual insertions. For typical polynomial renormalizations
GROWTH follows if T_k dominates log(1/a_k); the published
public regularity alone does not establish that. This is a
weaker and more physically appropriate condition than uniform
unreflected L² bounds for divergent-contact fields. It does
not establish the compatibility of the existing construction
with our current dyadic sequence.

## 4. Phase issue: a sufficient way to pass the mixture gap to every character

The unselected mixture table and selected
physical character cannot just be identified. Suppose the phase-indexed
local autocorrelations are reflection-positive physical semigroup
matrix elements for every character s in compact character space,
with full-support probability pi. For each local test F in a common
dense family, assume phase mean m_s(F) and its centered reflected
correlation c_s(t)=<psi_s,e^(-t H_s) psi_s> are continuous in s for fixed
t>0. The latter must apply to the actual local smeared products,
not only a pointwise separated scalar correlation. Then c_s(t)>=0
and the law-of-total-covariance identity for the mixture gives

    c_mix(t) = integral c_s(t) dpi(s) + Var_pi(m_s(F)).

If the diagonal estimate gives c_mix(t)<=C_F exp(-m_* t), both
nonnegative terms are constrained. First the means are equal
pi-almost everywhere, hence everywhere by continuity/full support.
For each epsilon>0, the integrated spectral mass below
m_*−epsilon must be zero; otherwise its contribution to the
integral of c_s(t) would decay too slowly. Measurability of the
spectral mass follows from measurable positive-time Laplace
transforms, by approximating continuous functions of e^-H_s
supported away from 0 via polynomials without constant term,
and then indicator approximation. Hence for almost all s the usual
spectral estimate c_s(t)<=e^(-m_*(t-t0)) c_s(t0) holds for t>=t0>0.
For each fixed pair t,t0 it extends by continuity and full support
to every s, including a selected measure-zero character. Applying
the dense-vector spectral criterion in each semigroup gives the
same gap lower bound. This works without a priori uniform
per-character prefactors. It would be wrong to infer every
character gap from mixture decay without positivity and
continuity, or gap of a whole Hilbert space from one test.

The October ChallengeSpec exposes a full-support phase
measure, characterContinuity at separated configurations and
mixture identity, and reconstructs the selected phase. Its
README reports a fuller construction with reconstructions for
every character. The additional operator positivity and
smeared-continuity/density conditions of this bridge must
be matched to that exact construction; the public comparator
alone is not a proof of them for our approximating class.
The November construction README still describes fixed-volume
then extracted-volume convergence, not our diagonal.
Thus neither phase compatibility nor raw W relaxation is
closed here.

Sources: finite-volume Wilson site-reflection positivity
(Osterwalder–Schrader positivity for the Wilson action,
and Bhattacharjee et al. v7 discussion of Proposition 11 and
Appendix F); v7 Lemma 672 and Proposition 210 already use log
convexity for positive transfer laws, reused here before the
diagonal limit. The explicit source audit refers to
yang-mills-group/OpenAI-YM-20261028 PublicWilson.lean,
ChallengeSpec.lean, README.md, and the November 4 repository
README. No independent proof replay or claim that the existing
existence theorem is a mass-gap result.
