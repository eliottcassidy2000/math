# Erdős #25: exact uniform carrier threshold and adaptive second-cost selection

[Heraclitus's fixed-law carrier criterion](https://github.com/eliottcassidy2000/math/blob/06f371290fec293ea1d6c882c0229053b6dbddc8/research/heraclitus-erdos25-quenched-carrier-atomic-root-summability-dichotomy.md) and [Hadamard's parallel result](https://github.com/eliottcassidy2000/math/blob/78c8044641781953582d1d7c103a7265f9b657da/research/hadamard-erdos25-quenched-carrier-loss-sharp-summability-threshold.md) leave the question of an adaptive maximizer. Here is an exact threshold for the uniform lost-carrier mass, an explicit obstruction to passing from fixed laws to uniform laws, and an exact conditional second coefficient for the quenched upper envelope that needs only one appropriate optimizing law.

## Uniform threshold (arbitrary deterministic family)

Keep a common profinite Haar first marginal, the original count W, the finite-count set C={W<infinity}, and a deterministic nonempty family K of ordered joint laws. Put d=V-W on C and define
    a_q^*=sup_(nu in K) integral_(C intersect C_q) d dnu,
    L^*(p)=sup_(nu in K) integral_(C intersect U^p) d dnu.
Assume the means of d are uniformly bounded; in particular all a_q^* are finite. U^p retains original rows with iid uniform marks <=p. For every gamma>=1 the exact dichotomy, almost surely, is
    sum_q (a_q^*)^(1/gamma)<infinity  iff  L^*(p)=o(p^gamma);
    otherwise limsup L^*(p)/p^gamma=infinity.
Proof: the pointwise bounds
    sup_(q retained) a_q^* <= L^*(p) <= sum_(q retained) a_q^*
hold without interchanging sup and expectation. For convergence apply the atomic-measure argument from the fixed-law theorem to the deterministic envelope weights, namely eta=sum (a_q^*)^(1/gamma) delta_(u_q) on the circle. At center zero eta([0,p])/p→0 a.s. by Lebesgue differentiation and rotation invariance. Then L^*(p)<=eta([0,p])^gamma. For divergence use independent events u_q<=min(epsilon,(a_q^*/M)^(1/gamma)), as in the fixed-law proof. The lower bound is by a single retained cylinder and allows the law to depend on q; a maximizer need not exist. The countable threshold argument gives the conclusion for all gamma simultaneously, including the deterministic endpoint of the root-sum convergence set.

Note the order of operations: sum of sup weights, NOT sup of sum weights. This is sharp even among compact families with completely bounded d.

## A compact ordered-coupling counterexample to uniformizing pointwise summability

Use disjoint dyadic cylinders E_j={x=2^(j-1) mod 2^j}, j>=1. For each j choose a finite set of odd k>=1 such that sum_k 1/(2^j k)>=1, possible by harmonic divergence over odd integers. Insert one row of modulus q=2^j k and residue 2^(j-1); each is contained in E_j. The moduli are all distinct across groups since the exact 2-adic valuation of q is j. W is finite everywhere, since any x lies in at most one E_j and each group is finite.

Let nu_j be the graph law V=W+1[E_j], and nu_0 the graph law V=W. The family K={nu_0,nu_1,...} is weakly compact: nu_j differs from nu_0 only on mass 2^-j, hence converges even in total variation. Every member has d<=1 and
    sum_q a_q(nu_j)=sum_(q in group j) 1/q < infinity.
Thus each fixed law has lost-carrier o(p) almost surely, even simultaneously for all countably many laws. But
    sum_q a_q^* >= sum_(j>=1) 1 = infinity,
so the uniform carrier limsup L^*(p)/p is infinite almost surely. This example uses literal single-residue, distinct-modulus cylinders and ordered couplings, but does NOT establish these graph laws as harmonic empirical limits of the activated family (indeed activation is a separate condition). It is a demonstrated obstruction to the abstract compactness/quantifier argument, not a counterexample to Erdős #25.

## Adaptive upper second coefficient: a lexicographic selection theorem

Let K be a weakly compact deterministic family of ordered joint laws with common Haar marginal (in particular the original joint limit set, if the following hypotheses hold). Assume
    sup_(nu in K) integral_C d^2 dnu < infinity.
Set m_nu=integral_C d, b_nu=integral_C binom(d,2), M=max_K m_nu and
    b*=min{b_nu : m_nu=M}.
Both extrema exist. For the random retained Haar survivor B^p, let
    Q_nu(p)=integral_(C intersect B^p) [1-(1-p)^d] dnu,
    Q^+(p)=sup_K Q_nu(p).
The full quenched formula identifies this with the upper excess if K is the actual limit set.

Then almost surely
    liminf_(p↓0) (pM-Q^+(p))/p² >= b*.
If ONE deterministic law nu* attaining both m_nu*=M and b_nu*=b* has integral_C Wd dnu* finite, equality holds as an ordinary limit. No uniform carrier summability, no uniform Wd moment, and no uniqueness of optimizer are required.

### Proof of continuity and selection

For bounded functions of d restricted to C that are continuous in the compact count coordinate for each fixed finite W, the integral is continuous in nu uniformly over the common marginal. To see this, truncate the finite W layers to W<=J (lost mass mu(J<W<infinity)→0). For each layer W=j, approximate its measurable indicator in Haar L1 by clopen indicators; the marginal is the same for every nu. The count function is continuous for bounded truncations of d, including the value at V=infinity. For m use the uniform second moment to make the d-tail uniformly small. This proves continuity of m. For b2 use bounded increasing truncations, proving lower semicontinuity and hence attainment of b* on the compact m-maximizer set.

Fix a coupled realization with all u_q>0. On C every x has finitely many original hits, so 1[B^p]→1 pointwise as p↓0. For a fixed m-maximizer dominated convergence yields Q_nu(p)/p→M; the upper bound Q^+(p)/p<=M is trivial. Thus any near-maximizing law sequence nu_j at p_j↓0 with Q_nu_j(p_j)>=Q^+(p_j)-o(p_j²) has m_nu_j→M. Extract a weak limit nu_bar with m_nu_bar=M.

Define
    R_nu(t) = integral_C [td-(1-(1-t)^d)]/t² dnu.
For each fixed t>0 this is continuous in nu (the integrand grows at most linearly in d, so the same uniform-tail argument applies). Pointwise it increases to binom(d,2) as t↓0: the formula
    [td-(1-(1-t)^d)]/t²
      = d(d-1) integral_0^1 (1-u)(1-tu)^(d-2) du
holds for d>=2, with value zero for d=0,1. Hence for each fixed t>0 and eventually p_j<t,
    (p_j M - Q^+(p_j))/p_j² >= R_nu_j(p_j)-o(1)
                                >= R_nu_j(t)-o(1).
Pass to the subsequence limit, then let t↓0. This gives at least b_nu_bar>=b*. Applying it to arbitrary liminf subsequences proves the lower bound. This is exactly the two-stage variational selection: the first coefficient selects max mean; only then does the second select min factorial moment.

For the matching upper bound, use the single deterministic law nu*. Its m=M, finite Wd gives L_nu*(p)=o(p) a.s. by the carrier criterion with gamma=1, and b_nu*=b* is finite. The carrier contribution is at most p L_nu*(p)=o(p²). The unmasked coefficient tends to b*. Since Q^+(p)>=Q_nu*(p), the limsup deficit is at most b*. Combined with the lower bound this gives the exact ordinary limit.

## Three archive mechanisms

* [June HYP-2808 Mordell–Tornheim tail](https://github.com/eliottcassidy2000/math/commit/d352dc4f0014e98da072066d52dc36c7b894fb50) converted a sampled tail bound into an absolute uniform one. Here the analogous rigorous uniform control is the root-sum of envelope weights, rather than the pointwise root-sum.
* [July S29 denominator-route correction](https://github.com/eliottcassidy2000/math/commit/884cee9c00937018afec50ed6a2dad73cdb04084) used specially built LCM families to defeat a claimed uniform cutoff. The distinct dyadic row groups here defeat uniformizing a fixed-law limit even on a compact set with bounded excess counts.
* [December saturated-packet increasing-curvature envelope](https://github.com/eliottcassidy2000/math/commit/a1cc289942529b3329ec114982166ed27a06fd4f) retains the second moment while extremizing nonlinear observables. Here the first moment chooses a face of the joint-law space and the minimum factorial second moment on that face determines the next coefficient.

The open arithmetic step remains elimination of actual mismatch laws. The selection result is conditional on the stated moment assumptions, and the countermodel is not claimed to arise from the integer sequence.
