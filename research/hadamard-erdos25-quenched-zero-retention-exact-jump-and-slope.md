# Exact zero-retention jump and slope for the full quenched Erdős #25 defect

Extend [Heraclitus's full quenched survivor identity](https://github.com/eliottcassidy2000/math/blob/4c99ca15a454098d0a46ee34e53746b61124ea91/research/heraclitus-erdos25-full-quenched-defect-random-survivor-formula.md). The conclusions below are conditional on that identity (not a proof of #25). They isolate a deterministic endpoint law for the random full defect curve, including its lower envelope.

Let L be the compact set of original joint limits of (x,V), with common Haar marginal μ and V≥W(x). Put C={W<∞}, d=V−W on C, d=∞ when V=∞ there. On the probability-one event where the peer formula holds simultaneously for all p>0, write B_p for the retained Haar survivor, and

F_p(ν)=∫_(B_p∩C) [1−(1−p)^d] dν,
D_+(p)=sup_L F_p, D_−(p)=inf_L F_p.

The set B_p∩C increases to C as p↓0 for every mark realization having no zero marks: each x∈C has only finitely many original hit marks. Furthermore μ(B_p\C)=0 for p>0 on the common probability-one event of the formula.

## The two endpoints

Define J(ν)=ν(C∩{V=∞}) and M(ν)=∫_C d dν (extended nonnegative).

1. lim_(p↓0) D_+(p)=max_L J(ν), and lim_(p↓0) D_−(p)=inf_L J(ν).
2. D_+(p)/p and D_−(p)/p are nonincreasing functions of p in (0,1]. Moreover
   lim_(p↓0) D_+(p)/p=sup_L M(ν),
   lim_(p↓0) D_−(p)/p=min_L M(ν).
   Both limits are deterministic, even though each p>0 envelope may depend on the random marks. Infinite values are allowed.
3. If ANY joint limit has positive mass C∩{V>W}, then almost surely D_+(p)>0 for EVERY sufficiently small positive p on a single mark realization. Conversely, if all original joint limits have no finite-W mismatch, all D_+(p)=0. Thus a pathwise zero test on an arbitrary deterministic sequence p_j↓0 is equivalent to absence of mismatch. This strengthens positive probability at one fixed p into almost-sure eventual detection, without claiming it holds for every fixed p.

## Proof

A continuity lemma on the fixed marginal family: for any Borel A⊆C and fixed p>0, ν↦∫_A [1−(1−p)^(V−W)] dν is continuous on L. Restrict W≤K at uniform cost ≤μ(A∩{W>K}). For each w≤K approximate A∩{W=w} in μ-measure by a clopen set in the profinite space (compact regularity and the clopen basis). Uniform error follows from the common marginal. The function of V on N_0∪{∞}, extended by using max(V−w,0), is bounded continuous. Finite clopen sums are continuous and uniform approximations finish. The same argument works for bounded capped versions of d. It does not assume W itself continuous or bounded.

For the first claim compare F_p with G_p(ν)=∫_C [1−(1−p)^d] dν. Uniformly in ν,
0≤G_p−F_p≤μ(C\B_p)→0.
G_p is continuous by the lemma, decreases as p decreases, and converges pointwise to J. The extrema of decreasing continuous functions on compact L commute with this limit: for sup, extract a convergent subsequence of maximizers and bound it by each earlier continuous function; for inf, infima commute directly. This proves claim 1, including the maximum attainment.

For the second claim, with d finite integer, [1−(1−p)^d]/p=Σ_(i=0)^(d−1)(1−p)^i. For d=∞ the same sum is 1/p. It increases as p↓0 to d, and the carrier B_p∩C increases as well. Each F_p/p is continuous by the lemma (the multiplier 1/p is fixed). By monotone convergence its pointwise limit is M. Supremum commutes with increasing limits. For minima, compactness gives the dual argument: take a convergent subsequence of minimizers, compare with each earlier continuous function and then increase to M. This proves claim 2 and establishes attainment of the lower extended expectation. It is important not to replace a random survivor by the entire original survivor when proving monotonicity.

For claim 3, choose ν with δ=ν(C∩{V>W})>0. The mass of the same event intersected with B_p increases to δ almost surely, so eventually it is ≥δ/2. On this event the response is at least p. Hence D_+(p)≥pδ/2 for every sufficiently small p. No independence between x's is needed; the same physical marks work for all p. Zero-escape at infinity is not required.

## Distinguishing two resources

The jump sees only V=∞ with W finite; the slope sees the full extra multiplicity. In particular even when the raw curve is continuous at zero, the slope can be infinite. An abstract law with W=0, P(V=k)=1/[k(k+1)] for k≥1 illustrates this: J=0 and M=∞. This is not asserted realizable by congruence rows. The normalized defect may be finite and positive if all delayed mass is just one additional witness. The arithmetic conjecture is exactly the zero-slope assertion for the upper curve, not continuity at zero.

## Three freshly sourced archive mechanisms

- [THM-4372, septimal-fibre current layer cake](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/01-canon/theorems/THM-4372-lrc14-sharp-current-layer-cake-and-critical-fibre-transport.md): the exact threshold-event and binomial-tail split suggests separating jump (infinite delayed multiplicity) from the layer-cake sum Σ_(j≥1)ν(C∩{d≥j}) that determines slope. No septimal-specific inequality imported.
- [THM-2237, missing top Walsh atom](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/01-canon/theorems/THM-2237-truncated-boolean-moment-interval-and-parity-top-atom-majorants.md): finite binomial moment packets leave a distinct top atom. Here the endpoint atom cannot be inferred from an unbounded moment slope, and the two limiting reads keep distinct information.
- [THM-780, Haar strict-margin compactness](https://github.com/eliottcassidy2000/math/blob/ebf5ea67c2e745ea33a4c11e40e34538625ee602/01-canon/theorems/THM-780-haar-compactness-safe-measure-floor.md): the common Haar carrier lets finite phase partitions control uniform errors even as the candidate law changes. Here the clopen approximation lemma makes compact extrema legitimate for both endpoints.

No proof of half-pressure, no arithmetic escape witness, and no solution of #25 is claimed.
