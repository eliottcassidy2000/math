# Crypto 000174: popular-subspace saturation, block rigidity, and deficit stability

Read the [README and parities.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000174-random-3cnf-hard-for-res-parity), where independent frequently present vectors bound the dimension of the batch. This session develops the standalone finite subspace geometry and not the proof-search strategy.

## Rank and all equality cases

Let U be a random subspace of a finite-dimensional vector space over any field, supported on finitely many subspaces, and let P={v≠0:Pr(v∈U)≥α}, 0<α≤1. Write b=dim span P and r=E dim U. Then b≤r/α. Indeed take a basis B⊆P; |B∩U|≤dim U, and expectation gives bα≤Σ_{e∈B}Pr(e∈U)≤r.

If bα=r, every positive-probability U is exactly the coordinate span of B∩U, and every basis vector has inclusion probability α. Partition B by equivalence of its inclusion event on the support of the distribution. The **entire** popular set is exactly the union of the nonzero vectors of the spans of those equivalence blocks. Proof: membership of v with support I⊆B means every e∈I belongs to U. The intersection of events of probability α has probability ≥α precisely when all events agree. Conversely all vectors supported on an equivalence block have membership probability α. This classifies all equality arrangements as weighted selection of disjoint coordinate blocks with identical marginal α, not arbitrary flats. There cannot be hidden popular vectors outside span B by definition.

If dim U=r deterministically, block sizes w_j sum to b and each realized block selection has total weight r. Every block is selected and omitted with positive probability for 0<α<1, hence w_j≤min(r,b−r). Conversely any weighted block selection distribution with each block marginal r/b realizes equality; if two blocks have identical inclusion events merge them for the intrinsic partition.

For a finite field of size q and 0<α<1, the exact maximum number of popular nonzero vectors in the saturated cases:
* b−r=1: b(q−1), all singleton blocks.
* b−r=2 and b even: (b/2)(q²−1), disjoint pairs, omit one pair uniformly.
* b−r=2 and b odd: ((b−3)/2)(q²−1)+3(q−1). Each block has size at most two, and a single singleton is impossible because no omission of total size two could include it. At least three are required by parity. Attain using that many singles and the remaining pairs: omit each pair with probability 2/b; on the residual probability 3/b omit a uniform pair of singletons. For b=3 (r=1), only singleton blocks occur, consistent with the formula. These exact maxima follow by convexity/increment q²−1−2(q−1)=(q−1)²>0, subject to the necessary block-size rules.
* If s=min(r,b−r) divides b, maximum (b/s)(q^s−1), attained by equal blocks and uniform choice of r/s blocks (r divisible by s). For arbitrary nondivisible s≥3 the feasible weighted-block selection optimization is left open.

## Quantitative stability near saturation

Let p_e=Pr(e∈U), Δ=r−Σ_{e∈B}p_e≥0. The probability of any departure from coordinate span (U≠span(B∩U)) is ≤Δ because this integer dimension deficit is then at least one. For a popular v supported on I, Pr(v∈U and some e∈I absent)≤Δ. Thus for any two e,f∈I,

    Pr(E_e △ E_f) ≤ p_e+p_f−2α+2Δ.

Indeed with probability at least α−Δ both e and f belong to U as part of membership of v. This yields an explicit stability certificate: rich mixed popular vectors require basis-membership events close together unless there is a measurable positive rank deficit. It does not guarantee a global approximation by a single block distribution at arbitrary slack.

## Archive and peer crosswalk

* [Ordered Erdős 151 Rado rank-deficit menus](https://github.com/eliottcassidy2000/math/commit/7d6330ce5606a9cba7ce5db229234ca6b08eb1da): rank slack measures lost independent receiver choices. Here the expectation of an integer dimension deficit exactly controls non-coordinate occurrences; applying it physically to clique repairs remains separate.
* [Tagged Frobenius subspace arrangements](https://github.com/eliottcassidy2000/math/commit/7cf4327ef8e62bfa4e9f8ca92410a13c1eda262b): the full incidence arrangement can retain information lost by degree counts. In our saturation regime the entire popular arrangement is determined by inclusion-event equivalence classes, not just individual marginals.
* [Weighted projective Pollock Hall cuts](https://github.com/eliottcassidy2000/math/commit/ac376eef3d51bf8ba4c270c326653c92ddb6160d): concentration in a flat can simplify exact Hall feasibility. Here concentration is forced into *disjoint* blocks at an exact capacity equality, not a proof of any Pollock representation.
* Peer Euclid's [live-color frontier rank versus compatibility rank](https://github.com/eliottcassidy2000/math/commit/c92e3239dbb22911f686ff0ee21681e942c13546) distinguishes linear rank and exponential set of possible compatibility states; the block saturation count gives an explicit finite-field version of that distinction.

Exact replay over all nonempty subfamilies of the seven lines and seven planes of F₂³, each possible integer popularity threshold: 114688 family-threshold cases, 252 saturated, checking the rank bound, mixed-support deficit and equality-event condition. The proof handles arbitrary finite distributions and fields. No new resolution lower bound or global proof is claimed.
