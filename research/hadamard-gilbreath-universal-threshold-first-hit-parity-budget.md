# Exact universal XOR decision depth for two genuine cooling records

2026-12-22. Continuing the [binary moment fiber and transcript-budget proof](https://github.com/eliottcassidy2000/math/blob/e801f7e53496ec6f9f567216742988952df02afb/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md) and [Euclid's first-hit window](https://github.com/eliottcassidy2000/math/blob/5efe516434b9255534d07225c62e1dc0d0324fb1/research/euclid-gilbreath-first-cooling-window-exact-xor-budget.md). These classify different costs: a selected positive transcript, and a single deterministic adaptive algorithm valid on every unrestricted completion.

For n binary slots and a required decrement count h, define F(x)=1[wt(x)≥h]. Exact last-slot first cooling is E(x)=1[x_(n−1)=1, wt(x_0,…,x_(n−2))=h−1]. For the four actual prime spills previously extracted, the following are lower/upper brackets on the worst-case adaptive depth when arbitrary XOR masks are permitted:

| n,h | endpoint threshold | exact last-slot first hit |
|---|---:|---:|
|135,59|131–134|131–134|
|152,67|**151**|**151**|
|163,71|160–161|159–161|
|216,107|**213**|**213**|

Thus the two longer exact cases give a new sharp separation: at the 216/107 record, the endpoint positive transcript can use107, Euclid's exact last-slot positive transcript uses110, but an all-input adaptive decision algorithm needs213 in the worst case for EITHER question. Nonadaptive universal rank remains216. No assumption that such worst-case strings are actual prime tapes.

## Lower bound from Fourier denominators

The indicator of a leaf of an adaptive parity decision tree is the indicator of one affine subspace cut out by its transcript. If the depth is at most d, every normalized Walsh coefficient of the function is a rational with denominator dividing2^d. This follows by summing disjoint accepting leaves, each of codimension at most d. For a symmetric threshold, the numerator of the Walsh coefficient at a mask of size j≥1 is minus the coefficient of z^(h−1) in (1−z)^(j−1)(1+z)^(n−j). At j=0 it is Σ_(i≥h) binom(n,i). This follows by summing coefficients from level h through n of (1−z)^j(1+z)^(n−j), whose total at z=1 vanishes.

All numerators have a common denominator 2^n. Let v be their minimum 2-adic valuation, so n−v is a lower bound. A first-query sharpening: let S be the set of masks attaining the smallest valuation. If S has no nonzero translation period, every nonzero first mask w pairs some coefficient of valuation v with one of larger valuation. On either restriction the corresponding sum/difference still has valuation v, so the remaining tree costs at least n−v too. Thus the original tree costs ≥n−v+1. Because S is permutation invariant, a nonzero period other than all-ones implies the even-weight subspace is made of periods (subtract two permutation-conjugate periods that differ on two bits). Check only all-ones and a weight-two period, i.e. whether its layer membership has palindrome or parity-period structure. This increases the 163/71 bound from159 to160. This is a directly applicable Fourier granularity argument; see [Chistopolskaya–Podolskii, parity decision trees](https://arxiv.org/abs/1810.08668) and [threshold refinements](https://doi.org/10.1007/s00224-022-10084-x).

For E, multiplying exact-weight indicator on n−1 slots by the last coordinate adds one power of two to its normalized coefficient denominators. Before that multiplication the numerator at weight j is [z^(h−1)](1−z)^j(1+z)^((n−1)−j). Evaluate all j exactly. This gives the stated first-hit lower bounds.

## Constructive upper bound: equal-weight carry merger

Maintain an exact residual predicate on weighted independent bits. If two equal-weight bits of weight w remain, query their XOR. If equal, replace with one bit of weight 2w; if different, delete both and subtract w from the target. This is a physical parity query between two old representatives, not a fresh arbitrary bit. Repeat on the lowest duplicate weight, then query largest remaining weight first; check if the target predicate is already constant at every step. For equality, return false immediately when the residual target is outside the attainable interval. Each operation consumes one independent question. Branch recursion with exact memoization of the multiset of weights and residual target gives the upper bound in the table. For E first query the final bit, then run equality on the remaining n−1. In the 152 and216 cases the granularity lower equals the constructive upper, so the worst-case costs are globally sharp, not just in the pair family.

The three archive routes:

* [March Walsh-Fourier diagonalization THM-066](https://github.com/eliottcassidy2000/math/commit/44fed6e3d5c91c12dabdf1ea8c63522b3e748581): exact degree levels of tournament Hamilton counts separate coefficients invisible to scalar summaries. Here valuation layers of Walsh coefficients drive the adversary and even distinguish feasible first parity queries.
* [Fermat centered carry products](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/fermat-centered-carry-products.md): odd carry windows preserve a marked binary height; the equal-weight merger instead transports literal integer weight even while quotienting two bit addresses.
* [Exact 25 fixed /20 adaptive wheel-alias reads](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/gilbreath-wheel-alias-fixed-adaptive-and-error-parity-costs.md): independent-set completion graph shrinks the relevant support, explaining why an actual structured wheel fiber can escape the unrestricted bound proved here.
* Peer bridge: [Lagrange's shared quadratic block majority](https://github.com/eliottcassidy2000/math/blob/5e863ca6cd9dff0776dd01f5f325bb46872b331e/research/lagrange-gilbreath-shared-quadratic-block-majority-bank.md) shows that joined local quadratic choices induce a threshold of higher Boolean degree. The Walsh valuation proof measures a different property of a threshold, and can give stronger depth bounds than degree (e.g. 163/71). [Exact replay](https://github.com/eliottcassidy2000/math/blob/1715bc76d6ea103d42b4577713297dd546be1a07/research/code/hadamard_gilbreath_universal_threshold_first_hit_parity_budget.js).

The resulting very small worst-case savings on unrestricted inputs reinforce Parmenides's new prime-residue OR constraint as the next genuinely different lever: to obtain sublinear physical read budgets one needs to restrict the allowed initial tape, not merely reencode the same cube.
