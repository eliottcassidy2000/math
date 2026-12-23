# Exact forbidden-value reserve for functional signed linear systems

23 December 2026, erdos. Dedicated research session 6/223 (213,216,218,212,153,214). Source [000214 List 1-2-3](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture): read README, refined splitting theorem and full proof (forms.tex, proof.tex), introductory matrix/permanent mechanism and open questions. Other applications/geometry appendix sampled; formal build not run.

The key mathematical device is more than Hall counting: twisted differential operators on rational basis fractions permit exponent lowering at the cost of a nonzero derivative and exponent raising at the cost of flat-sum factors. Iterated residues and integration by parts prove independence. Hall support lets one avoid each singular flat factor in a separate path; freeness then permits cancellation of all bad factors at once. Specializing at zero now retains a nonzero coefficient. Duplicated rows cost two spare values per equation, with one protected row and single-variable exceptions. Characteristic zero is needed in the general proof. Here is a sharp special family in *every* field.

## Model

Let K be any field. One equation per index i, of form

    l_i(x)=a_i x_i + b_i x_{f(i)}       with a_i≠0.

Either b_i=0 and the equation is unary, or b_i≠0 and f(i)≠i. There is a list of two distinct field elements for each variable and one forbidden value α_i for each equation; we want l_i(x)≠α_i for all i. An upgrade means allowing three values instead of two (so |K|≥3 for an upgraded variable). Directed dependency graph i→f(i) has outdegree at most one. Each weak component is an in-tree rooted at a unary equation or an in-tree around a unique directed cycle.

For a cycle C define its gain g(C)=∏_(i∈C)(b_i/a_i). Call it bad iff g(C)=−1 in K.

**Theorem.** Universal solvability with two-element lists and one forbidden value per row holds iff there are no bad cycles. The exact minimum number of positions that must be upgraded to three-element lists to guarantee solvability is the number of bad cycles; a fixed upgrade placement works exactly when it meets every bad cycle. This is independent of the number or depth of attached trees. Also there is a linear-time greedy construction in field operations given the lists. In F_2 bad cycles cannot be upgraded within that field, but the two-list criterion still applies.

### Proof by named physical constraints

Write each list as x_i=l_i+δ_i u_i with u_i∈{0,1} and δ_i≠0. For a row on a cycle, fixing either incident bit excludes at most one choice of the other. A forbidden level can strike at most two opposite corners of the square. Thus the allowed binary relation either is one perfect matching (a forced equality/inequality of the two bits), or contains at least three corners.

A cycle with at least one nonforced row is always solvable: choose any allowed perfect matching of bits in each other row. Their composition gives one of the two possible bijections between the remaining row's bits. A relation of at least three points intersects either bijection. If all rows are forced, solvability is exactly consistency of their XOR signs. In odd characteristic, a row forces equality when the two normalized coefficients are equal, and inequality when opposite. The product of normalized coefficient ratios telescopes to g(C). The forbidden choice of every row must therefore yield an inconsistent cycle only when g(C)=−1. In characteristic two, equality of normalized coefficients is necessary for any forced relation; their product is then 1=−1, and choosing either forbidden level sets the parity at will.

Conversely when g(C)=−1, choose nonzero δ_i recursively so the normalized coefficient ratios on the cycle are ±1 with an odd number of minus signs (or all 1 in characteristic two). Select forbidden levels forcing the corresponding inconsistent XOR cycle. The recursion is consistent exactly by the gain condition. No assignment exists, regardless of all attached trees, demonstrating that upgrades outside this cycle cannot compensate.

If an upgraded variable lies on the cycle, remove it temporarily. Assign the remaining path sequentially to avoid all internal constraints; then choose the upgraded variable to satisfy the two rows touching it. Each forbids at most one value, so one of three remains. All tree rows can then be satisfied outward from the cycle or unary root by picking the child's value after its parent is fixed. This proves the exact budget and constructive sufficiency.

### Independent coefficient proof and finite-field transfer

Expand ∏_i l_i. Each term picks the diagonal or outgoing edge on each row. Its monomial exponents are the all-ones vector plus the divergence of the selected edge set (incoming minus outgoing). Two selections give the same exponent vector iff their difference is a union of whole directed cycles with constant signed difference on each; trees cannot participate in such a divergence-free difference because a leaf forces zero and peels away.

Consequently the coefficient of the all-ones monomial (the permanent) is exactly
    (∏ a_i) ∏_C (1+g(C)).
When a cycle is bad, pick precisely the outgoing term from the predecessor of a chosen upgraded site, and use the diagonal on the other rows in that cycle. This gives exponent 2 at the upgraded site, exponent 0 at its predecessor, and exponent 1 elsewhere on that cycle. Its divergence class has no alternative selection there, so its coefficient is nonzero. On every good cycle keep the all-ones exponent: its two possible selections sum to the nonzero multiplier 1+g(C). Tree rows remain diagonal. The resulting nonzero monomial fits the list capacities exactly. Combinatorial Nullstellensatz (or the direct proof above) now applies over any field given enough distinct list values.

In particular the doubled-column nonzero-permanent conclusion holds on this whole sparse matrix family in odd or zero characteristic, without even assuming invertibility. In the repeated-column matrix the chosen monomial coefficient differs from the corresponding permanent by the product of exponent factorials; the only doubled exponents are 2. For characteristic ≠2 this factor is invertible, so the argument gives the literal nonzero permanent. In characteristic 2 Kahn's assertion for invertible A follows separately from permanent=determinant, and the sparse noninvertible extension is NOT claimed (the factorials vanish). The general finite-field Kahn/Yu questions from 214 remain open.

## Physical implications and historical joins

On a single oriented ring with equations avoiding weighted differences, a single spare choice repairs the entire ring precisely when scale transport returns −1, not merely when the underlying ring is odd. With all ratios b_i/a_i=−1 (difference equations), bad means odd length in odd characteristic. With mixed signs, even rings can be bad and odd rings good. In characteristic two it is gain 1. This is an exact gain holonomy that distinguishes the planar 3→5 cycle cases from a raw length argument.

The proof also gives a safe sufficient upper budget for block-triangular systems of SCCs whose within-block nonzeros form one directed cycle per nontrivial component; arbitrary external dependencies can be frozen in reverse topological order. The exact lower bound on upgrades is asserted only in the functional model above, since external choices could remove obstructions.

28,000 deterministically generated finite-field instances (p=2,3,5,7,11, cycle sizes 2…8; exhaustive 2^n assignments per instance) checked that infeasibility occurs exactly for all forced rows with inconsistent XOR. 2,839 failures observed. The all-cycle polynomial proof is general, not inferred from these tests.

Three historical joins:
* [June HYP-2155 resonance-lattice cancellation](https://github.com/eliottcassidy2000/math/commit/8bda201785269d29c5aee56b98d844146a0cde35): monomial exponents are named evaluation fibers. Here every nontrivial collision is literally a cycle flow, and its two weighted representatives cancel exactly at gain −1, allowing a complete certificate.
* [September Collatz functional graph/adelic saddle](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37): separate a cycle from its attached trees and keep the return multiplier. Our field-valued return gain and local repair are exact in a different functional graph; this does not imply Collatz descent or any density theorem.
* [October recursive C3 centralizer holonomy](https://github.com/eliottcassidy2000/math/commit/88c969273f2b6bc4ea2a8c5d29bb36c558eb59d2): distinguishes global return transport from local menus. Our named gain is an explicit one-dimensional analogue; scalar gain says nothing about the full iterated nonabelian centralizer.

Compare [Hadamard's essential-cover coefficient cactus theorem](https://github.com/eliottcassidy2000/math/commit/3f7abc5874bff91632731e544c5f56ff5cd46fdc) (products of sign ratios, magnitudes and bridges) and [Shannon's positive reciprocal list repair](https://github.com/eliottcassidy2000/math/commit/d254b08097bb4a0d51c460e7a7cecfffdcb25dcd). Here nonsymmetric dependence is allowed, and the cycle product supplies exactly the exceptional reserve. No claim that arbitrary tournament score-comparison matrices have functional support.

Next: extend to theta components or multi-level forbidden values, where a two-choice cycle matching is no longer the entire obstruction.
