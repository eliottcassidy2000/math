# All abelian two-groups: even shore runs and exact first correction

2026-12-22. Sharpens our [fixed quotient asymptotic](https://github.com/eliottcassidy2000/math/blob/130945613f42840b4ea8b7b9b5347ef5e2c337a2/research/erdos-gilbreath-fixed-quotient-shortest-word-torsion-concentration.md). In particular the earlier square-root binomial estimate was unnecessarily weak: transported shores cannot create odd partial occupancies.

For a finite abelian 2-group G put K=G[2], h=|K|, Q=G/K, q=|Q|. Let C(G) be the shortest signed extinction count, equivalently the anchored legal Hamilton-prefix listing count. Define t(Q) as the mean number of consecutive differences of order precisely two in the uniformly chosen legal quotient listing (anchored or unanchored gives the same mean), and t({0})=0.

**Theorem.** At fixed q, as h grows,

    C(G) = C(Q)(h!)^q/h * [1 + 2t(Q)/(h-1) + O_q(h^-2)].

For Q elementary abelian, t(Q)=q-1. For Q nontrivial cyclic, t(Q)=q/2. Thus for C8 x C2^m the relative first correction is 4/(h-1), not 6/(h-1) as would result from pretending all four shore jumps were free.

## 1. Parity is preserved even under shore transport

By the [Hamilton-prefix criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md), a transition between distinct shores requires the previous visited prefix to be invariant under the nonzero doubled hop t, determined entirely by its shore difference.

Claim: at every change of shores the number of visited vertices in **each** shore is even. Initially all are zero. During the next run only the active shore's occupancy changes. If t belongs to K it is a fixed-point-free involution within that shore, so the new active occupation is even. If t does not belong to K it transports that shore to another, whose occupation is unchanged and even by induction. Invariance forces equal occupancies. This proves the claim. The final run ends at a full shore of even size. Consequently every run in every legal listing has even length, for arbitrary exponent.

## 2. Uniform multiple-run remainder

Set h=2M. Suppose a run begins with 2v unused vertices in the active shore and ends with 2(v-u) unused. If t belongs to K, the new remaining set must be a union of t-pairs. There are at most binom(v,v-u) choices. If t lies outside K, invariance uniquely determines that set as a translate of the remaining vertices in a distinct already specified shore. One is no greater than binom(v,v-u). Thus the same conditional ratio as in the exponent-four proof applies,

    binom(v,u)/binom(2v,2u).

This holds for every departure and every fixed schedule, including the trivial bound one at a final full run. Multiplying telescopes to prod w_(u_i)/w_M per shore, with w_u=(2u)!/u!. There are at most q! [q(q+1)]^L schedules with L extra runs. Weighting each extra by the fixed c=q(q+1), the recurrence

    B_M=1+c sum_{u=1}^{M-1} [w_u w_(M-u)/w_M] B_(M-u)

satisfies B_M=1+O_q(M^-1); subtracting its linear-in-extra-run term leaves O_q(M^-2), since w_u w_(M-u)/w_M<=1/binom(M,u), with endpoint terms O(M^-1) and interior sum u=2,...,M-2 of order M^-2. This is the same bounded induction as in the [exponent-four proof](https://github.com/eliottcassidy2000/math/blob/0998de03289a860f40370c2c742fcecb3998dd98/research/erdos-gilbreath-exponent-four-shortest-word-shore-concentration.md). Expanding across q shores shows all schedules with at least two extras, as well as one-extra schedules with both parts of the split shore at least four vertices, contribute O_q(M^-2) relative to (h!)^q. Thus the multi-return regime is indeed negligible at first order, correcting the weaker possibility left open in the previous note.

## 3. Exact leading return is sourced by an involution hop of Q

With one extra run, only one shore A is ever partial. Consider the leading cases: its first or last run has two vertices (M>=3). While A is partial every doubled hop must belong to K, since no other shore has the same partial size. Moreover each must equal the unique difference between the two-element prefix or complement in A. The doubled map Q -> 2G is an isomorphism. Hence the shore sequence while A is partial alternates between A and exactly one other shore B, with B-A nonzero in Q[2]. Since all other shores occur once, it is exactly A B A.

Contract A B A to A B. At the arrival in A, the full shores and incoming hop in the quotient are unchanged. The hop A to B has doubled difference zero in Q. At departure from B, the previous full shore set is unchanged from the original schedule and the doubled hop to the next shore is the same as from A, because 2(B-A)=0 in Q. Hence the contracted quotient listing is legal. Conversely, take any legal quotient listing and any adjacent step A to B of order two. Replacing it by A B A satisfies all prefix criteria if the two-element endpoint of A is a pair under the corresponding doubled lift t in K. This pair condition has probability (h/2)/binom(h,2)=1/(h-1) in the uniform permutation of A. The two unequal endpoint splits are disjoint and there are no other leading cases.

There are q C(Q)(h!)^q unsplit unanchored listings. The leading return contribution divided by this is exactly 2t(Q)/(h-1). Divide the entire count by hq to anchor. QED.

## 4. Cyclic and elementary projections

At every odd-sized prefix of a legal quotient listing, its translation stabilizer is trivial: every nontrivial translation has even-sized orbits. Therefore the next nonzero step must have order two. There are q/2 such forced steps for any nontrivial Q. For cyclic Q the unique involution pairs every consecutive pair of sites in the listing, so no additional involution hop can occur across those disjoint pairs (it would return to a used vertex). Therefore t(Q)=q/2 exactly. For elementary abelian Q every nonzero hop is an involution, giving q-1. This shows how the relative first correction measures the actual quotient's recursive symmetry rather than just its size.

## Three archived mechanisms

* [June self-dual middle parity note](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/07-reflections/the-self-dual-middle-where-parity-lives.md) isolates where order-two pairing changes the inference. Only the pairing lens is used, not the corrected historical coverage claims; the even-run law here has its own induction.
* [October 13/4 valuation-cycle gain lift](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/hamiltonian_observer_restrictions_20261023/history/VALUATION_CYCLE_GAIN_LIFT.md) separates a representative swap from a new base step. Here the A B A excursion has an exact contraction preserving the quotient criterion, with the named pair giving its fiber multiplicity.
* [September LRC native composite wedge](https://github.com/eliottcassidy2000/math/blob/7dd2a29505da715f4b364b30a11df2894e6433dd/05-knowledge/results/continuing10_20260907_lrc_composite_wedges.md) keeps certificates on the same actual carrier instead of pooling projected overlap minima. Here all partial occupations must simultaneously obey each transported prefix, which forces even counts, not merely even total cardinality.

All claims concern the abstract signed-walk carrier, not prime adjacency or a proof of Gilbreath.
