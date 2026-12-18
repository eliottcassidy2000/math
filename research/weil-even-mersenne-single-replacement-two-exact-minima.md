# The first two displacement costs of an even Mersenne one-replacement trade

Let m=2t≥4, A=2^t, N=A²−1. Among pairs of perfect packings that replace exactly one progression in a named layer, an address displacement h has the [dyadic window cost](https://github.com/eliottcassidy2000/math/blob/4ae95a1a3e48c90395a17e9ea188f10ae7678bdb/research/heraclitus-even-mersenne-empty-leave-trade-distance.md)

    C(h) = sum_(k=0)^(2t−1) min(2^k, dist_N(2^k h)).

It counts old progressions replaced, summed over layers. Evaluate the formula first on all nonzero h, without asserting physical feasibility.

* The smallest value is **2A−2**, only at h≡±A.
* The second smallest distinct value is **5A/2−2**, only at h≡±A/2 or ±2A.
* The first is realized by actual packings whenever m≡2 mod 4, hence is the exact minimum over trades with at least one one-replacement layer in those clock lengths.
* On the [interval-to-movable-endpoint family](https://github.com/eliottcassidy2000/math/blob/86468fbd4b6412726a03765598db22bb8db2e37a/research/cauchy-even-mersenne-full-packings-dyadic-window-criterion.md), the exact minimum is the first value when m≡2 mod 4 and the second when m≡0 mod 4. Other configurations at m≡0 mod 4 could still realize the first value. Trades with no one-replacement layer are not covered.

## The middle split

Write d_k=dist_N(2^k h) and r=d_t. The cycle distance obeys d_(k+1)≤2d_k, with equality whenever d_k<N/4.

If r<A, no wrap occurs from t through the final term: even the largest possible penultimate value is at most (A−1)·2^(t−2)<N/4. The entire suffix therefore contributes (A−1)r. For r≥3 this exceeds 5A/2−2, since A≥4. If r=1 or 2, inversion of 2^t modulo N yields h≡±A or ±2A respectively. For h=2^a with 1≤a≤2t−1, the first 2t−a terms saturate their cutoffs, and the last a terms are 1,2,…,2^(a−1). (The largest pre-wrap distance is N−2^(2t−1)=2^(2t−1)−1, still at least its cutoff 2^(2t−1−a).) Their total is 2^(2t−a)+2^a−2. The two small r cases give the stated values.

If r≥A, all cutoffs through k=t are saturated by the inequality d_k≥r/2^(t−k). They already contribute 2A−1. Put u=d_(t+1), which is positive. If u≥A/2, the next term alone takes the total strictly above 5A/2−2. Otherwise there is no wrap in the remaining t−1 terms, none reaches its cutoff, and their contribution is (A/2−1)u. Equality at the second value requires u=1, equivalent to h≡±A/2. This proves both minima and all equality cases.

## Realization and scope

For the interval with its zero endpoint free, the cited window criterion allows exactly those nonnegative addresses with binary ones only in odd positions (starting at position zero). It therefore allows A when t is odd, and A/2 and 2A when t is even; all these addresses are ≤2N/3. When t is even, A is forbidden by its bit and N−A has an even-position bit, so both first-minimum displacements are missing relative to the zero endpoint. The law for arbitrary successful displacements never asserts a successful address when given only a window cost.

Archive comparisons: the [local-update winding ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) suggests choosing a phase where no wrap is possible; the [residue-versus-exact-return card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-alias-vs-exact-return/archive-notes.md) suggests pricing the smallest distances only after checking the wrap cutoff; the [period-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates the formal displacement from an actual binary packing. The result is a finite equal-demand trade law, not a prime-gap or Gilbreath estimate.

Exact replay enumerated all displacements for m=4,6,…,18, recovering both minima and precisely the prescribed signs and powers at each. At m=4 the formal values are 6 and 8 and the family realizes 8; at m=6 the values are 14 and 18 and the family realizes 14.
