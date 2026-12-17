# Bounded changes of half-gaps give an indefinitely renewable leading-one rule

The [deep parity certificates](https://github.com/eliottcassidy2000/math/blob/d037c590b7e8fee9345ff85fa8bce6935b614a38/research/gilbreath-prime2-deep-anchor-65536-double-weight.md) and the [exact reverse-fold hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) price later odd mass. There is one class where this protection renews **at every depth indefinitely**, without any bound on the half-gaps themselves.

**Theorem.** Start an increasing integer sequence at 2,3, with positive half-gaps g₀,g₁,… from 3 onward. Suppose g₀=1 and |g_(i+1)−g_i|≤2 for all i. The normalized leading-one property holds on all rows if the first nonzero half-gap change has magnitude one (or there is no change). If the first change has magnitude two, it already breaks the leading one on that append. In particular the actual prefix 2,3,5,7,11 can be completed by **any** positive half-gaps changing by at most two per step, and the leading column stays one without restriction on their size. The claim concerns arbitrary integer completions with this roughness constraint, not all primes.

## A three-value edge lemma

Apply iterated absolute differences to a finite word w over {0,1,2}, with at least one entry 1. Let a_i be its right-edge drivers, starting with the final top-row entry. Then every a_i satisfies

    a_i ≤ 1 + Σ_(j>i) a_j,

and at least one a_i is odd. This suffices for the entire reverse-fold entrance band [0,1+Σ a_i], on either parity.

Indeed, suppose a_i=2. Start with that one-cell even slice and go backward through its cone. If an output slice is all even, its input slice has constant parity because each two adjacent inputs differ by an even number. If the output slice contains a 2, the input cannot be all odd: the only odd alphabet value is 1, which would give only zeros. Thus the input slice is all even, and it contains a 2 to supply the output maximum. Inducting back to the top shows that its entire dependency window lies in {0,2}.

Thus the first i+1 right-edge entries are all even, because every difference in that dependency window stays in {0,2}. Yet the complete right-edge parity cannot be identically zero: the inverse Pascal map from the right-edge parity vector to the top row over F₂ is triangular with unit diagonal. Since w contains a 1, some odd driver exists strictly later than i. It supplies the one unit needed to protect a_i=2. Entries 0 and 1 are automatically protected. This is an endpoint-sensitive consequence of the [top-height retirement lemma](https://github.com/eliottcassidy2000/math/blob/b3626ecc9f86809f31cef32cbf642af2db8c7919/research/littlewood-gilbreath-top-height-retirement-actual-prime-gaps.md), not a bound on a generic unrooted long run.

## Applying the lemma to an unbounded half-gap row

For a verified prefix ending at an odd member, the old right-edge half-gap drivers start at g_n and continue as the right edge of w=(|g₁−g₀|,…,|g_n−g_(n−1)|), as above. On appending the next half-gap x, the first fold is |x−g_n|. It can be at most 2 by hypothesis, even though g_n and x can be arbitrarily large. After the first magnitude-one change, w always contains a 1 and is always in {0,1,2}. Hence the rest of the entrance accepts every input up to at least 2. Induct to get every append and the leading-one boundary. Before the first change, the half-gap row is constant 1 and w is all zero; then the first fold is itself the unaltered terminal half-gap tip. A change of 0 or 1 passes, and a change of 2 gives new full apex |2·2−1|=3. The first actual nonzero change is 1 at the append of prime 11.

For example, taking g_i=i+1 from the start grows without bound and still gives every leading one. The assumption is genuinely stronger than any Cramér upper bound for prime gaps: it controls successive changes rather than gap size, and actual primes are not restricted to it. The [small-gap initialized drain certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/da80947df07d5ffb3159b3c52a4455295a6b7bb9/research/gilbreath-rooted-previous-edge-height-staircase.md) controls finite arbitrary appends at much larger cap using a different, nonrenewing budget. Here renewal is exact because every surviving hot driver consumes the parity of its entire dependency window, forcing the needed parity witness to lie strictly deeper.
