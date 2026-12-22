# The second shore correction in every fixed exponent-four rank

Let G=C4^a × C2^b, q=2^a >= 2, s=|G[2]|=2^(a+b). Let N count shortest signed-walk extinction words, using the anchored Hamilton-listing criterion of [Lagrange](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md). In this abstract carrier, for fixed q and growing s, the exact second coefficient is

    N / [(q−1)! (s!)^q / s]
      = 1 + 2(q−1)/s + (2q^2+3q−2)/s^2 + O_q(s^−3).

This extends [Erdos's first correction](https://github.com/eliottcassidy2000/math/blob/0998de03289a860f40370c2c742fcecb3998dd98/research/erdos-gilbreath-exponent-four-shortest-word-shore-concentration.md) and [Hardy's q=2 expansion](https://github.com/eliottcassidy2000/math/blob/f2f2152e0718998f8d9a695d23691ba8410f0214/research/hardy-shortest-extinction-c4-shore-run-second-order.md). At q=2 the second coefficient is 12 in the s normalization, or 3 in the s/2 normalization; q=4 gives 42. This is not about actual prime gaps.

## Uniform tail bookkeeping

The q cosets of G[2] are shores. Each transition between different shores has a nonzero doubled difference h in G[2]. The map from shore differences to h is injective. A used partial shore must be invariant under every doubled hop while it remains paused. For an upper bound retain just the departure condition after each unfinished run.

In a uniform random order on one shore, suppose an exposed prefix of size 2u is A and the next named cut must give an invariant prefix of size 2v for an involution h. The h-pair saturation of A touches r≥u pairs, so the conditional probability is binom(s/2−r,v−r) / binom(s−2u,2v−2u), largest at r=u. Iterating, with M=s/2, for run half-lengths u_1,...,u_k the total probability is no greater than multinomial(M;u_i)/multinomial(2M;2u_i). All lengths are even by the departure conditions. This is exactly the probability if one common involution is used throughout on this shore. Front anchoring does not change the bound or the exact probabilities below: translate all labels within the first shore by an element of G[2].

With q fixed, summing over shore patterns costs at most a q-dependent constant times q^(sum(k_i−1)). For one shore the sum of weighted bounds with at least j extra runs is O_q(M^−j), for every fixed j. Indeed, the one-shore majorant splits off its first run with kernel
    B_M(u)=binom(M,u)/binom(2M,2u) ≤ 1/binom(M,u).
Its all-run generating sum at weight q is uniformly bounded: the recursion is at most 1+q sum_{1≤u<M} B_M(u) times the previous maximum, and the sum is O(1/M), giving induction past a fixed M. For the j-tail use the recurrence with the (j−1)-tail in residual size M−u; it vanishes if M−u<j. In u≤M/2 use the induction bound and sum B_M=O(1/M). In u>M/2 sum 1/binom(M,M−u) over M−u≥j to get O(M^−j). The inverse-binomial tail bound follows by separating the endpoint j and summing the remaining at most M terms bounded by 1/binom(M,j+1). Therefore all patterns with three or more extra runs are O_q(s^−3) relative to the no-return count. The same weak multinomial bounds for one or two extra runs allow discarding compositions with at least three half-pairs outside the largest run: put k outside the largest run, and sum O(k+1)/binom(M,k) for k≥3, k≤2M/3; isolate k=3,4, then use binom(M,k)≥binom(M,5) for the remaining O(M²) weighted terms.

## One extra run

Only an interruption A B A with a single intervening shore contributes at order s^−2 or larger. All other interruptions impose invariance under two independent doubled hops; their proper invariant prefixes are unions of four-sets, and their contribution is O_q(s^−3) by the same binomial comparison. For the single intervening shore, both endpoint half-lengths 1 contribute 1/(s−1), both endpoint half-lengths 2 contribute 3/[(s−1)(s−3)]. Per normalized shore pattern the probability is 2/s+8/s²+O(s^−3). There are q−1 such patterns per no-return pattern (count without fixing the first shore, then divide by q). This gives the coefficient 8(q−1).

## Two extra runs

Only two half-pairs outside the largest runs are relevant.

- **One shore used in three runs.** If the small two-element runs are first and last, the first and last pauses must each consist of a single intervening shore. The pattern is A B A C A with B,C distinct. The two pair constraints have joint probability s^−2+O(s^−3): the first random two-set is a pair in its own direction with probability 1/(s−1); deleting it destroys at most two of the alternate pairing's s/2 pairs, so the second probability is again 1/s+O(s^−2). When both small runs are at the same end, reverse to put them first. The first two-set must be a pair, and before the third run the four-set must be invariant under the departure direction to a different shore. That uniquely forces the rest of the four-set, at an extra O(s^−2) cost. The number of good patterns, divided by q!, is q(q−1)(q−2)(q−2)!/q!=q−2.
- **Two shores used twice.** Either choice of short end in either shore gives probability 1/(s−1)^2, and each interruption must have just one intervening shore. Fix an unordered pair A,B. The interruption triples are either disjoint, using distinct singleton middle shores, or overlap as ABAB/BABA. Multiplicities per pair are (q−2)(q−3)(q−2)! and 2(q−1)! respectively. After dividing by q!, the normalized counts are (q−2)(q−3)/2 and q−1. Multiply their sum by four for the short-end choices.

Adding the second coefficients gives 8(q−1)+(q−2)+4[(q−2)(q−3)/2+q−1]=2q²+3q−2.
