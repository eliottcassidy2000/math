# Second shore-run correction for all fixed exponent-four ranks

For G=C4^a × C2^m, fix a≥1 and write s=2^a and 2M=|G[2]|. If H is the anchored shortest single-forbidden extinction count in the abstract signed-walk model, then
```
H = (s−1)! ((2M)!)^s/(2M) ·
    [1 + (s−1)/M + (2s²+3s−2)/(4M²) + O_s(M^(−3))].
```
This refines [Erdős's first correction](https://github.com/eliottcassidy2000/math/blob/0998de03289a860f40370c2c742fcecb3998dd98/research/erdos-gilbreath-exponent-four-shortest-word-shore-concentration.md) and agrees with the [two-shore result](hardy-shortest-extinction-c4-shore-run-second-order.md) at s=2. It is not a prime-gap lift count.

## Set-up and error control

Count unanchored first and divide by |G|. Shores are cosets of G[2]. The doubled difference of shore labels assigns a unique element h in 2G to each difference; for a cross-shore hop h is nonzero. Whenever a shore is partial, its visited subset (and hence its complement) must be invariant under the translation for *every* hop until it is next visited. Each run has even size. The no-split weight is s!((2M)!)^s.

Use the run bound from Erdős: for a fixed shore composition M=u_1+…+u_j, its normalized weight is at most ∏w_(u_i)/w_M with w_v=(2v)!/v!, and the number of schedules with L extra runs is bounded by s! c_s^L for a constant c_s. Weighted composition tails with at least j parts are O_s(M^(1−j)) for fixed j, after normalization by w_M. Indeed the first-part ratio is at most 1/binom(M,u); split at u=M/2, apply the inductive tail bound on the remainder for u≤M/2 and the uniform bound on weighted compositions for u>M/2. In that latter range the remainder has size at least j−1, so the sum of inverse binomials is O_j(M^(1−j)). The uniform bound is the same first-part recurrence with total coefficient O_s(1/M). Thus all schedules with ≥3 extra runs cost O_s(M^(−3)). With two extra runs, only endpoint-pair splits or compositions with two one-pair runs and one large run can contribute at second order; with one extra run only splits off one or two pairs contribute. The discarded bounded-run terms obey the same inverse-binomial tail, or the unique-large-part estimate of the two-shore result.

## The four second-order mechanisms

1. **One split shore.** Rank one means the schedule has an A B A block, with no other member in the interruption: if all doubled hops use the same nonzero h, the shore walk alternates between exactly two shores. There are s!(s−1) such schedules. For the A split with min run size two, the fraction is 2/(2M−1); for min run size four, it is 2 binom(M,2)/binom(2M,4). Their combined expansion is 1/M+2/M²+O(M^(−3)). If the hops span rank at least two, even the four-element partial set must be a translate of the subgroup (or its complement), a fraction O_s(M^(−3)); a two-element partial set cannot occur.

2. **One shore split into three runs, both short runs at its ends.** The schedule has one block A B A C A with B and C different, since each short end is a pair and each interruption must follow its unique doubled hop. There are s!(s−2) schedules. A first pair with prescribed difference h_B and a last pair with difference h_C each cost 1/(2M−1)+O(M^(−2)) conditional on prior choices: at most two pairs of any fixed translation were deleted by the first pair. So the product is 1/(4M²)+O(M^(−3)). If the two short runs instead occur at the same end, the two partners again have to differ (the first two switches around each interruption each share the prescribed period of the corresponding two- or four-element set, and the argument below covers the possible larger interruption). More explicitly, the interruption next to the two-element partial set has one partner B. The four-element partial set after the next one-pair run, or the corresponding complement under reversal, must survive a hop to a different partner C, since B's run is already complete. An h_C-invariant four-set containing an h_B-pair must contain its disjoint h_C translate; only one remaining two-set works for the first hop into C. Thus that contribution is O_s(M^(−3)).

3. **Two split shores with disjoint interruptions.** Each partial pair restricts its entire interruption to one partner. Disjoint blocks A B A and C D C have all four labels distinct, hence contribute s!(s−2)(s−3)/2 schedules (unordered blocks). Four choices of short ends and two independent prescribed-pair tests give normalized contribution (s−2)(s−3)/(2M²)+O_s(M^(−3)).

4. **Two split shores with overlapping interruptions.** The only pattern is A C A C: both split intervals have exactly one intervening run, so proper nesting is impossible. There are s!(s−1) schedules. The pair in each shore is invariant under the same doubled difference, but their choices are independent across shores. Four choices of short ends give normalized contribution (s−1)/M²+O_s(M^(−3)).

Adding the second-order prices gives 2(s−1)+(s−2)/4+(s−2)(s−3)/2+(s−1)=(2s²+3s−2)/4. Anchoring does not change any ratio. For four shores the new coefficient is 21/2. The extra half comes from the three-run shore, which does not exist in the two-shore case.
