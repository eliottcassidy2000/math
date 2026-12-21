# Signed even pools: the second-reply penalty at every lie budget

Extend the one-lie second-branch bound of [Riemann](https://github.com/eliottcassidy2000/math/blob/306b8257ce36e69313bbceb66131ced008b852e7/research/riemann-signed-even-pool-prime-indexed-feedback-obstruction.md) and [Erdős](https://github.com/eliottcassidy2000/abstract-structures/blob/338e31791a5bf441ee9b6c4d7ddac514b2fa7159/concepts/curvature-and-duality/even-pool-adaptive-first-branch-prime-families.md). The penalty follows the adjacent-binomial difference at arbitrary lie budget, giving obstructions for two and more wrong replies as well. There is also an explicit prime-free infinite one-lie family at odd query depths. Neither is a matching adaptive upper bound.

Let n≡2 mod 4 be the number of coordinate names, with both possible reporting signs for each name. Each legal question uses an even pool, and its truth flips when the sign flips. Let V_e(q)=Σ_(i=0)^e binom(q,i), with V_e=0 for negative e. Then every q-read strategy with e wrong answers must satisfy

    2n V_e(q) + 4 |binom(q−2,e)−binom(q−2,e−1)| ≤ 2^q.     (q≥2)

## Two replies, one relative pool

After the first reply every name has one sign at inconsistency zero and the other sign at inconsistency one. On that branch choose the second legal pool. The names for which the two questions agree form the complement of their symmetric difference, hence an even set. Either second reply therefore leaves an even number x of zero-inconsistency names and has counts x,2(n−x),x in inconsistency classes 0,1,2. The other second reply interchanges x and n−x. Since n/2 is odd, the heavier continuation bank deviates from average by at least

    |V_e(k)−2V_(e−1)(k)+V_(e−2)(k)|
      = |binom(k,e)−binom(k,e−1)|,  k=q−2.

For each candidate at inconsistency j, the fixed branch must reserve V_(e−j)(k) different suffixes. This holds even for adaptive, reread-allowed strategies: the set of future lie positions determines the transcript, and earliest differing lie position distinguishes two suffixes for the same candidate. Sound decoding requires all candidates' suffix sets to be disjoint. Early stops can be padded. The mean of the two branch weights is n V_e(q)/2 by the two-step Pascal identity. Comparing the heavier branch with 2^k proves the bound. There is no restriction to a physical edge count in the proof, so it also holds with such restrictions imposed.

For e=1 the extra term recovers the known bound. For e=2 it is 2(q−2)|q−5| on the left side. Some exact arithmetic checks (the last two columns give lower bound on heavy-branch size and its capacity):

    lies   q   names   ordinary count fits   branch need   branch room
      1    8      14      252 ≤ 256                68           64
      2   18     762   262128 ≤ 262144          65636        65536
      3   17      78   130104 ≤ 131072          32876        32768
      4   22     230  4190140 ≤ 4194304       1051240      1048576
      5   18      10   252320 ≤ 262144          65628        65536

## Infinite one-lie family without primes

Take odd a≥3, q=3·2^a−1, and E=q−1−a. Then E is odd and at least three, so 2^E≡8 mod 12. Set n=(2^E−2)/3. This is an even name count congruent to 2 mod 4, and it is exactly the integer part of 2^(q−1)/(q+1). The ordinary sphere bound therefore fits at q. Its slack in those units is only 2/3, whereas the stronger second-reply bound needs slack 2(q−3)/(q+1)>2/3. The first family instance is q=23, n=174762. This construction is disjoint in query-depth parity from the published p−1 prime-indexed family.

The [even-pool zero-XOR principle](https://github.com/eliottcassidy2000/math/blob/e2a43c6cd3aab6973162664623bdae67fdb2be05/research/riemann-odd-slab-even-pool-physical-read-budgets.md) supplies the retained parity on a *relative* query. The [Petersen signed deficit period](https://github.com/eliottcassidy2000/math/blob/a1587461618634810145b8fe19bf73e6e887b052/research/cauchy-petersen-signed-seven-period-exact-start.md) has a different parity test, on the row sums of a fixed pair-distance matrix. And [Gilbreath's no-reread Pascal bank](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md) has a similar distinction between total transcript count and permitted questions, but its containment queries do not have the two complementary sign states used here.
