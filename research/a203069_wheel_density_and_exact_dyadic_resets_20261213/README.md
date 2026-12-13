# A203069 has arithmetic reset blocks, not only bounded jumps

[A203069](https://oeis.org/A203069) starts at 1 and chooses the smallest unused positive integer whose sum with the preceding choice is odd composite. The parity of a(n) is the parity of n. Here are two separate results: an **unconditional analytic rate** based on wheels, and a **positive-density reset result** using the supplied sharp displacement bound |a(n)−n|≤8. Neither needs the sharper bound 11 on successive differences.

## A finite wheel proves permutation, with an analytic rate

Let P be a finite set of odd primes, M their product, and δ=1−product_(p∈P)(1−1/p). On the required parity track, the residues of x+y modulo M run uniformly as y increases by two. A fraction δ of candidates have a sum divisible by some p∈P. Except for at most |P| sums equal to a prime in P, those candidates are guaranteed legal. At step n only about n/2 candidates of the right parity have been spent. Therefore
`a(n) ≤ n/δ + O_P(1)`.
This needs neither a prime-counting theorem nor a conjecture on primes in progressions.

Suppose m has not appeared in the first N terms. There are N/2+O(1) occasions where the next parity would allow m. The distinct predecessors are all at most N/δ+O_P(1). For m to be rejected as prime on one of those occasions, its opposite-parity predecessor must lie in the non-wheel fraction 1−δ, apart from finitely many equal-prime exceptions. Thus the number of rejections is at most (1−δ)N/(2δ)+O_P(1). On each other occasion m was eligible and the greedy rule had to choose a still-unused number smaller than m, of the same parity as m. There are at most m/2 such withdrawals. Consequently
`N(2δ−1)/(2δ) ≤ m/2+O_P(1)`.

Already P={3,5,7} gives δ=19/35>1/2, so no fixed m can be omitted: this is an elementary permutation proof. More quantitatively its inverse obeys a^(-1)(m)≤δm/(2δ−1)+O_P(1). Taking finite wheels with δ arbitrarily near one gives a(n)=n+o(n) in both directions, using only Euler's elementary product argument. This sharpens the elementary linear method in the [seminar's mod-six note](https://github.com/eliottcassidy2000/translations/commit/b0eb7dad884395781d8d828f1d001028712907a4), without claiming a new proof of the finite displacement constant.

## Eight steps flush the queue

Use the supplied displacement bound. Immediately before position n, all previously used values lie below n+8, and every value below n−8 is already used. On each parity track the number used is exactly the natural number of positions of that parity before n. The previously used set lies inside that many slots plus **four** further slots on the same parity track. If the next four visits to each parity are unrestricted smallest-unused visits, the entire prefix on each track fills: at most four missing values remain inside its extended prefix and the visits fill them before choosing anything larger. Thus after eight such steps, the full prefix is exactly [1,n+7]. Continuing unrestricted visits gives a(t)=t.

For L consecutive identity positions, it suffices to make every odd integer in [2n−17,2n+2L+29] composite. At each of the steps t=n,…,n+L+7 the predecessor lies in [t−9,t+7]. The smallest unused number of the necessary parity is in [t−8,t+8], because nothing below that interval is unused and it is no larger than a(t). Its sum with the predecessor therefore lies in the displayed window. The window makes the visit unrestricted.

Set M_L=lcm of the odd integers 3,5,…,2L+49. If n≡10 mod M_L and 2n−20>0, every required odd sum is (2n−20)+j for one of these odd offsets j. Each is divisible by j and larger than j. Hence a(t)=t throughout [n+8,n+L+7].

Because M_L is odd, any desired congruence for n+8 modulo any power of two can be imposed independently by the Chinese remainder theorem. Thus, taking L=64 and n+8≡1 mod64, there is an explicit positive-density progression of **aligned 64-position identity blocks**. Positive density here is relative to the possible start indices for each fixed L and alignment, not a uniform lower bound as L grows.

## What does and does not transfer to the 64-row seam

On each such block **all** opposite-parity pairs, not only consecutive ones, have composite sum: the largest such pair sum is smaller than the upper endpoint of the same CRT window. The induced arithmetic graph is exactly K_(32,32), and the greedy reindexing is literally the identity there. Thus no uniformly valid tightening of the unrestricted seam can follow solely from banning prime-sum edges after an A203069 reordering. Entire aligned blocks exist with no such missing cross edges to charge. This is a negative control for the transfer, not evidence for either endpoint of the [216–224 seam bracket](https://github.com/eliottcassidy2000/math/blob/ed76e6c3e6a8f4bee3af8f9ee963e300a820901f/research/additive_seam_32_gap_and_64_row_212_bound_20261213/README.md). The surviving positive analogy is local memory reset: one must track the smallest-unused inventories separately by parity, rather than summarize a window by the total number of legal pairs.

[Replay](replay.js) verifies the finite wheel count and constructs the integer congruence for L=64. No simulation through that huge index is needed.
