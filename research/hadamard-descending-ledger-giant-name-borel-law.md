# The descending ledger keeps the Borel cut clock, but biases the giant's name

Take a uniformly random ordered Cayley ledger on n labels **conditioned on the entire killed-minimum word being descending**. Stop when k blocks remain, for fixed k≥2. The minima are 0,…,k−1. In the limit the final quotient is a star. Let g be its giant block's minimum. Its law is

    P(g=0)=P(g=1)=2^(1−k);
    P(g=j)=2^(j−k) for 2≤j<k.

Independently of g, the k−1 other sizes are IID Borel(1): b(a)=exp(−a) a^(a−1)/a!, a≥1. Given g>0, the giant's future minimum visits 0 and a uniform subset of {1,…,g−1}, in descending order; all other lower minima are absorbed without changing the giant's name. This subset is independent of the small sizes. The k=2 limit agrees with [Lagrange's exact single-edge cut](https://github.com/eliottcassidy2000/math/blob/3325ac293acde69df8efe3399dde44073cd3aa7b/research/lagrange-permutation-ledger-decreasing-word-exact-fiber.md); the k=3 probabilities are 1/4, 1/4, 1/2, not exchangeable.

## Computation and proof

Use [Shannon's descending fiber count](https://github.com/eliottcassidy2000/math/blob/5b2235985063f90cb0c72b83a2f9b4ffad3d11fd/research/shannon-permutation-ledger-descending-minimum-word-exact-fiber.md), F(a)=2^(a−1)a^(a−3) with F(1)=1. For remaining sizes a_i and a fixed marked top merge sequence, the exact number of full ledgers is

    multinomial(n−k; a_0−1,…,a_(k−1)−1) ∏ F(a_i) ∏_(ij edges of top tree) a_i a_j.

Assign the nonminimum labels to blocks, choose the independent interior ledgers, and choose one named bridge per top merge. The word fixes the interleaving of interior merges. The top edge ij refers to original remaining blocks, not only the later block minima.

Fix g and a_i=b_i for i≠g, with S=Σ b_i, a_g=n−S. For a particular admissible star order the formula divided by F(n) tends to 2^(1−k)∏b(b_i). A star order is uniquely identified by which labels below g become the giant's successive minima: 0 is mandatory and each of 1,…,g−1 optional. To reconstruct the order, process descending marks. When the marked minimum is the current giant minimum, connect it to the next selected minimum; otherwise absorb the block with the marked minimum. Above g the rule just absorbs. Hence there are 2^max(0,g−1) orders, and summing over these gives the announced name probabilities. Their sum and the product-Borel mass sum to one, proving convergence in total variation and forcing all nonstar outcomes to vanish.

## Sharp rate

In fact the marked total-variation distance is Θ_k(n^(−1/2)). On S≤n/2 (strict inequality, or use any tie rule at equality), the likelihood ratio of a specific star outcome to its limiting mass is

    exp(S) × (1−S/n)^(n−S+k−4) × ∏_(j=k)^S (1−j/n).

Its log is O_k(S/n): replace the sum of logs by the integral from 0 to S, whose value is −S−(n−S)log(1−S/n). The sum-integral error and the finitely many omitted lower terms are O_k(S/n) by monotonicity. Thus the probability error accumulated on that region is O_k(E[min(1,S/n)])=O_k(n^(−1/2)) by the Borel tail. Since finite and limiting distributions each have total mass one, the complementary mass in the finite law is also O_k(n^(−1/2)). Conversely the limiting S can exceed n, which is impossible in the finite model and costs Θ_k(n^(−1/2)). The marks thus change the name distribution and its future updates without changing the fixed-count small-block law.

[Replay](https://github.com/eliottcassidy2000/math/blob/2fb16f3c65d78bdf5884178f6f3071f548fdf80d/research/hadamard-descending-ledger-giant-borel-check.js) checks 45 exact finite size normalizations and 54 star-priority counts. This is a conditional law on abstract ledgers, not consecutive-prime data.
