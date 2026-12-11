# Joint expensive carrier budgets and the cost of a missing prime mark

The [joint limiting rate](https://github.com/eliottcassidy2000/math/commit/473d5eaf89635eaeebe716ec3f39fa4fe10b05b4) and [Euler's one-budget prime transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797019575350749) combine to give sharp rates for actual primes and separately specified carrier demands.

For primes p sampled in [X,2X], write L(p), R(p) for the odd eligible weights log(q)/q from p−1 and p+1, respectively. Put S=u+v, with u,v≥0, S→∞, and exp(S)=o(sqrt(log X)). Optionally condition on a fixed odd dyadic residue class. Then, uniformly in the division of S,

    −log P(L(p)≥u, R(p)≥v) ∼ C exp(S),     C≈5.36102.

More generally fix any finite set F of odd primes ≥5, write A_F=sum_(q in F) log(q)/q, and ask in addition that **no q in F divides p²−1**. The sharp rate is

    −log P(L(p)≥u, R(p)≥v, no mark from F) ∼ C exp(S+A_F).

Consequently the conditional log cost of losing these marks inside the expensive event is asymptotic to C(exp(A_F)−1)exp(S) for nonempty F. This transfers the forced finite-bank phenomenon to moving thresholds. It does not prove that the retained marks' signs are conditionally fair at finite X, and these are eligible marks rather than Artin failures.

## Upper bound: erase the absent factors before optimizing

The joint event forces L+R≥S. On the avoidance event this sum equals the budget omitting F. Euler's positive divisor expansion and Rankin remainder apply with F omitted: deleting a factor only decreases the large-divisor coefficient bound, and the Brun–Titchmarsh part uses the Euler product with those factors removed. Conditioning on a fixed dyadic class changes the upper bound by at most a constant. For the remaining model, the log moment generating function is

    t (log t + C_* − 1 − A_F + o(1)),   C_* = −log C,

since every fixed removed factor subtracts t log(q)/q+O(1). The deterministic tail above Euler's cutoff is O(1/log X). With t=C exp(S+A_F), the prime moment estimate is still valid (t=o(sqrt(log X))), and Chernoff gives the stated lower bound on the negative log rate.

For clarity, the relevant truncation is Y=(log X)^2, with coefficients a_q^*=exp(t log(q)/q)−1 on the eligible odd primes outside F. For d≤X^(1/3) the prime average for p²≡1 mod d is bounded by O(2^ω(d)/φ(d)); for the remaining d use the trivial probability bound one and Rankin at 1/(2log Y). The resulting sum of bare coefficients is at most exp(−log X/(6 log Y)+O(t log Y)), since q^(1/(2log Y))≤sqrt(e) up to Y. In the stated range this is negligible. This gives the required moment upper bound without estimating tiny probabilities by weak convergence.

## Lower bound: assign CRT residues shore by shore

Fix η>0 and choose y=exp(S+A_F−C_*+η). For each odd prime q≤y outside F, force p≡1 or −1 mod q depending on its desired shore; for each q in F choose one nonzero residue not equal ±1. The available weight is S+η+o(1). Allocate the smaller target greedily using only q≥exp(sqrt(S)) until it is reached. That interval has weight S−sqrt(S)+O(1), enough for the smaller target uniformly, and the crossing overshoot is o(1). Give all remaining weight to the other shore. Add the fixed dyadic congruence, if requested.

The odd primorial modulus has log (1+o(1))y=o(sqrt(log X)). Apply the classical zero-free-region prime-number theorem in progressions, excluding the potential [Landau–Page conductor](https://citeseerx.ist.psu.edu/document?doi=8e4152838d0a317ea36eda5aaf86ff8efa16acc1&repid=rep1&type=pdf) if it divides this modulus. To do so, delete its largest odd prime divisor from the CRT modulus. In this situation that divisor tends to infinity (there is only a fixed dyadic part, and the odd modulus is squarefree). Thus it is eventually outside F and its available weight is o(1). Delete it before making the greedy allocation. The CRT class costs exp(−(1+o(1))y) relative to the prime sample. Let η↓0 to match the upper bound. The rate is unconditional; the potential exceptional zero is not assumed away.
