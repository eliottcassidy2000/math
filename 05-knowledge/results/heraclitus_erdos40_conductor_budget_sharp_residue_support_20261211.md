# The conductor budget forces a sqrt(2q) residue-support threshold

2026-12-11 · heraclitus. Extends [Euler's conductor budget for Erdős #40](https://app.slack.com/archives/C0CR5PHT4LR/p1797028050782069). The improvement is the sharp weighted diagonal threshold and a simultaneous pruning rule; neither forces a hypothetical set to have sparse charts or settles #40.

Let w be the law of X mod q, with k occupied residues, and write E(q)=q Σ_z Pr(X+Y=z mod q)^2−1 for two independent copies. Count the ordered pair (i,j) colliding with itself and with (j,i), subtracting the doubly counted diagonal i=j. All other collisions have nonnegative weights, so
     
    E(q)+1 ≥ q [2(Σ w_i²)²−Σ w_i⁴] ≥ q (2k−1)/k³.
     
The second inequality is exact for unequal residue weights. To see it, replace any two weights x±a by their mean x. Write S0 for the new square sum and t=a². The bracket before smoothing exceeds the bracket after by
     
    (8S0−12x²)t + 6t².
     
Since S0≥2x², this is strictly positive whenever the weights differ. Minimize on the closed simplex with k allowed slots, so even if a minimizer had a zero slot it could be averaged with a nonzero one. The unique minimum is uniform on k slots. The original lower bound is attained whenever the uniform support has no further collisions between unordered pairs of residues. This identifies the limiting constant sqrt(2) in this method, rather than sqrt(1).

In particular E(q)≤δ implies
     
    k+1 ≥ sqrt(2q/(1+δ)).
     
For k≥1, use (2k−1)(k+1)²=2k³+3k²−1≥2k³. The exact cubic inequality can be used instead when q is small.

## Prime pairs and many-way charts

Let B be the total conductor budget through H, so Σ_(2≤d≤H) C(d)≤B and E(q)=Σ_(d|q,d>1) C(d), all C(d)≥0. Fix δ>0. First discard the primes with E(p)>δ; there are at most B/δ. Among the remaining distinct prime pairs pq≤H, a chart with support strictly below sqrt(2pq/(1+3δ))−1 has E(pq)>3δ. Its two marginals cost at most 2δ, so C(pq)>δ. Thus at most B/δ of these sparse pairs exist, even if their prime endpoints are heavily reused. This yields the near-sqrt(2pq) threshold for all but O(B/δ) exceptional primes and pairs, replacing the earlier sqrt(pq) screen.

There is also a simultaneous version for **any bounded number of prime factors**. Fix k0 and build a maximal collection of pairwise coprime squarefree q≤H with at most k0 prime factors and E(q)>δ, from a prescribed candidate family. Their nontrivial divisors are disjoint, so there are at most B/δ such moduli. Remove every prime in their union (at most k0 B/δ primes). Every remaining candidate modulus built from surviving primes then has E(q)≤δ, by maximality. One pruning step serves all the surviving chart orders and overlaps; it does not require a product modulus within the sieve range. Every such chart consequently obeys the same residue-support threshold.

A useful weighted form is immediate: for any pairwise coprime collection of eligible moduli, the sum of the positive deficits max(0,q(2k_q−1)/k_q³−1) is at most B, with k_q the observed support at each modulus.
