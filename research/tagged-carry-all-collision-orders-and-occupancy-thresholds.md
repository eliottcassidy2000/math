# Collision thresholds of every order in the tagged carry tower

The [pair birthday law](https://github.com/eliottcassidy2000/math/blob/a29f92859140ce140074e25345bd739e24c6b3d3/research/tagged-carry-birthday-threshold-and-poisson-collisions.md) has a complete higher-order version. At r unresolved banks, for q≥2 independent presentations the probability all q match is exactly
```
p_q(r) = C_q(r)/(2^q−1)^r,
C_q(r)=∏_(j=1)^r [1+(2^q−2)2^(−qj)].
```
Let C_q be the positive convergent infinite product. For fixed q and a>0, take b∼a(2^q−1)^(r/q) independent presentations. The number of q-subsets all in one double coset converges to **Poisson(C_q a^q/q!)**. The probability that some coset contains more than q samples tends to zero. Thus critical q-collisions occur in disjoint q-tuples with high probability. The depth windows are assumed to extend at least to r.

## Proof

At unresolved length j in a single bank the shell weights are 2^−1,…,2^−j plus another 2^−j for the marked prefix. The sum of their q-th powers equals [1+(2^q−2)2^(−qj)]/(2^q−1). Independence of the banks gives the formula.

For Poisson approximation, count indicators indexed by unordered q-subsets; disjoint index sets are independent. The mean is binom(b,q)p_q(r), which has the displayed limit. An overlapping pair of distinct q-subsets with intersection size j requires all 2q−j samples in one coset. Its aggregate weight is O_q(b^(2q−j)p_(2q−j)(r)). For any fixed ℓ>q,
```
(2^q−1)^(ℓ/q) < 2^ℓ−1
```
because (2^x−1)^(1/x) is strictly increasing: write it as 2·(1−2^(−x))^(1/x), where log(1−2^(−x)) is negative and increasing, so its quotient by x is strictly increasing. Thus every overlap term decays exponentially. The product-of-probabilities dependency error also vanishes, since the number of neighboring pairs is O_q(b^(2q−1)) and p_q(r)=O(b^−q). The dependency-graph Poisson bound proves the limit, or equivalently the same connected-overlap count evaluates all factorial moments. The expected number of (q+1)-collisions is o(1) by the same inequality, proving disjointness. This is a mathematical occupancy law for labeled tree symmetry banks, not a statement about randomness of an arithmetic orbit.

For comparison, a fully named q-way match starts to appear near depth q log_(2^q−1) b. The thresholds for pairs and triples are truly different: they are governed by 3 and 7, respectively, not by substituting one effective uniform cell count.