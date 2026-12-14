# A depth–alphabet threshold for rare shallow rows on actual primes

[Neményi's shallow two-valued count](https://github.com/eliottcassidy2000/math/blob/3ff349aac27af9a79e7c3214ae62c541b53ceeb5/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md#uniform-extension-to-shallow-two-valued-difference-rows) holds up to a fixed fraction below its depth threshold. Keeping the logarithmic losses and the alphabet size separately gives a moving threshold. This is a count of exceptional actual-prime starts, not an exclusion of individual starts.

Fix θ∈(0,1), L=log X, l=log L, and j=⌊L^θ⌋. Let s≥0 be the depth on the full-gap row, and let q≥2 be an upper bound on the number of distinct values in the first j entries at that depth. The values may vary with the start, with no restriction to arithmetic progressions. Define the slack
```
A=(1−θ)l−2 log l−s log 2−log q.
```
Uniformly when A→∞ and q≤j^(1/2), the number of starts in [X,2X] on the consecutive-prime tape is
```
O_θ( X exp(− j A / (8(s+q))) ).
```
One can in particular scan all depths with q=2 up to
```
s ≤ ((1−θ)l − (2+ε) log l)/log 2
```
for any fixed ε>0; the union has size O_{θ,ε}(X exp(−c_{θ,ε} j log l/l)). Unlike the fixed-fraction depth statement, the leading depth coefficient approaches (1−θ)/log 2. In this stronger depth range the exceptional-set rate is weaker, as expected. A growing alphabet spends its log-cardinality directly from the same budget.

**Proof.** Put k=j+s+1 and G=exp(jA/(4(s+q))). There are O(k(X/G+1)) windows containing an initial full gap >G by disjointness of consecutive-prime gaps, including the boundary adjustment for the last k launches near 2X. For the other windows all row entries remain ≤G. Encode the top row by its q values (pad if fewer) and j indices, at cost (G+1)^q q^j. Work back down s rows, choosing one first value per row (≤G) and the sign of every difference. This gives a log-menu bound
```
(s+q) log(G+1) + j log q + [s j+s(s−1)/2] log 2
 = j((1−θ)l − 2 log l − 3A/4)+o(j).
```
The o(j) term can be taken uniformly: A>0 forces s=O(l) and log q=O(l), and G tends to infinity faster than any fixed power of L under q≤√j. Discard reconstructed rows that are not positive gap words. Each list of k distinct offsets has span ≤kG and log-discriminant O(k² log(kG))=O(j³l).

Use the cited Bonferroni counting lemma with z=L^4, even r≥32kl rounded with bounded overhead, and y=exp(L/(8(r+1))). Mertens gives prime reciprocal mass (1−θ)l−2 log l+O_θ(1); the discriminant collision loss is o(1). The main sieve term therefore beats the menu by exp(−(3/4+o(1))jA). Its truncation remainder is exponentially smaller since μ≤2kl and r≥32kl; its integer counting error is X^(1/8+o(1)) even after summing the menu. The large-gap charge gives the displayed result after absorbing the k factor. In the depth-union corollary the additional O(l) possible depths are absorbed in the exponent. No part of the argument conditions on the prime-2 wall or replaces consecutive-prime starts by wheel-admissible words in the conclusion.

The alphabet term is an encoding cost, not a dependence claim. The proof retains both inverse signs and first-entry anchors; Rule 90 parity alone would lose the information needed to specify the possible prime offsets.
