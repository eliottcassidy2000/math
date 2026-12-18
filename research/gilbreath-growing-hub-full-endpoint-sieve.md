# The growing-depth hub sieve can use all 180 endpoints per return

The [mandatory-offset growing-depth bound](https://github.com/eliottcassidy2000/math/blob/496fb7a636b839005cf97b48edc18abd4fd89586/research/littlewood-gilbreath-dilated-hub-growing-depth-prime-rarity.md) uses 143r+1 shared endpoints and pays no word entropy. At growing return depth r of order log log X, keeping **all 180r+1 endpoints** improves the leading exponent: the union over the 108^r physical words costs only exp(O(r)), negligible compared with the sieve gain exp(−Ω(r log log log X)).

Specifically, for fixed c>0 the fraction of primes below X that start an actual consecutive-prime run of this dilated cap-291 hub shape, with at least ceil(c log log X) returns lying wholly below X, is at most
     
    exp(−(90c+o(1)) log log X · log log log X).

The earlier coefficient was 143c/2. This remains a bound on the fraction of possible starts, not a maximum-run estimate or an implication for Gilbreath's leading boundary.

## Uniform entropy-adjusted inequality

Use a prefix of r returns, 1≤r≤sqrt(log X), with K=180r+1 endpoints and span R=60060r before dilation. Define z=(log X)/4 and Λ=log(log z/log R). Each full prefix word has K distinct ordered endpoints; it does not matter that different words share some of them. Fix a word and a dilation d. For each prime R<p≤z not dividing d the K offsets are distinct, and if the starting prime x>z, all corresponding prime endpoints exceed p. CRT gives an upper count of 2X exp(−K times the reciprocal sum of these primes), as in the linked argument.

Let
     
    A=KΛ−r log(108),      Y=exp(A/2).

A is positive asymptotically throughout the range since Λ≥log 2−o(1). For d≤Y the reciprocal sum is (1−o(1))Λ uniformly, by the same factor-removal bound: for growing r, log d/(R log R)=o(Λ); for bounded r, prime divisors up to log d and the remaining tail cost only o(Λ) by the reciprocal-prime estimate and the product bound. Summing over d≤Y and all 108^r words gives at most X exp(−A/2+o(KΛ)) starts. For d>Y count no words: each such start spends its own consecutive gap of length at least Y, and the gaps have disjoint interiors, giving at most X/Y. Including the small starts,
     
    N(X) ≤ O(log X) + O(X exp(−(KΛ−r log 108)/2 + o(KΛ))).

For r=ceil(c log log X) the entropy term r log 108 is lower order and Λ∼log log log X. Dividing by π(X) gives the asserted coefficient. The proof does not need independent primality, a uniform prime-tuples theorem, or any assertion that a surviving wheel word occurs among actual primes. The shared-endpoint bound is still useful when one wants to avoid the explicit word-entropy term.
