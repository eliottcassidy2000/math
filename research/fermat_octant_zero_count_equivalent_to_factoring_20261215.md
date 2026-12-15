# Counting zeros in the unmarked multiplication wedge is equivalent to factoring

Start with the [marked modular multiplication wedge](https://github.com/eliottcassidy2000/math/blob/579e3a58d661997c328b46090f16aec711ec6955/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/replay.js), [modular multiplication Smith masks](https://github.com/eliottcassidy2000/math/blob/0d3119230fbdc7091c8479363df95d3f3d8a9b1c/05-knowledge/results/hardy_modular_multiplication_mask_smith_20261210/README.md), [Petersen/pentagon friezes](https://github.com/eliottcassidy2000/math/blob/31b2eb1caf1e510da80d2477b06b557cd2888118/05-knowledge/results/petersen_frieze_345_20261206/README.md), and [marked tournament PH games](https://github.com/eliottcassidy2000/math/blob/a8f5a48e65e110d4d945a3d750687c37d18a3d17/05-knowledge/results/gauss_tournament_ph_prefix_and_unique_fibers_20261212.md). The new observation is that we may erase the locations of all the zero cells and still recover the complete prime factorization from a short sequence of exact counts. Only square moduli are needed as queries.

## Exact Burnside formula, including the even faces

Let W(N) count xy≡0 mod N in 1≤x≤y≤floor(N/2). These are precisely the orbits of nonzero-coordinate pairs under independent sign flips and swap in (Z/N)^2. Put
```
Z(N)=#{(x,y) mod N: xy=0}= sum_{x mod N} gcd(x,N),
T(N)=#{x mod N: x²=0},
Z(p^a)=p^(a−1)((a+1)p−a),   T(p^a)=p^floor(a/2).
```
Both Z and T multiply over coprime moduli by CRT. To see the local Z formula, group x by its valuation v<a; there are p^(a−v)−p^(a−v−1) choices, each permitting p^v choices of y, plus p^a values for x=0.

On the full zero set the eight fixed counts for odd N are Z, N, N, 1, T, T, 1, 1: identity, the two individual flips, simultaneous flip, the two diagonal reflections, and the two quarter turns. For even N let h=N/2 and ε=1 if N≡2 mod 4 and 0 otherwise. An individual flip now fixes x∈{0,h} and counts N+N/2, since hy=0 iff y is even. Simultaneous flip fixes 4−ε points, and each quarter turn fixes 2−ε, since h² vanishes exactly for ε=0. A diagonal reflection still fixes T. Divide by eight and remove the floor(N/2)+1 orbits meeting the axes. This gives
```
8 W(N) = Z(N)−2N+2T(N)−1      (N odd),
8 W(N) = Z(N)−N+2T(N)−3ε      (N even).
```
For distinct odd primes p,q, W(pq)=(p−1)(q−1)/4. One unmarked count already factors such a semiprime via p+q=N+1−4W(N) and the quadratic formula.

## General deterministic polynomial-time oracle equivalence

The input modulus is binary; reading the whole grid is not polynomial in the input length. Factorization immediately computes W by the above formulas. For the other direction, let L=floor(log₂ N). Trial divide all primes ≤L first and retain the unfactored remainder n (if n=1, stop). Write its unknown factorization as n=∏ p_i^(a_i). For e=2,4,...,2L query W(n^e). The modulus has O(L²) bits. On these squares T(n^e)=n^(e/2), so the displayed formulas recover Z(n^e) from the count without factoring n. The quotient is the value at e of the rational polynomial
```
P(X) = product_i [1 + a_i (1−1/p_i) X],
P(e) = Z(n^e)/n^e .
```
With P(0)=1, rational interpolation recovers the degree-at-most-L polynomial in polynomial bit complexity. Use [Lenstra–Lenstra–Lovász rational polynomial factorization](https://ir.cwi.nl/pub/9304) on P. Normalize each recovered linear factor to constant term 1. Its X coefficient has reduced denominator exactly p_i because p_i>L≥a_i, and its positive numerator divided by p_i−1 yields a_i. This also shows different p_i give different slopes. Thus exact W on squares is polynomial-time Turing-equivalent to integer factoring. No deterministic polynomial-time algorithm for numerical W without an oracle is claimed.

The Burnside formula and the fact that the first nonzero zero-row index is the least prime divisor for composite N were checked by direct enumeration for N=2 through 500 (47,668 positive-wedge zeros). For the latter, every x>0 with a witness y<N has gcd(x,N)>1, and for a composite N the pair (p_min,N/p_min) is in the wedge.

## The frieze and quantifier boundaries

For the adjacent 2-by-2 minors of the full sheets modulo N, the multiplication sheet has determinant 0; the addition sheet has determinant −1 (1 after reversing the column order). Its local unimodular diamond is genuinely a different algebraic constraint; a local diamond is not a claim of periodic polygon frieze structure. The signed-swap fold preserves the multiplication *zero set*, not the additive sheet's zero set: e.g. (1,−1) is additive zero, but (1,1) is not for N>2. Forgetting a sign that is legal for one operation need not be legal for the other.

The first Witt seam makes the distinction explicit. Put F_p(x)=(x^p−x)/p on integer representatives. Then modulo p
```
F_p(xy)=x F_p(y)+y F_p(x);
F_p(x+y)−F_p(x)−F_p(y)=((x+y)^p−x^p−y^p)/p .
```
These are the same lift's product rule and additive defect, respectively. The multiplicative section modulo p² is x ↦ x^p mod p². It cannot also be unital additive: p copies of 1 vanish in the source but not in Z/p². This is a finite, checkable distinction between two structures on the same marked table, not a model of global absolute-shtuka gluing.

The decision language W(N)≥K is in NP∩coNP: on either side certify the full prime factorization of N, check it deterministically using [AKS primality testing](https://annals.math.princeton.edu/2004/160-2/p12), compute W, and compare. For the same reason the bounded least-factor decision lies in NP∩coNP. Integer factoring itself is a search problem, not an NP/coNP language. Binary search on K recovers exact W with polynomially many threshold queries.

Even an adaptive polynomial-time computation with a full factorization oracle can be certified for either output: supply the full prime factorizations of all its successive queries and replay the unique verified transcript. In a quantified predicate over such a computation, replace the last predicate by existential “there is a valid accepting transcript” or universal “every valid transcript accepts,” whichever matches the last quantifier block; the genuine transcript always exists and is unique with canonical factor order. Thus adding polynomially many adaptive certified factoring or wedge-count calls to the innermost computation leaves every positive Boolean PH level unchanged, and likewise its dual. It does not collapse the unrelativized hierarchy. The geometric game may still have many alternations if its moves are not just certified oracle reads.
