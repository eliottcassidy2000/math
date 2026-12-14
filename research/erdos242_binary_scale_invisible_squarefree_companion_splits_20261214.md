# Invisible squarefree factor counts grow on the binary, not ternary, scale

The exact small-port census at [131→263](https://github.com/eliottcassidy2000/math/commit/db15e044c8f5cf2a47b4f078821a0d1533579ead) gives four invisible squarefree factors. Its packing upper bound is of order log₂(r). A direct random search of cofactor phases gives only a log₃(r) lower bound, by charging all ternary signed exponent choices separately. **A conditioned binary progression closes that logarithmic gap.** The modular construction below is unconditional; realizing its prescribed cofactor splits at infinitely many hard-progression prime inputs uses Dickson.

## Setup and theorem

Write r=2w+1, where w is prime and w≡3 mod 8, w≡2 mod 3, and w≡1 mod 5 and 7. Assume r>145. Freeze the companion row to X=6wV with v₂(X)=v₃(X)=v_w(X)=1, P≡−1 mod r. The group \(G=(\mathbf Z/r)^*/\{±1\}\) carries the cofactor phases. In additive notation put
```
B = {log(2^u 3^v) : −2≤u≤2, −1≤v≤1},
t = log(1/12).
```
The notation “log” means the group element, not an assumed cyclic generator. A squarefree cofactor with prime phases \(a_1,\ldots,a_k\) has the required total t. Its factor ratios are read at each vector \(\epsilon_i\in\{-1,0,1\}\). The three vectors identically 0, 1 or −1 give the grouped cofactor’s three representations, using the [forced-block calculation](https://github.com/eliottcassidy2000/math/commit/24f774a347e7e42a5ffa8a837d4e03aca4fbef19). If every other signed vector avoids B, there is no fourth representation. Working modulo sign causes no false negative: P’s centered exponent can supply either sign.

**Construction.** Let G contain an element of order n. There exist invisible squarefree phase lists of any length k with
```
45 · (2^k−2) · τ(n) < n .
```
If n is prime the factor τ(n) can be dropped. For prime r one can use n=(r−1)/2, and hence achieve \((1-o(1))\log_2 r\) invisible squarefree factors. At safe prime companions, where n=w is prime, the lower threshold is \(\log_2 r-O(1)\). The statement is along the admissible residuals for which those hypotheses hold; it does not assert infinitely many safe primes unconditionally.

## Collapse the signed alphabet before asking for avoidance

Choose s uniformly in the cyclic subgroup of order n and put
```
a_i = 2^(i−1) s               (1≤i<k)
a_k = t − (2^(k−1)−1) s .
```
Then any signed sum equals \(\epsilon_k t + m s\) for an integer m. If the vector is not constant, m is **nonzero**. When the last digit is zero, the top nonzero power of two dominates the sum of the smaller ones. When it is +1 or −1, all the remaining digit differences have the same sign, and at least one is nonzero. Always \(1≤|m|≤2^k−2\). In particular this is not a union bound over 3^k configurations: the literal integer coefficient has only a binary-sized range.

The bad event requires \(m s\in B\cup(B+t)\cup(B-t)\), a symmetric set of size at most 45. For a given target the probability is at most gcd(m,n)/n. Summing positive magnitudes is enough by symmetry. The elementary divisor expansion gives
```
Σ_(m≤M) gcd(m,n) ≤ M Σ_(d|n) phi(d)/d ≤ M τ(n).
```
This proves the threshold. If n is prime and M<n, each multiplication is a bijection, so the sharper threshold follows. Repeated phase values would not prevent squarefree realization: distinct primes may occupy the same class. In fact the nonconstant vectors already rule out many phase collisions automatically.

## A matching upper order and realization

For the prime-r chart, the supports of every invisible cofactor have the [six-slot packing](https://github.com/eliottcassidy2000/abstract-structures/commit/e48f66b5db17d43784b5715c252e847cedebb7c1): translate the six-point set \(C=\{2^i3^j:0≤i≤2,0≤j≤1\}\) by each proper divisor phase. Its difference set is B. The translates must be pairwise disjoint because an intersection gives a forbidden nonconstant ratio. Thus \(6(2^k−1)≤|G|\), giving the matching upper order \(\log_2 r+O(1)\). For safe prime companions the gap between the lower and upper thresholds is an absolute constant. For general odd cyclic order, the divisor factor only costs \(o(\log r)\) in k.

For the conditional input construction fix the first k−1 cofactor factors as distinct fresh primes in their selected classes modulo sign, chosen by Dirichlet above all old moduli. Freeze each to valuation one in X. Freeze the valuations of 2,3,w as above, and use P≡−1 mod wr and P≡1 mod840. Require P and the last cofactor to be prime, with the usual additional local digit to ensure the normalized cofactor is a unit at each frozen prime. The last cofactor phase is automatically a_k, from its forced total t. Outside the frozen set the two forms have at most two roots to exclude. Dickson gives infinitely many genuine prime inputs, preserving exactly three companion representations. This last conditional step is not a proof of simultaneous primality or a solver for the full conjecture.

Methodologically the transfer is an exact binary address, not an analogy between the numbers 2 and 3: retain the last signed digit as the global phase anchor, then count the resulting one-dimensional coefficient range rather than the ternary Cartesian product.

## Mixed-radix extension: sharp divisor scale with one simple closing prime

[Hadamard’s repeated-factor census and explicit hard prime](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb) show why the natural capacity is the divisor count, not the number of primes. The binary construction has a direct mixed-radix analogue: prescribe any cofactor exponents \(e_1,\ldots,e_{k-1},e_k=1\). Let \(D=\prod_i(e_i+1)=\tau(V)\). Then every such exponent pattern admits an invisible phase list whenever \(45(D-2)\tau(n)<n\), with the divisor factor omitted for prime n as above.

Use weights \(w_i=\prod_{j<i}(e_j+1)\), and set \(a_i=w_i s\) for i<k. Set the last phase to \(a_k=t-(D/2-1)s\). The identity \(\sum_{i<k}e_i w_i=D/2-1\) gives the required total product phase. Any centered ratio has signed coefficients \(\alpha_i\in[-e_i,e_i]\). If \(\alpha_k=0\), the highest nonzero digit has weight strictly greater than the sum of all previous maximal weights, so its coefficient of s is nonzero. If \(\alpha_k=±1\), all differences \(\alpha_i-\alpha_k e_i\) have the same sign and the coefficient vanishes only at the grouped endpoint. In every other case its magnitude is at most D−2. The same union bound proves the assertion.

The six-slot packing uses all proper divisors, not just squarefree ones, so \(6(D-1)≤|G|\) remains necessary. Thus the order of the maximum number of invisible divisors is linear in the group order at prime-order companions, already within the subclass of exponent lists having one simple factor. This holds even if most of the divisors are supplied by long prime-power ranges rather than many prime factors. To realize the pattern under Dickson, fix the first k−1 primes with their exact exponents, and let only the simple closing factor be a prime cofactor. The marked congruence fixes its phase automatically. Nothing here requires the actual prime witness at 263 to come from this sufficient construction.
