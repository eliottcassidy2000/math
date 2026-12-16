# Wheel clauses in span Oε(p log^(2+ε) p)

This improves [Littlewood's near-linear bound with logarithmic exponent 4+ε](https://github.com/eliottcassidy2000/math/blob/085e8e90a1da294206760cbeae0e0aeb7bafb4a1/research/littlewood-gilbreath-visible-clause-uniform-near-linear-span.md). For each odd prime p and either eligible arity p−2 or p−1, the least span of a minimal modular insertion obstruction is Oε(p(log p)^(2+ε)). The Ω(p log p) lower bound remains. The result is for wheel offsets, not actual consecutive prime runs.

Take z=ceil(A log p log log p) and Y=ceil(z^(2+η)), with 0<η<ε. For all sufficiently large p, Y<p. Use the bank of candidates a+pn in one block of Y consecutive n's for every residue a mod p. For repeated-endpoint arity, use separate early/late blocks for residue zero and a middle block for the other classes, as in Littlewood's construction. At primes ℓ≤z forbid residue 0. By the same dimension-one lower linear sieve with O(1) remainders, each bank has at least cη Y/log z survivors. Explicitly, take sieve level z^(2+η/2); the parameter is fixed above 2, the lower sieve function is positive, and the total remainder is o(Y/log z).

## Keep the entire first-sieve bank

Instead of taking a short subblock, select uniform independent holes at primes z<ℓ≤Y. If a bank has B first-sieve survivors, the final count Z after these intermediate holes has mean
```
E Z = B ∏_(z<ℓ≤Y)(1−1/ℓ) ≫η Y/log z,
```
since log Y/log z is bounded. Changing a single hole at ℓ affects Z by at most 2(1+Y/ℓ)≤4Y/ℓ, because distinct n's meeting that residue form one progression mod ℓ. Thus the sum of the squared bounded differences is at most
```
16Y² ∑_(ℓ>z prime) 1/ℓ² ≪ Y²/(z log z),
```
by the standard Chebyshev prime-count bound and dyadic summation. Bounded differences (expose independent holes, apply Hoeffding's lemma to the Doob increments) shows
```
Pr(Z < (E Z)/2) ≤ exp(−cη z/log z).
```
Take A large enough depending on η. Then this probability is below 1/(4(p+1)) for each bank. No independence between banks is needed.

## Use negative dependence only where it applies

For the remaining primes Y<ℓ<p every surviving bank has distinct residues modulo ℓ, since index diameter is below Y and p≠ℓ. Each such hole hits at most one site per bank. Conditional on the intermediate holes, use the same [negative association for occupancy](https://www.brics.dk/RS/96/25/index.html) as Littlewood: a bank with at least cηY/log z sites is completely erased with probability at most
```
(1 − ∏_(Y<ℓ<p)(1−1/ℓ))^(cη Y/log z) ≤ exp(−cη' Y/log p).
```
This too is below 1/(4(p+1)) for p sufficiently large. A union bound across both stages and all at most p+1 banks provides one simultaneous choice of holes. Choose a survivor in each bank. At p each optional site is the sole supplier of its class, and the endpoints supply the remaining class or classes. At primes below p at least the chosen hole is missing. At primes above p there are fewer sites than residues (the next prime above odd p is at least p+2). Thus the full set fails at p while every proper optional subset is admissible. Translate the first endpoint to zero. Its span is ≤3pY=Oε(p(log p)^(2+ε)), using η<ε; finite small primes are handled by the primorial construction.

The proof also gives a randomized polynomial-time sampler in p: generate the holes, generate the banks by direct sieving, and test that none are empty. Each trial succeeds with probability at least 1/2 for sufficiently large p. A deterministic search with the same near-quadratic logarithmic exponent is not claimed. Structural transfer from the [adaptive pivot charging atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): price intermediate overlaps instead of thinning the whole bank to avoid them; apply the stronger exact occupancy bound only in the range where the assignment is a matching.
