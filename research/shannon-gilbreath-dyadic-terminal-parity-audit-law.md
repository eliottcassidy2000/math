# Exact biased parity audit on a dyadic Gilbreath block

[Euler's audit bound](https://github.com/eliottcassidy2000/math/blob/34f0385e563bb070c629b91169ec40bd682dda4f/research/euler-gilbreath-no-hole-terminal-audit-tail.md) uses the full rank of terminal Pascal forms. On a dyadic block there is more structure: the forms are an invertible transformation of *disjoint* parity accumulators. This gives an exact result for the cap-two audit, including biased parities.

Index the input parities p_i from the right endpoint starting at 0 and write b_j for right-fringe parity at depth j. Then b_j is the XOR of p_i for submasks i of j. Let K=2^r and take a full aligned output block j=MK,...,MK+K−1 within the triangle. Split i=QK+i0. The submask condition is Q a submask of M and i0 a submask of j−MK. Thus this block is the length-K subset-zeta transform modulo 2 of
```
e_i0 = XOR_(Q submask M) p_(QK+i0),    0 ≤ i0 < K.
```
The index sets for distinct i0 are disjoint. For independent Bernoulli(θ) inputs, the e_i0 are independent, and E[(-1)^e]=(1−2θ)^(2^popcount(M)). The transform is a bijection; in particular the probability of an all-zero parity block is exactly
```
[ (1 + (1−2θ)^(2^popcount(M))) / 2 ]^K.
```
For heterogeneous independent inputs use the product of the corresponding biases for each i0. This statement concerns the joint law of an aligned block; it does not assert that different aligned output blocks are mutually independent.

## Exact cap-two read tail

For a length-n prefix at cap two and a nonzero input parity word, [the deepest odd row theorem](https://github.com/eliottcassidy2000/math/blob/b1cd4746cbf1b603ed0474e0b432142026a20360/research/shannon-gilbreath-cap-two-three-last-odd-append-test.md) says that the last nonzero fringe value is 1. The terminal audit therefore reads precisely up to this 1; it needs more than K reads exactly when the last K fringe parities vanish. When n and K are powers of two with K<n, the last K entries are the aligned block with M=n/K−1. Conditional on nonzero input parity, the exact probability is
```
{ [ (1+(1−2θ)^(n/K)) / 2 ]^K − (1−θ)^n } / { 1−(1−θ)^n }.
```
Indeed the excluded all-zero input word is one of the events in the numerator before conditioning. No assumption on the values of the even input entries is needed. For fair input the tail simplifies to (2^(-K)−2^(-n))/(1−2^(-n)). For fixed 0<θ<1, the biased block's *unconditioned* zero probability divided by 2^(-K) tends to 1 if K|1−2θ|^(n/K)→0. This effect comes from repeating the same footprint across disjoint residue lanes, not from declaring the output parities independent.

Three structural lenses: a marked dyadic rung fixes the residue lane; the cyclic divisor board tensors once branches are named; and physical-access certificates separate the number of fringe reads from the cost of building those reads from source cells. The exact tail is a probability model, not a claim about consecutive primes, and it only prices the no-hole test, not whether the true next gap lies under the resulting cap.

## Arbitrary number of terminal reads on a power-of-two input

For n a power of two, the exact zero event for the last k parities, 0≤k≤n, can be evaluated in O(log n) arithmetic recursion steps (not bit complexity). Let z=1−2θ and weight-enumerate the binary linear combinations of those k Pascal forms by W_(n,k)(z)=Σ z^weight. Fourier expansion of the zero indicator gives probability 2^(-k) W_(n,k)(z).

The coefficient pattern of the fringe form at depth n−1−j evaluated at input index i is 1 iff i&j=0. Thus for j<k these patterns are the first k multilinear monomials in the complemented binary coordinate functions, ordered by their binary index. W_(n,0)=1 and W_(1,1)=1+z. If k≤n/2, no monomial uses the top bit, so every pattern repeats on both halves:
```
W_(n,k)(z)=W_(n/2,k)(z²).
```
If k=n/2+l, the low-bit monomials span all patterns A on n/2 sites, and the high-bit monomials allow a second component B from the smaller prefix bank of size l. The full pattern is (A,A+B) after ordering the two halves. Summing over each bit of A, positions with B=0 contribute 1+z² and those with B=1 contribute 2z. Therefore
```
W_(n,n/2+l)(z)=(1+z²)^(n/2) W_(n/2,l)(2z/(1+z²)).
```
This gives the exact cap-two audit tail at nondyadic k by subtracting (1−θ)^n and conditioning as above. It also gives an exact joint zero test for a dependent output bank; it does not infer a distribution from its one-coordinate biases. At k a power of two it reduces to the residue-pool result.
