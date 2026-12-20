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
