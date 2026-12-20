# A dyadic terminal audit keeps one endpoint parity when the inputs are gaps

[Euler's pooling theorem](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md) gives near-uniform terminal bits for independent input **gap parities**. For parities of successive differences of a sequence, the exact factoring is different: one read is a two-endpoint seam, even if the base residue bits are independent. This is the finite information transfer for half-gaps of odd primes; the probability estimates below assume independent residue bits, not prime distribution.

Let p_0,…,p_n be increasing odd integers and let b_i=(p_i−1)/2 mod 2. Write a_i=(p_{i+1}−p_i)/2 mod 2=b_i+b_{i+1} over F₂. Index from the right so c_j is the parity of the right fringe at depth j for the unsigned absolute-difference triangle on the n half-gaps. With the rightmost b coordinate now numbered zero, one has
```
c_j = D^j a = D^(j+1)b at the right endpoint.
```
The last equality is in F₂ only and follows because |x−y|≡x+y mod 2. Let n be a power of two. The apex c_{n−1} is therefore b_0+b_n, by the characteristic-two identity (1+S)^n=1+S^n. In prime notation it tells whether the two endpoint primes agree modulo 4. It need not mix at all as n grows.

For a bank of k terminal bits with 1≤k≤n, round k up to a power of two B and set L=n/B. The remaining k−1 levels have orders j+1=n−k+1,…,n−1. At order (L−1)B+t with B−k+1≤t≤B−1, Lucas's bit rule says the observed parity is the XOR of z_a for a bit-subset of t, where z_a is the XOR of the base residue bits at B-spaced sites with residue a in [0,n−1]. Each pool has exactly L sites. Crucially every row t has t≥1. Choosing pivot pools with exactly these t as indices gives an invertible triangular minor and **none touches either endpoint**. The n-th coordinate is outside all pools and the zero-th belongs only to the nonpivot pool a=0.

Thus conditional on both endpoint bits, if the interior b_i are independent with absolute sign means at most ρ, the k−1 remaining terminal reads are within (k−1)ρ^L/2 in TV of fair independent bits. Condition on the nonpivot pools, couple the distinct pivot pools to fair bits, and invert their triangular map. For k=1 there are no remaining reads and the statement is exact. Under independent fair interior residue bits the nonapex bank is exactly uniform conditional on the endpoints, with no asymptotic error. The entire bank is within the same error of the product of the actual apex law and uniform nonapex coordinates. In particular, if the endpoint bits are themselves independent with mean biases μ_0,μ_n, the entire bank's TV distance from fully fair is bounded below by |μ_0μ_n|/2 and above by |μ_0μ_n|/2+(k−1)ρ^L/2. This identifies a genuine difference from the independent-gap model.

Under the hypotheses of Euler's exact cap-H audit, and conditionally on the endpoints in this residue-bit model, the probability of needing more than k exact fringe reads (k<n) is at most
```
P(Bin(k−1,1/2) ≤ H−2−c_(n−1)) + (k−1)ρ^L/2 ,
```
capped at one. A negative cutoff gives binomial probability zero. Exact integer readouts can end the audit sooner; this is a parity-based upper bound, not an equality or a bound on locating the actual integer reports.

## What a dependent-input proof would need

For each nonzero XOR of the nonapex readouts the same triangular minor gives a nonempty compound parity of the B-spaced pools, with at least one chosen pivot pool. Bounding the conditional Walsh biases of these compound parities, given the two endpoint residues, is sufficient: if each is at most β in absolute value, the conditional TV is at most β sqrt(2^(k−1)−1)/2 by Parseval and Cauchy–Schwarz. Individual pool biases alone are not enough for dependent residues. These are explicit correlations of prime endings at named ordinal positions, not a statement about uniform residues of independently sampled primes.

## Archive parallels

- [Prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): telescoping on the closed word removes the reference current, while the exact open-word counterpart here is a named endpoint bit.
- [Root perspective and recovery](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): the recoverability test uses a triangular marked read rather than only the number of available observations.
- [Clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): equal-period dynamics may lose an independent bit, just as one endpoint coordinate here survives exact pooling of all other rows.
