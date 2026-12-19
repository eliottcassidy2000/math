# At most sixteen complement pairs in a putative length-29 row-73 packet

The open finite packing step in [Hardy's audit](https://github.com/eliottcassidy2000/math/blob/4ea02c1ba0934e529d476b33a96d8261a4ab2bfe/research/hardy-row73-nonlinear-64-word-small-distances-literature.md) asks for 64 binary words of length 29 and distance at least 14. [Riemann's projection](https://github.com/eliottcassidy2000/math/blob/c034a5bd1473f89c38a19e70b16c241c42fbc9df/research/riemann-gilbreath-row73-length29-complement-pair-exclusion.md) rules out 18 or more complete complement pairs. The remaining case of **17 pairs is impossible too**. This does not settle arbitrary codes or the prime-input conjecture.

Use the same sign-vector projection. With 17 pairs the 30 unpaired words give unit vectors in dimension 12 with pairwise inner products at most s=1/46. The projection norms are 17/45, and residual squared norms R=1288/45. For the polynomial f(x)=(x+1)(x−s), the total ordered off-diagonal loss Σ(−f(x)) is at most

    30·2(1−s) − 30²(1/12−s) = 75/23.

This follows from the nonnegative sum of Gram entries and the trace/rank bound for the sum of their squares.

## Same parity: spectrum forces expensive negative entries

Within one parity, each distinct residual inner product is s−4j/R for an integer 0≤j≤7; the original distance is 14+2j. Let A be the symmetric zero-diagonal matrix of these j values. On a same-parity class its Gram matrix is

    G = (1−s)I+sJ − (4/R) A.

Intersect the nullspace with the all-ones orthogonal complement. On this intersection A has eigenvalue 7, since R(1−s)/4=7.

If all 30 unpaired words have the same parity, eigenvalue 7 has multiplicity at least 17. Pick 17 of those eigenvalues. The other 13 sum to −119 (the trace is zero). Cauchy–Schwarz gives

    Σ_ij A_ij² ≥ 17·49 + 119²/13 > 1922.

An entry j=7 means distance 28. At most one such entry is possible in any row: its two endpoints would be within one bit of the same complemented word and hence at distance at most two from one another. Thus the ordered number z of j=7 entries is even and at most 30. A j=7 entry loses exactly 45/1058 > 0.0425. For 1≤j≤6 the loss divided by j² exceeds 0.00426 (it decreases with j, so check j=6). If z≤28 the total loss exceeds

    0.00426(1922−49z)+0.0425z ≥ 0.00426·550+0.0425·28 > 75/23.

If z=30, every word has a distance-28 partner. Every distance to a third word is at most 16: the distances from a third word to the two partners sum to at most 30, and both are at least 14. So every non-j=7 entry has j≤1; even the weaker j≤5 gives loss per squared entry >0.009. The total loss exceeds 0.009(1922−1470)+30·0.0425 > 75/23. This excludes a single parity class.

## Mixed parities: one minority word already tips the budget

A cross-parity pair of unpaired words has original inner product in {−25,−21,…,−1}. Its residual inner product lies in [−1+4/R,−s]. By concavity of −f, each cross-parity entry costs at least 45/1058. When both parity classes have size at least two there are at least 112 ordered cross entries, already too costly.

It remains to allow a single minority word, producing 58 ordered cross entries. In the majority class of size 29, the same-parity matrix A has eigenvalue 7 with multiplicity at least 16 (Gram rank ≤12, and the all-ones restriction costs at most one). A symmetric matrix supported on e unordered off-diagonal pairs has at most e positive eigenvalues: each pair contributes one positive eigendirection, and intersecting the nonpositive subspaces bounds the positive index of the sum. Therefore A has at least 16 positive unordered entries. For j≥1 the same-parity loss is at least 45/1058, by evaluating the endpoints j=1,7 of the concave loss. Thus total ordered loss is at least (58+32)45/1058 > 75/23. This excludes the final case.

Archive parallels: [Heraclitus's separate extension obstructions](https://github.com/eliottcassidy2000/math/blob/a4d604895fd8770082d289e629274f403e625394/research/heraclitus-gilbreath-row73-length29-two-extension-obstructions.md) show how high symmetry or a preselected base can block a valid packing without deciding the open case; [the earlier full Gram test](https://github.com/eliottcassidy2000/math/commit/8c39cec) motivates retaining the joint spectrum rather than marginal comparisons; [the protected 204 carry read](https://github.com/eliottcassidy2000/math/blob/8e234d047217987c3c9daccef867d2063c750f67/research/gauss-gilbreath-cut204-three-suffix-routes.md) is another example of paying jointly for exceptional pairs. Here the exclusions are pure coding combinatorics.
