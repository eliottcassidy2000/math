# Unequal complete wings give unbounded Smith depth with one shared anchor

This extends the [equal-wing two-by-two seam](https://github.com/eliottcassidy2000/math/commit/a6d2b5c65762f28c181dbca1bcbd7a69486e3b9e). Keep the complete direction flat on the common coordinate and each of m independent wings, of possibly different positive dimensions h_i. Write q_i=p^h_i, H=sum h_i, N=p^H. The group is the image of orthogonal projection of the integer point augmentation lattice into rational points modulo integral points. The ambient dimension here is 1+H.

## Exact Smith law

Form the (m+1)-square integer matrix M and its last m columns F:

    M = [[1−m, q_1, q_2, ..., q_m],
         [ q_1, −q_1², 0, ..., 0],
           ...
         [ q_m, 0, ..., 0, −q_m²]].

The list of p-exponents is the union of:
- H−h_i, repeated p(q_i−2) times for each wing i;
- max(0,H−e), repeated p−1 times for each p-adic Smith exponent e of M;
- max(0,H−e), once for each p-adic Smith exponent e of F.

Zeros denote trivial slots. In particular, at p=3, any m distinct wing dimensions with m≥2 give at least m distinct positive depths. No cycle in the overlap of the flats is necessary: all of the flats still meet along one common anchor line. For p=3 with dimensions 1,2,3,4,5, the exact spectrum in depth:multiplicity notation is

    6:5, 8:1, 9:2, 10:724, 11:237, 12:80, 13:21, 14:4, 15:2.

The equal-wing case p=3 and dimensions 2,2,2,2 gives 4:9, 5:2, 6:85, 7:2.

## Proof of the compression

In each of the p slices of the common coordinate, let T denote the slice total and u_i the integral one-coordinate marginals. The marginals have common total T and every such tuple is possible: put T at one base point and add zero-total corrections on the coordinate axes. The projection on that slice is (sum q_i u_i(y_i) − (m−1)T)/N. Hence every torsion order is a power of p and we may compute over Z_p.

For each wing take b_i to be the mean of the q_i−1 nonbase marginal entries. This is an integral change of coordinates over Z_p: q_i−1 is a unit. It splits the remaining q_i−2 coordinates into the deviations from b_i with sum zero. For integrality of the projected output, first compare two nonbase coordinates. Their marginal entries must agree modulo N/q_i, which is equivalent to every deviation vanishing modulo N/q_i (the number of deviations including the dependent one is a unit). This accounts for exactly one modulus N/q_i per free deviation, independent of the other coordinates and slice totals.

After passing this test one can set the deviations to zero, since they only change the projected output by integers. The base entry in wing i is now T−(q_i−1)b_i. Compare the all-nonbase output with the output obtained by changing one coordinate to the base. Integrality is exactly

    sum q_i b_i − (m−1)T ≡ 0 mod N,
    q_i(T−q_i b_i) ≡ 0 mod N  for all i.

These are the rows of M on (T,b_1,...,b_m). The only cross-slice restriction is sum T=0. In both the input and the congruence outputs use the unimodular change that keeps the first p−1 slices and replaces the final one by the sum. This yields p−1 independent unrestricted M blocks and one block with T=0, namely F. A Smith exponent e for a map modulo p^H contributes the cyclic order p^max(0,H−e). This proves the full law.

## Closed exponents without any large matrix

Sort h_1≤...≤h_m and let S_k=sum_{i≤k}h_i, S_0=0, and v_p(0)=infinity. The valuations of the determinantal divisors (minimum valuations of nonzero k-minors) of F are 2S_{k−1}+h_k for 1≤k≤m. A minor is either diagonal, or uses the top row at exactly one of its chosen column positions; the latter attains the formula by assigning the largest of the k smallest exponents to the top row.

For M these valuations are

    d_1 = min(h_1, v_p(m−1)),
    d_k = min(2S_{k−2}+h_{k−1}+h_k, 2S_{k−1}+v_p(m−k))  (2≤k≤m),
    d_{m+1} = 2H.

Indeed, when both the marked row and column occur and the other index sets agree, the determinant is the corresponding diagonal product times k−m. When the other index sets differ in one place each, the two unmatched indices must attach through the marked row and column; this gives the first term. More unmatched indices give zero. Minors using just one or neither marked index cannot beat the first term for k≥2. The successive differences give the e's. For the five-wing example these differences are (0,3,3,6,9,9) for M and (1,3,5,7,9) for F.

The unbounded ladder is already carried by the within-wing contrasts at depths H−h_i. In contrast, the arithmetic coupling between the wings is concentrated in the single marked matrix, with one additional augmentation restriction. This separates an unbounded precision requirement from an explosion of overlap rank. It is a finite integral gluing result, not a global height estimate or an absolute-shtuka construction.
