# A prefix-occupancy boundary for the Erdős #25 first-kill sieve

The [first-kill boundary](./erdos25-first-kill-local-summability-surviving-boundary.md) bills a whole reciprocal n_i^(-1) when the new part of row i touches a neighborhood at all. Here is an exact finite computation of a cheaper charge that also reads how late the first new hit occurs. It follows the [local-update/global-read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md); replacing new hits by a yes/no certificate loses magnitude.

Keep the delayed-sieve definitions: n_i increase, E_i=B_i minus all earlier cylinders, and x can be removed by the first-kill piece E_i only once x≥n_i. For basic clopen U put

    b_i(U) = sup_{X >= 1} #(E_i ∩ U ∩ [n_i,X]) / X.

This is at most 1/n_i since the row has one residue modulo n_i and is delayed through n_i−1. Define K_prefix to be the complement of the union of U with Σ_i b_i(U)<∞. Then for the undelayed survivor S, δ=μ(S), and delayed survivor A,

    0 ≤ δ − lower_d(A) ≤ μ(S ∩ K_prefix),
    upper_d(A) ≤ δ.

Indeed, outside any clopen O containing K_prefix, finitely many cheaper summable neighborhoods cover O^c. The union bound charges the tails by their sums of b_i, uniformly in X. Inside O the late extra removals are bounded by the finite-prefix survivor in O, whose natural density is its Haar measure. Let the prefix grow, then shrink O. The upper bound follows by truncation alone. In particular K_prefix is contained in the reciprocal first-kill boundary. No equality of boundaries or general vanishing assertion is needed.

## The charge is an exact finite statistic

Choose any common period L of the clopen set E_i∩U; for example, the least common multiple of the row moduli up through i and the modulus of U. List its hits after activation over one full period as
```
n_i ≤ x_1 < ... < x_s ≤ n_i+L−1.
```
Then
```
b_i(U) = max( s/L, max_{1 ≤ j ≤ s} j/x_j ),
```
with empty maximum zero. Between successive hits the ratio only decreases. At the j-th hit of a later period the ratio is (j+ks)/(x_j+kL), a convex combination of j/x_j and s/L. Both the base hits and the limiting periodic rate are available. This shows which finite data are required; no efficient enumeration of a huge period is asserted.

For a single surviving class modulo L with first active hit x_1, the charge is max(1/L,1/x_1). Thus the eventual density and the activation cut are separate. Neither can safely be dropped in general.

## Sharp finite separation even when the new piece is nonempty

Fix k≥1, take an odd n>2^k, and define r≡2^k n mod 2^k, so r=0. As earlier rows use the k moduli 2,4,…,2^k with residues 1,2,…,2^(k−1), respectively (row modulus 2^j removes exact valuation j−1). Their undelayed survivor is precisely 0 mod 2^k. The new row of modulus n and residue zero is first-kill on exactly the multiples of L=2^k n. The original delayed sieve agrees with the first-kill assignment: if an earlier row hits one of the new row's multiples then it is already active.

For the whole neighborhood U, this nonempty new piece has b_i=1/(2^k n), a factor 2^k below the reciprocal charge. At the opposite endpoint, keep r≡n mod 2^k instead by successively excluding the sibling residue of the path to r in the binary residue tree. The same modulus n and same new Haar measure 1/L now have first active hit n, and b_i=1/n. Thus new Haar mass alone cannot replace the delayed prefix charge; timing can change the answer by the entire factor 2^k.

This is a sharpened sufficient natural-density test and a finite separation between its input charges. It is not a general solution or a strict example for the infinite boundary inclusion.
