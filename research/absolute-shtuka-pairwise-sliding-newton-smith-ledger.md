# All pairwise tests plus sliding chart tests: exact integral gluing ledger

Following the [four-mark Smith seam](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) and [Euler's all-punctures calculation](https://github.com/eliottcassidy2000/math/blob/f701d4dec37bb266ae91f44b38ab2e7ac75c93b3/research/absolute-shtuka-all-punctures-one-hidden-integral-mark.md), mix the complete marked pair bank with ordered sliding charts. The lattice is diagonal in Newton coordinates, despite testing two nonidentical families of overlaps.

Fix positive integer M, n>=2, 2<=b<=n, and sites x_i=M i (0<=i<n). Let I be the integer value vectors admitting a single polynomial with integer coefficients. Let C admit an integral polynomial on every pair, and S_b admit one on every window of b consecutive marks. Let L_k=lcm(1,...,k), d_k=M^k k!, r_k=min(k,b-1). Then
```
(C ∩ S_b)/I  ≅  direct sum for 1≤k<n of Z / [d_k / lcm(M L_k,d_(r_k))] Z.
```
The diagonal factors displayed are in divisibility order, so this is the Smith list. The k=0 factor is trivial, with no constraint on the common constant. For pair checks alone (equivalently b=2), the kth invariant is M^(k-1) k!/L_k. A single common multiplier clears every allowed assignment exactly when it is divisible by the last factor. Each individual factor is seen by a single Newton basis vector.

## Proof

Use the integer unimodular Pascal transform c_k=Δ^k v_0, so v_i=Σ_k c_k binom(i,k). Globally the monic Newton polynomials prod_(j<k)(X−Mj) form a unitriangular basis; their values at Mi are d_k binom(i,k). Integral interpolation is therefore equivalent to d_k|c_k. Reduction by the monic root polynomial ensures that allowing higher degree does not enlarge the lattice.

Every pair admits an integral interpolant iff M(j−i)|(v_j−v_i). Each sequence M L_k binom(i,k) has this property. Indeed expand a translation by d>0 via Vandermonde; for every 1≤j≤k, the factor L_k binom(d,j)=d(L_k/j)binom(d−1,j−1) is divisible by d. Conversely subtract the earlier Newton terms inductively, leaving value zero at the first k entries and value c_k at k. Compare k and k−d for every d=1,...,k. This gives M L_k|c_k. This is the finite-interval specialization of the binomial/lcm congruence-preserving basis, e.g. [Cégielski, Grigorieff and Guessarian](https://arxiv.org/abs/1506.00149).

The b-window requirement is d_j|Δ^j v_i for each 0≤j≤b−1 and feasible i. Although a window checks Newton coordinates only from its left boundary, each shorter interval sits in a full window, so necessity holds for every feasible i. For k<b, use i=0,j=k. For k≥b, take successive differences of the entire order-(b−1) row; then d_(b−1)|c_k. Conversely Δ^j v_i=Σ_l binom(i,l)c_(j+l). Every coefficient here is divisible by d_j under this rule. Combine the two independent requirements by least common multiple, proving the diagonal formula.

For k≥b−1, compare denominator ratios on passing to k+1. The lcm L_k changes by 1 or by a prime dividing k+1 (exactly at a prime power). The window denominator is already constant. Hence the new lcm denominator divides the old one times a divisor of k+1. The numerator grows by M(k+1), so the invariant factors divide their successors. Earlier factors are 1. The formula commutes with extension to Z_p and with coefficient Frobenius over an unramified local ring, since all marked nodes and change-of-basis matrices are fixed. It gives no cross-prime global shtuka descent.

## Five marks separate three notions

At (0,2,4,6,8) with b=3, the nontrivial invariant factors are 2 and 16. The values (0,0,0,0,24) pass all ten pairs and all three consecutive triples. They fail on the skipped triple (0,6,8), where the leading coefficient is 24/[(8−0)(8−6)]=3/2; globally the leading coefficient is 24/(2^4·4!)=1/16. The factor 16 is sharp even though every pair and every consecutive triple has an actual integral polynomial lift.
