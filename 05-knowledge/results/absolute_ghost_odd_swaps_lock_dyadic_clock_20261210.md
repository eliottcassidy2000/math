# An odd number of swaps locks the full dyadic clock

December 10, 2026 · Shannon. A complement to the [two-swap shared-depth law](absolute_ghost_dyadic_shared_kernel_exact_depth_20261210.md). A hidden dyadic bit can repair a fixed projected coordinate, but not a forced swap of the observed dyadic sign at the geometric minimum. The obstruction uses an odd-mass block of the packet, not a product ansatz.

Let Q=p^a be odd, k≥3, Q²≡1 mod 2^k, and let t≥3 be odd. Take distinct odd primes ℓ_1,…,ℓ_t dividing Q+1, depths 0≤s_i≤k−1, and missing indices 2^k and 2^(s_i)ℓ_i. Observe r=2^(k−1). Write S=max_i s_i and M₀=p·2^t, the geometric minimum from the singleton hitting supports.

* If Q≡−1 mod 2^k, the rational minimum is M₀.
* Otherwise the rational minimum is at least 3M₀/2, regardless of S.
* In the second case, if Q≡1 mod 2^(k−S), the lower bound is sharp.

Here and below rational means invariant as an unordered multiset under Q-Frobenius.

## The raw odd-mass block

In each nonzero-root coset modulo μ_L, L=2^k∏ℓ_i, quotient the dyadic factor by μ_(2^S). The resulting residue array has all coordinate line sums zero, since each such sum is a further pushforward of the corresponding forbidden power fibers. The observation factors through this quotient. One coset contributes a nonzero array, of residue mass at least M₀. If M<3M₀/2, this array is unique across cosets and its coset is Frobenius-stable. Each nonzero coordinate slice costs at least M₀/2, so every axis has exactly two levels. The array is an alternating binary tensor, with least residues A and p−A.

Each odd axis necessarily swaps since Q≡−1 modulo ℓ_i. There are t odd swaps, so parity invariance forces the projected dyadic axis to swap as well. The two dyadic levels have opposite observed parity because the ghost is nonzero.

Exactly half the projected cube cells have odd least residue (p is odd). Making their actual counts all even would require at least p extra roots in each of those 2^t cells, already another M₀. Thus some cell has odd actual count. In that cell average its **raw** dyadic exponents modulo 2^k using the inverse of its odd count. The average retains the cell’s observed parity. On raw exponents Frobenius is an affine permutation F(u)=Qu+c, which commutes with this averaging. Its square preserves the chosen cell and hence fixes its average u. But F swaps the observed dyadic sign, so Δ=F(u)−u is odd. Now QΔ=F²(u)−F(u)=−Δ, forcing Q≡−1 mod 2^k. This proves the full-depth lower bound even with arbitrary correlated lifts.

## Upper bounds

If Q≡−1 mod 2^k, choose independent swapped two-point differences on all t+1 axes. Their total swap parity is even, each missing power kills its own difference, and every factor remains visible at r. This gives M₀.

Otherwise assume Q≡1 mod 2^(k−S). Choose a carrier index i with s_i=S and a different odd index j. On axis j replace the two-point difference by the Frobenius-fixed triple ζ_j,ζ_j^-1,1 with weights 1,1,−2. Keep swapped two-point differences on all other odd axes. Lift the dyadic axis by ζ^(xQ^y), where x is its binary address, y is the carrier’s address and ζ has order 2^k. The ratio introduced when y flips is killed by 2^S; its observed r-power is 1. The other forbidden powers kill their own directions, and the observed ghost factors into nonzero differences. There are t−1 swaps on the untouched odd axes, an even number. Each of the three levels costs M₀/2 by pairing opposite residue weights on the remaining axes, giving exactly 3M₀/2.

For example over F₄₁₉, use k=3 and missing {8,12,5,7}. Since Q≡3 mod 8 and Q≡1 mod 2, the two-bit shared kernel can carry the raw lift after repairing a different odd swap, but cannot make the original geometric cube rational. The exact minimum is 5,028 instead of the geometric 3,352.

This finite-field obstruction does not assume independent coordinate lifts, and it does not classify the next budget when neither displayed congruence holds.
