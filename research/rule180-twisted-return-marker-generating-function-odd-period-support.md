# Rule 180: a rational marker count and the exact odd stationary periods

[Shannon's twisted-return formula](https://github.com/eliottcassidy2000/math/blob/bf30160139261348312aca88521f44ee46f08142/research/rule180-twisted-ring-returns-pascal-necklaces.md) separates anchored binary Pascal chains from the alternating cyclic case. Its marker sum can be replaced by a single rational coefficient, with no enumeration of marker words. The same decomposition gives the exact set of odd stationary periods. These are control results about Rule 180, not the single-seed Rule 30 prize orbit.

Let g=gcd(p,s), c=p/g and B=2^v₂(ct) for a moving-frame return T^t x=S^s x on a p-site ring. Define
```
A_B(z) = (2z³/(1−z)) Σ_(j=0)^(B−2) (2z²)^j       (empty if B=1).
```
The **nonalternating marker contribution** in the cited theorem, including the all-zero marker but not its separately counted all-one state, is exactly
```
1 + [z^g] z A'_B(z)/(1−A_B(z)).
```
The alternating polynomial-gcd contribution is unchanged. For fixed B≥2 let ρ_B be the positive root of A_B(ρ)=1. The coefficient grows as ρ_B^(−g) with leading constant one, and ρ_B>1/2. As B grows,
```
ρ_B = 1/2 + 2^(−(B−1))/12 + O(B·2^(−2B)).
```
This isolates the loss from breaking marked Pascal chains from the separate arithmetic of a cycle.

## Why the finite sum is rational

A nonzero cyclic marker consists of separated ones. Distances between successive ones are at least two. Free sites occur one per marker; a stride-two chain of length ℓ consists of ℓ marker sites joined by ℓ−1 successive gaps of two. Since the perfectly alternating marker is excluded here, every cycle has a gap at least three. Cut into blocks after each such gap. Each block consists of j consecutive gaps of two and a final gap of size at least three. The limit ℓ<B is exactly j≤B−2, and its weight is 2^(j+1), one free bit per marked site in the block. This gives A_B.

For m blocks, ordered sequences with the correct total length have total weight [z^g]A_B(z)^m. Their named cyclic placements are counted by multiplying by g/m: choose the labeled index of the initial block, then divide by the m ways of naming a first block in that same cyclic placement. This remains exact for repeated identical blocks because the initially chosen indices are distinct. Summing over m and applying z times the derivative of −log(1−A_B) yields the formula. The zero marker supplies the extra one.

For the asymptotic, allowed block lengths include 3 and 4, so the positive pole is the unique pole on its circle by the triangle inequality and the equality case for positive coefficients. It is simple and the expression has principal part 1/(1−z/ρ_B). The infinite series A_∞ equals one at 1/2 and has derivative 12 there. The finite series misses exactly 2^(−(B−1)) at 1/2. On a fixed neighborhood of 1/2 its derivatives converge to those of A_∞; at 1/2 the first-derivative error is O(B·2^(−B)). Taylor expansion gives the stated displacement.

## Exact odd stationary period support

For p odd, only the constant rows have odd stationary period. For p even, the set of odd stationary periods is **exactly the odd divisors of p**.

For necessity on a nonalternating marker, T has a power-of-two order on its sentinel-chain register (take a common multiple of the finite chain periods), and the spatial shift S has order dividing p. They commute, so the odd part of the period of F=ST divides the odd part of p. An alternating nonconstant marker is swapped by every odd stationary time, so it cannot contribute an odd return. On an odd p-site ring an odd fixed time has B=1, so the formula above leaves just constants.

For sufficiency let an odd divisor d≥3 of an even p be given. Choose a marker of least spatial period d with exactly one 1 in each length-d block. All free-site chains have length one. With stationary time t=d, the anchor orbit has even size p/d; the length-one chain toggles once per odd return interval and closes after the full orbit. This yields a row fixed by F^d, and the marker's minimal spatial period forces its exact stationary period to be d. Period one is realized by the constants.

This gives a marked-circle control for Gilbreath's Pascal dynamics: only the alternating marker needs unanchored cycle algebra. Compare the [finite clocks versus full sections](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7). Neither the saddle point of this rational count nor the odd-period classification settles an open Rule 30 problem.