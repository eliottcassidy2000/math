# Two-gap first contact: exact multiplicities just below maximum drive

In the [aperiodic two-gap first-contact formula](https://github.com/eliottcassidy2000/math/blob/384bac3ae617c00630a5556f3d373090ecfb2106/research/gilbreath-two-long-gaps-first-contact-aperiodic-pascal-syndrome.md), a binary inner collar of length n has signed drive difference Δ in [−(n−1),n−1]. The first hole was known: Δ=n−2 is impossible. Here are exact counts of binary collars at the next two scores, for every n≥7:

- **Δ=n−3:** exactly popcount(n) collars.
- **Δ=n−4:** exactly twice the number of nonzero masks j≤m=n−1 having exactly one strict bitwise supermask ≤m.

In particular the first attainable score below the top has a **unique** collar at powers of two, and k+1 collars at n=2^(k+1)−1. This counts marked binary inputs, not occurrences among primes. By reversing the collar the counts at the reflected negative scores are identical.

## Exact Pascal code, not independent edge bits

XOR the input with the maximizing left pulse. Its left edge before the apex is all one, and its right edge all zero. The deficit n−1−Δ is then the total Hamming weight of the two edge words excluding the common apex. This is a weight in a linear code, rather than independent left- and right-edge reads.

Write m=n−1 and let l_t be the left edge including the apex. Pascal inversion gives g_j=Σ_i binom(j,i)l_i over F₂. For the right edge, the coefficient polynomial for right read r_t in l_i is
```
Σ_(j=0)^t binom(t,j)(1+X)^(m−j) = X^t(1+X)^(m−t).
```
Reverse both edge orders, putting a_j=l_(m−j). Then the code is exactly
```
(a_1,…,a_m ; (Pa)_1,…,(Pa)_m),
(Pa)_j = Σ_(i submask j) a_i.
```
The omitted a_0 is the shared apex. The marked-node weight identity in this form is a two-shore Pascal code, sharing the same input in both shores. It complements the [marked K4 XOR chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-marked-k4-contact-reset.md), where each bit is an output attribute with its original labels retained.

On the a_0=0 branch, the lower-triangular Pascal map on indices 1,…,m is an involution. Weight two requires a single unit input whose column has weight one; that means its index is a maximal mask in [1,m]. Weight three is either a unit input mapping to a two-entry column or the transposed event. The latter contributes the same count by the involution. On the a_0=1 branch the map becomes 1+P'x on the remaining positions, still an involution because P' fixes the all-ones vector (every nonzero Boolean index has an odd number of nonzero submasks). The zero vector has mate of weight m. A unit vector's column has at most ceil(m/2) entries (every supermask must carry a specified bit of the unit's index), so its mate in the affine branch has weight at least floor(m/2)≥3. By involution the affine branch contributes no words of weight two or three when m≥6.

## Closed bit formula

The maximal masks are m itself and, for each set bit i of m, the mask with the same higher bits, bit i switched off, and all lower bits switched on. The latter is maximal precisely when the lower bits of m are not all ones. Hence the number is 1+popcount(m)−trailingOnes(m)=popcount(n).

For the next score, let r(M) be the number of trailing ones of a maximal mask M. An index with exactly one strict supermask M must have the form j=M−2^b. To avoid a second extension from a smaller bit one needs b<r(M). The smallest other available bit is then r(M). Therefore the permitted removals satisfy
```
2^b < M+2^r(M)−m.
```
For M=m this contributes trailingOnes(m). For the maximal mask made at set bit i of m, put C_i=2^i−1−(m mod 2^i)>0. It contributes ceil(log₂ C_i). This gives the second count explicitly: twice trailingOnes(m) plus twice the sum of ceil(log₂ C_i) over those set bits with C_i>0. The resulting weight-two and weight-three formulas were cross-checked by complete Gray-code enumeration for n=7,…,24. Neither formula requires assuming the two edge drives have independent joint law.
