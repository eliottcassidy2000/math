# Which large odd wheels make four flips typical?

The [closed wheel histogram](https://github.com/eliottcassidy2000/math/blob/d8d86ad2f9d999a80a8e1266a539b59fd290d8f3/research/gilbreath-all-odd-wheel-closed-flip-histogram.md) implies a sharp extremal statement: as D→∞ over odd wheels, the fraction of endpoints reachable with at most three flips is always Ω(1/√log log D), and this order is attained by products of the squares of inert primes. Thus four flips can be needed for a fraction tending to one, but the surviving proportion cannot shrink faster than this scale. For squarefree wheels containing a split prime ≥13, the four-flip fraction is instead zero.

## Extract the multiplicative density and bound the exceptional subtraction

Write U(D) for the fraction having any ordered triple modulo D, allowing repeats. The local census gives
```
U(D) = U₃ · ∏_(p≡2 mod 3, a≥2, p^a||D)
             [p/(p+1)+p^(−2 floor(a/2))/(p+1)],
```
with U₃=1 when 3∤D, and otherwise the ramified local admissible fraction (≥5/6). Factors 5 or 7 to the first power are harmless in U, even though they can create a distinctness loss.

The difference between U and the actual at-most-three fraction is at most F/D², where F counts admissible endpoints without a distinct triple in the source. In fact F/D²≤8/D. To see this, each factor has C/q≤1 from the table; P can be nonzero only at q=3,5,7,9, and among these one can include at most one of 3 and 9. Writing F as the sum of the constant and linear terms shows
```
F ≤ D[1 + Σ_(q|D, P_q>0) P_q/q] ≤ 8D.
```
The last displayed constant 8 is a convenient uniform bound: the largest possible ratio sum is 2+2+3=7 at q=3,5,7. Thus the O(1/D) correction is negligible in the extremal limit. Singleton rescues only reduce it.

## Sharp order of the surviving fraction

Each factor in the inert product is at least 1−1/p. Take y=log D. The product over inert p≤y is bounded below by a constant times 1/√log y by [Williams' Mertens theorem in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). Including additional primes p>y dividing D changes this bound only by a constant factor: there are at most log D/log y such primes, and their reciprocal sum is O(1/log y). This proves the lower order bound.

For sharpness take D_y=∏_(5≤p≤y, p≡2 mod 3) p². At each of these factors the bracket is 1−1/p+1/p². The ratio of this factor to 1−1/p has a positive finite product, because it differs from one by O(p^(−2)). The prime number theorem in the fixed progression gives log D_y∼y. Mertens therefore gives U(D_y) asymptotic to a positive constant divided by √log log D_y, and the distinctness correction is zero since each inert exponent is at least two. This proves sharpness. These extremal wheel densities concern sign flips, not the density of prime labels or actual Gilbreath counterexamples.
