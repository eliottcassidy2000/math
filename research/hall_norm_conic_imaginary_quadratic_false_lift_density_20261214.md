# The Hall norm conic has a density-one-fifth false-positive class

Apply the [local Hall quartic table](https://github.com/eliottcassidy2000/math/blob/f89ce205b3a4caa6ff21ca84f6e8b3eaf09f2324/research/hall_ordered_root_quartics_local_splitting_at_three_20261214.md) to every imaginary quadratic field K=Q(sqrt(d)), with d<0 squarefree. Write N for the conic U²+3V²=−1, and C,D for those two marked quartic covers. Then:
- N has a global point over K exactly if d≡2 (mod 3), or 3 divides d.
- Both C and D are **everywhere locally soluble** over K exactly if d≡2 (mod 3) or d≡6 (mod 9).
- Thus d≡3 (mod 9) is precisely the class where the conic has a global point but neither marked quartic can lift locally at 3. This is asymptotically 1/8 of imaginary quadratic fields ordered by |d|, or **1/5 of the imaginary quadratic fields passing the norm test**. There is no claim of global quartic solubility for fields that pass the local tests.

## Norm conic

The conic is the norm equation from adjoining sqrt(−3), or equivalently the splitting condition for the quaternion (−3,−1). Over Q it fails at the real place and at 3 only. At all other finite primes it has local points by the maps from the locally soluble quartics in the cited table. At 3, a direct valuation argument shows failure: the terms U² and 3V² have valuations of different parity, so cannot cancel a negative minimum; integral coordinates would give U²=−1 modulo 3. The invariant is 1/2 at each of these two places. Over an imaginary quadratic field the real obstruction disappears. At 3 the restriction multiplies the invariant by the local degree, so it disappears exactly when 3 does not split. The [Hasse invariant restriction and local–global theorem](https://link.springer.com/article/10.1007/s40993-022-00380-3) then give global solubility of N. An imaginary field cannot have a point only at infinity on this conic unless it contains sqrt(−3), in which case the norm can also be explicitly solved in affine coordinates; equivalently, for any isotropic projective conic over an infinite field there are infinitely many rational points, so one avoids the line at infinity.

## Marked quartics

Outside 3 local points persist by scalar extension, and the real places are now complex. If 3 is inert, the local residue degree is two and the marked table grants both lifts. If 3 splits, a completion is Q_3 and both fail. If 3 ramifies, the local ramification index is two and residue degree one, so the table requires sqrt(−3). In a quadratic completion this is equivalent to d/(−3) being a square in Q_3, or d/3≡−1 mod 3. Thus d≡6 mod 9 lifts locally; d≡3 mod 9 does not. In particular the original example d=−6 is one member of that full obstructed class, not an isolated failure.

## Densities

Among negative squarefree integers, the density of divisibility by 3 is 1/4 by the squarefree Euler factors. The two possible nonzero values of d/3 modulo 3 split this equally; each has density 1/8. The two coprime residue classes modulo 3 split the other 3/4 equally, each with density 3/8. All statements follow alternatively by the squarefree indicator sum of Möbius values over square divisors in these fixed residue classes; the errors are O(sqrt X) through |d|≤X. The norm test therefore accepts 5/8 while the locally marked test accepts 1/2, and their difference divided by 5/8 is exactly 1/5. These frequencies use one squarefree radicand per imaginary quadratic field, not arbitrary ordered local extensions.
