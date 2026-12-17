# Every admissible cube-section lattice lifts to primitive integer ledger weights

Let W_r(B) be the smallest maximum positive integer weight for injectively packing [−B,B]^r∩Z^r. For α∈[0,1]^(r−1) let

    K_α={x∈[−1,1]^(r−1): |α·x|≤1},

and let Δ be the critical determinant, the infimum of lattice determinants among lattices with no nonzero point in the interior. Then for each fixed r≥2,

    lim_(B→∞) W_r(B)/(2B+1)^(r−1) = inf_(α∈[0,1]^(r−1)) Δ(K_α).

In particular the tilted four-ledger problem has **no additional arithmetic primitivity penalty** in its leading coefficient. The coefficient in units B³ is exactly eight times the infimum of the tilted critical determinants. The [38/7 lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/90c4c647de0dfa790d005064010d276e970c87ca/research/weil-four-ledger-tilted-section-lower-bound-38-over-7.md) and [152/27 balanced construction](https://github.com/eliottcassidy2000/math/blob/cefade40757ffd8cb5068c0c927566afa1a1a12b/research/erh-four-bounded-ledger-pack-octahedral-integer-weights.md) still delimit that geometric quantity; this does not compute its exact value.

## The integer lift is constructive

A key finite fact is that **every** full-rank rational r by (r−1) frame can be approximated along all large scales by a saturated integer frame, with additive error bounded for that rational frame. Clear denominators to an integer A, and take integral Smith changes U,V such that U A V is a diagonal rectangular matrix with entries s₁,…,s_(r−1) in the first r−1 rows, and a zero final row. For a positive integer t, in these coordinates replace the j-th column by

    t s_j e_j + e_(j+1).

Deleting the first row leaves a triangular matrix with unit diagonal. Thus the new columns extend to a unimodular matrix: the maximal minor is exactly 1. Undo U,V. The result is t A+E for a fixed integer E independent of t, and its columns remain a saturated sublattice of Z^r. In particular it generates the entire kernel in Z^r of its primitive cofactor vector, not a finite-index sublattice. This avoids any coprimality sieve or assumed equidistribution of rounding errors.

## Upper and lower transfer

Let D=2B+1. For any successful weights, make them primitive and put the largest last. The projected congruence kernel has determinant equal to the largest weight; dividing by D gives an admissible lattice in the corresponding K_α, since a relation strictly inside the D-cube has every integer coordinate at most 2B in magnitude. This gives the lower bound for every B.

Conversely pick any interior-admissible lattice Λ for any K_α. Lift its basis to the hyperplane with normal (α,1) by adjoining coordinates −α·x. Multiply the lifted frame by 1+ε. Its nonzero lattice vectors now stay strictly outside the entire closed cube, by a uniform positive margin. This condition persists in an open neighborhood of the full-rank frame: sufficiently large integral coefficient vectors cannot land in the bounded cube, by a uniform positive smallest singular value, and only finitely many remaining vectors must be checked. Perturb the plane slightly if needed so its normal coordinates are all strictly positive, then approximate the frame by a rational one retaining the open condition and positive normal. Its projected determinant and cofactor vector can be chosen arbitrarily close to those of the inflated target.

Clear this rational frame by a fixed denominator q to produce A. Apply the saturated lift with t the closest integer to D/q, so (t A+E)/D converges to the rational frame for **every** large B. The signed cofactor vector, after dividing by D^(r−1), converges to the corresponding real cofactor vector. Because of saturation its entries are already a primitive normal up to sign, and they are all positive after the common orientation choice. The uniform cube margin excludes all forbidden integer relations in the full kernel. Its maximum coefficient divided by D^(r−1) tends to the largest cofactor of the rational frame. On the target with last normal coordinate 1 and all others ≤1, that largest cofactor is the projected determinant of the inflated basis. Let the approximation and ε tend to zero and then take the infimum. This gives the matching limsup.

For a fixed rational strict frame, the weight approximation error is O(D^(r−2)), by the cofactor expansion of t A+E. The implicit constant depends on that frame and is not claimed uniform near an irrational minimizing lattice.

The bridge is the [marked-lattice distinction between rational span and integer saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): mere rounding can produce a hidden common divisor of the cofactors, whereas the shifted unit minor explicitly prevents that. For r=3 the exact finite [carry-one result](https://github.com/eliottcassidy2000/math/blob/d486d0a427ae1ee427ec91108293cbf244871214/research/ramanujan-three-bounded-ledger-integer-packing-exact-and-unique.md) gives a useful calibration. This is an asymptotic equivalence of encodings and convex-body lattices, not a finite prime-sampling estimate.
