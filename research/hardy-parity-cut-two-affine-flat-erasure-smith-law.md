# Two erased affine flats: intersections and disjoint offsets give different Smith laws

Continue the [single affine flat formula](https://github.com/eliottcassidy2000/math/blob/3b1b5d9747b76adaab2a67a12412301181d2a45a). In this note the two flats contain only nonzero addresses, so there is no omitted relation at the original anchor. Let their dimensions be a,b; for disjoint flats put c equal to the intersection dimension of their direction spaces, and for intersecting flats put c equal to the dimension of their intersection. Define the polynomial F(z) of **removed** factors so that [z^j]F counts order 2^(d−1−j), including trivial rank slots.

* Intersecting flats: F(z)=(1+z)^a+(1+z)^b−(1+z)^c.
* Disjoint flats: F(z)=(1+z)^a+(1+z)^b+(z−1)(1+z)^c.

Thus a disjoint offset shifts each shared-direction contribution one layer down instead of subtracting it. In particular two parallel disjoint a-flats give (1+z)^(a+1), consistent with their union becoming one (a+1)-flat over F₂.

## Proof

Use the integral affine automorphism of the complement-indexed evaluation-coordinate module, already proved for a single flat. For intersecting flats choose their common point as origin and choose coordinate subspaces U and V for the directions, with c common axes. The first flat supplies all unit relations e_A for A⊆U, by Boolean Möbius inversion. The second supplies all e_B for B⊆V. The duplicate units are exactly those on the common axes; this proves the first polynomial.

If the flats are disjoint, the offset between them is outside the sum of their direction spaces. Use an extra coordinate z₀ for that offset. The first flat has U active and z₀=0, the second V active and z₀=1. Möbius inversion on the corresponding two point tables gives unit relations e_A for A⊆U, and relations e_B+e_(B∪{z₀}) for B⊆V. If B⊆U∩V, the already removed e_B leaves a unit on e_(B∪{z₀}), whose cyclic order is half that of e_B. Otherwise the relation eliminates e_B (the higher order factor) and leaves the lower-order coordinate unchanged. These eliminations use disjoint pairs of coordinates and introduce no additional relations. This proves the second polynomial.

For example on six free signs, two disjoint nonparallel affine planes with one common direction remove factors 32 once, 16 four times and 8 three times. Parallel disjoint planes remove 32 once, 16 three times, 8 three times and 4 once. The same eight omissions can therefore have different Smith signatures even when each half is a plane. This is an integral address-erasure result, not positive gluing.
