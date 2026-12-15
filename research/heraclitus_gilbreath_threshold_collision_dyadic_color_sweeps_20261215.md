# Cross-row Gilbreath threshold collisions are dyadic; logarithmic sweeps suffice

This extends [Parmenides’s adjacent-turn collision theorem](https://github.com/eliottcassidy2000/each-problem/blob/c4486b6af607c680fa43951a83d8b6534bc0eb57/gilbreath/threshold-sweep-turn-collision-exact-last-layer.md) to collisions separated by any number of folds. It concerns named magnitude edges in any strict real chamber, not an asserted distribution or extra measurement on consecutive primes.

Let R_t be the t-th successive absolute-difference row of an N-entry tape. The length of a named edge (t,i,i+ℓ) means index gap ℓ, not its metric value. A strict chamber fixes the signs of all adjacent differences used through depth H. Different formal magnitudes can agree on a proper hyperplane, which is excluded in the generic statements.

## Exact obstruction on collision classes

Two different named edges of identically equal magnitude in a chamber must be in different rows. They share the same initial support endpoints, and **both index gaps are powers of two**. More precisely for depths t<t' they share left endpoint i and ℓ+t=ℓ'+t', so t'−t=ℓ−ℓ'. Every nonsingleton generic collision class therefore contains at most 1+floor(log₂(H+1)) named edges.

Proof. Treat tape entries as independent real generators. Every row is linear on the chamber. Its entry at (t,i) is supported in [i,i+t], with nonzero endpoint coefficients ±1 by induction. Thus the formal linear form underlying a distance edge has endpoints i and i+ℓ+t, with coefficients ±1, proving the endpoint assertion and uniqueness at fixed depth. Two identically equal absolute linear forms are equal up to sign. Reduce their integer coefficient polynomials modulo 2. Every sign disappears and the polynomial for the edge is
     
    z^i (1+z)^t (1+z^ℓ).
     
Cancel the common factors to get (1+z)^(ℓ−ℓ')(1+z^ℓ')=1+z^ℓ over F₂. Write the gaps as ℓ=2^e u and ℓ'=2^f v with u,v odd. Then 1+z^ℓ=(1+z^u)^(2^e), and similarly for ℓ'. The sets of roots other than 1 in the algebraic closure must be identical, hence the odd parts agree (1+z^u is squarefree and all its roots are nonzero). If the common odd part were >1, multiplicities at any nontrivial root would force equal powers of two and thus equal gaps, impossible in distinct rows. Both odd parts are 1. Conversely the resulting polynomial identity always holds for dyadic gaps but is only a **necessary** condition for real equality; signs still matter. A group of s distinct powers of two spans at least 2^(s−1)−1, and here the span is at most H.

## A fixed repair that does not need prior knowledge of turns

Let S=1+floor(log₂(H+1)). Put each edge in channel v₂(ℓ) mod S and sweep all thresholds independently on each channel. If a same-channel pair had a formal collision, both lengths would be powers of two whose exponents differ by at least S. Their index gaps differ by at least 2^S−1>H, impossible. So these S channels recover full generic named rank in *every* strict chamber. For a concrete tape with additional accidental equalities this is not guaranteed; the proof separates structural from accidental losses. For H=1 the scheme prices the adjacent long/short turn. It can use far fewer channels than one bank for every row.

A four-way structural collision already occurs at H=7 on the tape (13,27,22,28,5,1,28,10,12), which has nonzero adjacent differences through all folds. The four outer edges of rows 0,4,6,7 have gaps 8,4,2,1 and their signed magnitude forms are all a_0−a_8 on this chamber. Thus four channels are necessary for this partition-and-sweep model at H=7, even with an arbitrarily fine mesh. At H=3 the tape (2,1,5,2,3) gives the analogous three-way collision through rows 0,2,3, all reading a_4−a_0. These are formal identities on open chambers, not accidental coincidences of the printed integers. Multiplication of binary coefficient polynomials verified the gap criterion for all 32,640 positive ordered gap pairs with 1≤ℓ'<ℓ≤256; direct signed propagation on the examples verified their identical forms.

This explains why the [joint same-prime-run sweep](https://github.com/eliottcassidy2000/math/blob/c1cb7acdd937b7555611f332f23533f4a21ef324/research/gilbreath_one_prime_run_joint_fold_threshold_full_rank_20261215.md) builds monotone rows to obtain one-channel rank. The logarithmic repair is a different observable; it is not a prime-gap theorem, does not say genericity holds on consecutive-prime tapes, and does not reach the wall from 2.
