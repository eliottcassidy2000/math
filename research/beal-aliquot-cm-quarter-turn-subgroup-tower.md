# Subgroup aliquot sums in the Beal–CM quarter-turn tower

The [order-36 Beal group](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) occurs at the first 3-torsion level of E: y²=x³−x, where j=1728. The [signed aliquot model](https://github.com/eliottcassidy2000/math/blob/681badb517db09eaeaa861b49cfc6ca892da12f7/research/beal-octal-prime-power-ghosts-and-aliquot-monodromy.md) keeps a central sign and has order 72. Here are exact all-depth proper-subgroup sums, plus a test distinguishing the sign extension from a torsion-level lift.

## Two towers with the same quarter-turn on translations

Let V=(Z/3^r)², N=9^r, and let J(x,y)=(-y,x). Define G_d(r)=V⋊C_d for d=4,8 with generator acting by J in both. G_4(r) is precisely the translations by E[3^r] over C, with the quarter-turn fixing the origin: use E(C)=C/(c Z[i]) for a nonzero c. G_8(r) is an abstract lift of the signed model, not an additional automorphism of E. There is no faithful realization of its order-eight marked generator on V that reduces to the given quarter-turn mod 3: its fourth power would belong to the kernel of GL₂(Z/3^r)→GL₂(F₃), a 3-group, and also have order two. This forces it to be the identity. The extra sign really requires a different register.

## One marked subgroup formula

A subgroup has intersection L with V and projects onto the unique cyclic subgroup of order m dividing d. It is determined by L and the coset t+L of a lift of the fixed projection generator. In V/L the sole condition on that coset is
    (1+R+⋯+R^(m−1))t=0, where R=J^(d/m),
and L must be R-stable. Conversely these conditions give a subgroup of order m|L|, with no double counting. To see this, generate by L and (t,g^(d/m)); the power relation puts its mth power in L and its conjugation preserves L.

* For identity action, multiplication by m on V/L is invertible, so the coset must be zero.
* For action −I, every L is stable and the sum operator is zero. There are N/|L| cosets.
* For action J, the operator is again zero but the stable L are exactly 3^a V for 0≤a≤r. Indeed V is cyclic as a Z[i]/(3^r)-module and 3 is inert in Z[i], so its ideals are precisely the successive powers of 3; equivalently a vector with a unit coordinate generates the whole module under J because its determinant with Jv is a unit mod 3.

In particular the ordinary integer aliquot sum counts subgroup order in a cyclic group, once per proper divisor. For G_4(r), its distinct **proper** subgroup orders are every proper divisor of 4N except 4·3^e for odd e, since an odd 3-exponent cannot come from a J-stable L. For G_8(r) the missing proper divisors are instead 8·3^e for odd e. The exact deficit against the cyclic aliquot sum of distinct orders is therefore d·3(N−1)/8 in either case. At r=1 the deficits are 12 and 24. The missing order 12 does not disappear in the order-72 model because of a lifted line: it reappears through the projection of order four, acting only by −I. The corresponding missing order moves to 24.

## Weighted sums with multiplicity

Write S=∑_L 1 and W=∑_L |L|. Then the respective proper sums are
    G_4: W + 2 N S + 4 N r,
    G_8: 3 W + 4 N S + 8 N r.
The terms come from the list of actions above, deleting the full group. For closed finite sums, parameterize the preimage of L in Z² with columns (3^a,0),(b,3^c), where 0≤a,c≤r and 0≤b<3^a. Containing 3^r Z² requires 3^a | 3^(r−c)b. There are 3^min(a,r−c) choices and |L|=3^(2r−a−c). Thus S and W follow by summing those terms and their order-weighted versions over (a,c).

At depths r=1,2,3 the proper sums are respectively (166,354), (4693,9705), (123520,251004). Direct enumeration of every subgroup by adjoining one generator verifies both first-level results. The distinct-order ledger at depth one is 43 in G_4 versus 166 with multiplicity, and 99 in G_8 versus 354 with multiplicity (the cyclic aliquot sums are 55 and 123).

These are arithmetic fingerprints of the shared affine group, not an identification of the Beal cover with E or a claim about its Jacobian. In particular two quotient systems with the same action on the nine translations need not agree on either the possible subgroup orders or their counts.
