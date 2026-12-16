# The same −1 squareclass controls nodal splitting and a missing subgroup order

This extends the [prime-power node and aliquot comparison](https://github.com/eliottcassidy2000/math/blob/311b0dc103e2ddd98b4a5b1997be01e05427698f/research/beal-nodes-prime-power-tables-aliquot-36-1728.md) from the 36-element group to every odd prime. The [Beal Kummer construction](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) gives C_m²⋊C₄ with signed quarter-turn. For odd prime p write G_p=F_p²⋊〈J〉 where J(x,y)=(−y,x). The same family occurs as the deck groups of [p] on the j=1728 elliptic curve followed by its order-four quotient. The genus and ramification need not agree with the Kummer family.

The exact common mechanism is this:

* At a rational Beal node, the two branches are rational at an odd prime p exactly when −1 is square mod p.
* The divisor **4p** of |G_p|=4p² is realized as a subgroup order **if and only if** −1 is square mod p. It is the only divisor potentially missing, and a split prime gives exactly **2p subgroups of order 4p**, not merely one.

Thus in the user's octal classes 1,3,5,7, the node type alternates split/nonsplit and the subgroup order is present/absent in exactly the same pattern. The χ_p(2) bit changes the number of rational nodes but not the subgroup test. This is an identification of the local quadratic gate (T²+1), not an identification of nodes with subgroups.

## Two aliquot refinements

Let ε be 1 for p≡1 mod 4 and zero otherwise. The ordinary proper-divisor sum of 4p² is 7+7p+3p². Keeping each *realized proper subgroup order once* gives exactly

    7+7p+3p² − 4p(1−ε).

Keeping *each proper subgroup* instead of each order gives the different exact sum

    1+p+(2p+12+8ε)p².

At p=3 the three reads are 55,43,166. At p=5 they are 117,117,756. For the last formula the jump between the two polynomial laws is 8p², precisely the contribution of the 2p new subgroups of order 4p. These refinements are not ordinary aliquot iterations; they mark either the available orders or all their realizers.

## Proof

If H≤G_p, mark W=H∩F_p² and d=|image(H→C₄)|. For d=1 all subspaces are possible: 1, p+1, 1 in dimensions 0,1,2. For d=2 every W is invariant because J²=−I. For d=4 precisely the J-invariant W can occur. The one-dimensional invariant spaces are just the two eigenlines when T²+1 splits and none otherwise. This proves the missing-order statement and its connection to the nodal branches.

For d=2 or 4 and a fixed invariant W of dimension w, take the unique coset modulo W of the affine translation vector above the distinguished generator of the image. There are exactly p^(2−w) choices. Every choice works: the geometric sum of the linear generator over its order is zero, for −I and for J, so its affine lift has the required power relation. There is no overcount because the fiber of the distinguished generator in H is one coset of W. The order is dp^w. For d=1 the orders sum to 1+(p+1)p+p². For d=2 they sum to 4p²+2(p+1)p². For d=4, omitting the full group, they sum to 4p²+8εp². This gives the formula above.

At j=1728, let E:y²=x³−x and ι(x,y)=(−x,iy). Over characteristic zero, ι²=−1, and the matrix on E[p] has determinant one because the Weil pairing is preserved by a degree-one automorphism fixing the origin. Its eigenvalues over an algebraic closure of F_p are therefore the opposite square roots of −1 (it cannot be scalar of order four, since such a scalar has determinant −1). Thus over F_p it is conjugate to the same J. The quotient x² after [p] has degree 4p²; translating by E[p] and applying ι gives all deck transformations. For p=3 this recovers the literal order-36 bridge to 1728; for p=5 it exhibits the two split lines without changing the elliptic quotient's branch orders (4,4,2). None of these statements uses the preprint's imported height inequality.
