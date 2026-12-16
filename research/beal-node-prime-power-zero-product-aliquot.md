# The four Beal point counts at prime powers: the zero-product collar

This extends the [mod-8 point count](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md) on the joint *report* curve C, not the original Beal cover. Its equation in the finite chart is
     
    A(x−1)²+Bx=0,   A=(1+d)^4,   B=64d(1−d)^2.

## A sphere basepoint and an actual modular multiplication table

Near each odd-prime rational node, A is a unit. Complete the square with W=(2Ax+B−2A)/16 and put V=(1−d)(d²−6d+1). The equation becomes

    W² = −d V².

The change from d to V is invertible on the node's residue disk: each zero of V is simple in odd characteristic. Also d is a square unit on the entire disk. This follows from its values 1 and (1±√2)² at the nodes and Hensel lifting a square root. Rescale W by this root to obtain U²+V²=0, over the prime-adic integers and at every finite precision.

In the sphere version of a quotient U/V, the ambiguous output at U=V=0 is addressed by the direction [U:V]. Here the equation selects just the directions ±i, not an arbitrary value at the undefined expression. The unmarked point exists even when those directions do not. For primes 1 mod 4 the invertible coordinate change (a,b)=(U+iV,U−iV) makes this *literally the zero entries of a multiplication table modulo p^k*, with both factors divisible by p. For primes 3 mod 4 it is the zero norm from the unramified quadratic ring; the two factors can't be chosen independently. This is the distinction that ordinary residue coincidences in a Collatz table can miss. A branch map of Collatz preserves its own carries; a table zero only gives a valuation sum, not a branch. In particular these counts are not counts of Collatz orbit joins.

## Point counts and the sharp extra-digit test

Put N=3 when p≡1,7 mod 8, and N=1 otherwise. Let P=p^(k−1). Away from the rational nodes the normalization is an isomorphism. Over each split node it has two branches, with P lifts each; over each nonsplit node it has none. The raw node-disk count at precision k is

    split:      P [1+(k−1)(p−1)],
    nonsplit:   p^(2 floor(k/2)).

For the first count, a=0 contributes P and each valuation v_p(a)=1,…,k−1 contributes (p−1)P. For the second, the norm has valuation 2 min(v_p(U),v_p(V)). Thus the global count is

    #C(Z/p^k) = (p+1)P + N ×
       { P[(k−1)(p−1)−1],     p≡1 mod 4;
         p^(2 floor(k/2)),      p≡3 mod 4. }

At k=1 this is the old list p−2,p+2,p,p+4. The split correction changes sign already at k=2: a node that *removed* a point at precision one is now responsible for extra finite-precision zeros. At nonsplit nodes the raw correction alternates scaling: it equals P for odd k and pP for even k.

Here is the stronger carry test. For k≥2, among node-disk residues modulo p^k, exactly 2P−1 split residues lift to genuine prime-adic points (one coordinate zero), and exactly one nonsplit residue does (both zero). Image from precision **2k−1** equals that genuine image, and precision **2k−2** is insufficient. For split residues with both truncated coordinates nonzero, their fixed valuations are at most k−1 and their product has valuation at most 2k−2; for nonsplit residues with at least one nonzero coordinate the same bound holds for the norm. It is attained by (p^(k−1),p^(k−1)) in split coordinates, or (p^(k−1),0) in nonsplit coordinates. This is sharp for lifting to C. A nonsplit node itself still has *no* normalized branch at **any** precision. At a split node the two normalization directions also remain two directions even when their reports coincide.

Direct homogeneous replay at (p,k)=(3,1),(3,2),(3,3),(3,4),(5,2),(5,3),(7,2),(7,3),(17,2) gave respectively 5,21,45,189,45,325,203,539,1071. For replay use projective representatives (z,1) for z mod p^k and (1,pz) for z mod p^(k−1), for both coordinate lines, and test (a+b)^4(x−y)^2+64ab(a−b)^2xy mod p^k.

## Aliquot, window mass, and what the monodromy remembers

For the [36-element affine group from the related normal closure](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md), the arithmetic aliquot sum s(36)=55 forgets multiplicities of subgroups. The actual numbers of subgroups of orders 1,2,3,4,6,9,18,36 are **1,9,4,9,12,1,1,1**. Thus the sum of the orders of all proper subgroups is **166**, not 55. Proof: intersect a subgroup with A=F₃² and project to C₄. For image 1 count the subspaces of A. For image 2 the generator acts by −1, so all subspaces W are invariant, and each W gives |A/W| complements in the quotient (choose a representative of the affine involution). For image 4 the generator acts irreducibly, so W is 0 or A; again |A/W| choices, because 1−i is invertible on the quotient. This counts each subgroup once by its projection, its intersection, and the coset above the fixed generator.

The ordinary divisor sum σ(36)=7·13 is genuinely factored by 4 and 9, but doesn't count those subgroups. The classical j normalization 1728=12³ has σ(1728)=5080 and s(1728)=3352. All are different readouts. There *is* an intrinsic half in the group: 18 of the 36 elements have order 4, as all nine translations in each generator coset have order 4. But the paper's 3/20 and 13/20 are not fractions of an unweighted 36-element group or a 1728-object set (denominator 20 does not divide either). Nor can 13/20 be s(n)/n for any positive integer: 20 would divide n, and by divisor inclusion σ(n)/n=Σ_{d|n}1/d≥σ(20)/20=42/20, hence s(n)/n≥22/20. The [paper's two overlap windows](https://github.com/eliottcassidy2000/abstract-structures/blob/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04/concepts/guarded-computation/beal-twelve-sheet-cover-jacobian-and-equation-numbers.md) involve weights, not this divisor or subgroup count. The common lesson is to keep the actual objects under the sum: branches, subgroups and overlap windows cannot be replaced by their numeric labels.
