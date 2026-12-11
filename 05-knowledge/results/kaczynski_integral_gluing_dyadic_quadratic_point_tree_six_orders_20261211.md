# At 2 the quadratic point-lift tree can hide six integral orders

2026-12-11. The [odd-prime result](kaczynski_integral_gluing_quadratic_point_trees_one_ramified_bit_20261211.md) has a genuinely different dyadic analogue. The norm-unit bit becomes two bits, and an unmarked reduction tree can additionally hide which of two neighboring discriminant depths is present.

Let A be a finite free rank-two commutative unital Z₂-algebra, generically étale. Study the **abstract rooted tree** of homomorphisms A→Z/2^e, linked by reduction. “Abstract” is essential: no marked coordinate or ring norm is carried by a vertex. The largest fiber of this tree invariant consists of exactly six pairwise nonisomorphic integral orders.

## Divide the trace before reducing

The unit extends to a Z₂-basis (1,x): its residue modulo 2 is nonzero (otherwise 1∈2A and A=2A). Write tr(x)=b. If b is odd, shift x to trace 1 and get X²−X−a. Its discriminant D=1+4a is odd. There are two points at every positive depth in the split case (D≡1 mod 8), and none already mod 2 in the unramified nonsplit case (D≡5 mod 8). These two isomorphism classes are distinguished by their trees. To see there is no further integral ambiguity, square-equivalent such D are related by the integral basis change x↦v x+(1−v)/2 for odd unit v.

If b is even, tr/2 is an integral retraction to Z₂. Shift to a trace-zero generator and write A≅Z₂[Y]/(Y²−Δ) with Δ=2^m u, u odd. As a marked comparison object the trace-zero line gives the norm Δ up to an odd-unit square. Here m and u mod 8 classify the algebra exactly, by the standard Z₂ square-unit criterion. These orders have one point mod 2 and cannot be confused with either odd-trace order.

## Exact lift profiles and the sixfold seam

For e≤m, the y addresses are exactly the multiples of 2^ceil(e/2), independent of u. If m is odd, there are no points after depth m. If m=2j and e=m+k>m, write y=2^j z with z odd; the equation is z²≡u mod 2^k. The number at depth e is 2^j times the number of unit roots mod 2^k, namely:

    k=1: 1;
    k=2: 2 if u≡1 mod 4, otherwise 0;
    k≥3: 4 if u≡1 mod 8, otherwise 0.

The late persistence test therefore identifies split u=1 (and m from its plateau), and a finite last nonempty **even** depth identifies u=5 with m two less than that depth.

For each last nonempty odd depth d=2j+1, there are six possibilities:

    m=d,     u=1,3,5,7 mod 8;
    m=d−1,   u=3,7 mod 8.

All six have the *same abstract tree*. In the four odd-m orders the address sets are identical throughout. In the other two, the tree agrees literally through e≤2j; at e=2j+1 its point set consists of residues y≡2^j mod 2^(j+1), rather than the previously obtained 0 mod 2^(j+1). The fixed translation y↦y+2^j at every depth preserves the earlier sets, commutes with reductions, and swaps the two final sets. Both cease at the next depth, proving the isomorphism of trees. The six orders are pairwise distinct by the norm-line classification. They share no further ambiguity: odd trace, continued branches, and an even last depth have already been classified.

## Minimal integral repair

For odd last depth d, retain m modulo 2 (which of the neighboring depths) and u modulo 8 (two further bits). They are intrinsic once read from the normalized norm on the trace-zero line and classify the order. Three bits are necessary in the worst case because one abstract tree has six distinct integral orders. If the trace-zero coordinate itself is retained as a mark, the final sets already distinguish the m parity, but still miss all four unit classes in the odd-m case.

This supplies an explicit local test for a gluing formalism: the abstract tree and every individual lift count can agree while a depth bit and a ramified unit class are both missing. A norm line keeps exactly the marking that can be queried to repair the ambiguity. No global shtuka construction or height inequality is claimed.
