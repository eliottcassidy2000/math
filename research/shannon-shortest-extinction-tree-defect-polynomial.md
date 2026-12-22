# A defect polynomial for recursive shortest extinction words

Use the [shortest listing criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md), and restrict to the independent binary coset-tree listings counted by R(G). Let G=A×C2^b, Q=G/G[2] of fixed order q, h=|G[2]|; N=qh. Let I be the number of adjacent involution hops and D=N−q−I, which is nonnegative by [the exact hop spectrum](https://github.com/eliottcassidy2000/math/blob/e8828d00d23d7df6e2f15b12ac7e3d792146e1a4/research/shannon-shortest-extinction-complete-involution-hop-spectrum.md).

Write E(h) for the elementary-abelian tree count at order h. The maximum-I tree count is exactly
```
L_Q(h) = h^(q−1) E(h)^q R(Q).
```
Indeed maximum I means every h-element torsion coset is visited in exactly one uninterrupted run. In a binary coset tree, every split before reaching size h therefore has to respect those cosets (the two half sizes are multiples of h). The quotient is itself a coset tree; the h-element blocks may be filled independently, with h choices of initial label for each except the anchored first.

Define the polynomial Z_Q(h;z)=Σ_{recursive listings} z^D / L_Q(h), with constant term 1. All formulas below are coefficientwise or in total absolute coefficient norm.

## Exact recursion

For q=1, Z=1. Otherwise let h0=|Q[2]|, B_q(z)=((q−1)z^q+z^(q−1))/q. For index-two K<Q put w_K=R(K)^2/Σ_{[Q:J]=2} R(J)^2. Then
```
Z_Q(h;z) = Σ_K w_K Z_K(h;z)^2
          + [q R(Q) 2^(1−q) (h−h0)/(h−1)^q] B_q(z) Z_Q(h/2;z)^2.
```
If h=h0, the second summand is omitted.

To prove this, the first half of a tree determines its index-two subgroup H. When H contains G[2], the corresponding quotient subgroup is K; the cross seam cannot be an involution, and defects add. The anchor factor |G|/2 counts initial labels for the second half. Substituting L_K and the R(Q) recurrence gives w_K.

Otherwise there are h−h0 admissible hyperplanes, all with quotient Q and torsion size h/2, as in [Euclid's fixed-quotient recurrence](https://github.com/eliottcassidy2000/math/blob/0e6a6352e4037d8a09b8b1405e3d4615c77ef6d2/research/euclid-gilbreath-exponent-four-rank-recursive-fraction.md). The internal maximum is N−2q. Among the |G|/2 possible initial labels for the second branch, h/2 give an involution hop from the last vertex of the first branch; this fraction is 1/q, independent of the first internal listing. Thus the additional defect is q−1 or q with the probabilities in B_q. Finally E(h)=(h/2)(h−1)E(h/2)^2; replacing E(h/2)^2 gives the displayed coefficient.

## Universal two-term law, first quotient distinction at order three

For fixed q≥2 write m=q/2 and B=(z+z²)/2. Then
```
Z_Q(h;z)=1+mB/h +(4m+binom(m,2))B²/h² + O_Q(h^−3).
```
In particular, for a uniform recursive listing, the deficit D has
```
Pr(D=0)=1−q/(2h)+O_Q(h^−2),
Pr(D=1)=Pr(D=2)=q/(4h)+O_Q(h^−2),
Pr(D≥3)=O_Q(h^−2).
```
The equal first-order chance of a TWO-hop loss is a distinction from the all-shortest population: [the one-return theorem](https://github.com/eliottcassidy2000/math/blob/af128277d72f8df8c82f645e0553dd4e5d115634/research/nemenyi-gilbreath-torsion-shore-first-and-second-corrections.md) has only one lost hop at first order.

Proof: Euclid's asymptotic gives Z_Q(h;1)→1, so these nonnegative polynomials are bounded in coefficient norm. For Q=C2, the recursion is Z=1+((h−2)/(h−1)^2)B Z(h/2)^2. Iterate expansion, obtaining
```
Z_2=1+B/h+4B²/h²+(36B³−B)/h³+O(h^−4).
```
For q>=4 its second summand is O_Q(h^(1−q)); through order two each Z_K is universal by induction on q, so Z_Q=Z_2^m+O_Q(h^−3).

At q=4 each K=C2 and
```
Z_Q=Z_2² + [R(Q)/2] B_4/h³ + O_Q(h^−4).
```
Thus cyclic C4 versus elementary C2² have the same first two orders but differ at the third by 2B_4/h³, since R(C4)=2 and R(C2²)=6. For q>=8 the direct non-torsion hyperplane term starts at order q−1≥7; the third-order distinction is transported by the actual subgroup weights w_K rather than averaged by subgroup order.

This is an exact count and asymptotic of abstract signed-extinction trees, not a claim about physical prime gaps.

Archive bridges: [signed dyadic seam structure](https://github.com/eliottcassidy2000/math/commit/ee90eaf1457a4f9a7a20937a0f88addd05fd7cb9) motivates separating the local lifted seam type from the quotient; [July loose-branch recursive split](https://github.com/eliottcassidy2000/math/commit/4435dc62f5a9d346f0c2b5a338e1d843a4992e97) suggests keeping the small exceptional branch in norm before expanding; [simultaneous dyadic–ternary phases and crossed seams](https://github.com/eliottcassidy2000/math/commit/a1f7cd45aa6ec91c9026de7a2b7066d5a68da713) motivate retaining both values of the marked crossing rather than replacing them by their average.