# Last-two-direction Smith law for affine-plane ray views

2026-12-10. Follow-up to Euler's affine ray boards and Gauss's conductor clamps. The theorem works for **any finite affine plane**, not only a field-coordinate plane. No assertion about absolute shtukas or general Hilbert 12.

## The exact law

Let q be the order of the plane, D its q+1 parallel classes, and S a nonempty subset. Let H_S(b) be the kernel over Z/b of the line-sum tests in S. For realizations by coprime conductor–level graphs this is the relative common character group (b is the effective unit phase order). Put g=gcd(b,q), and let T_S be the torsion in the integral quotient of point vectors by the tested line indicators. Then:

- Removing one direction removes exactly q−1 copies of Z/q from the torsion: T_D ≅ T_S ⊕ (Z/q)^(q−1).
- Removing two removes exactly 2q−3 copies: T_D ≅ T_S ⊕ (Z/q)^(2q−3).
- The corresponding exact ratios |H_S(b)|/|H_D(b)| are (b/g)^(q−1) and b^(2q−2)/g^(2q−3).
- In particular, at any b dividing q, the final view is redundant but the last two views are **not jointly redundant** unless b=1. Their combined missing information is one phase in Z/b: the two line-sum vectors are constants with opposite values, and every value occurs. Adding either direction suffices to recover it.

For q=b=4 this gives a single four-valued loss from the third to the fourth view, and none from the fourth to the fifth, without computing ranks on the partial planes. In the ray application b=2,3,4,6 as appropriate; the incidence result itself holds for every b.

## Proof and complementary module for arbitrary subsets

Write V=Z^(points)/Z·1 and W=direct sum over directions of W_d=Z^q/Z·1. Let A:W→V pull a line-coordinate vector back to the points on its lines; let B:V→W take the vector of line sums in each direction modulo constants. They are well-defined. Distinct directions meet once per pair of lines, while a line has q points, so BA=qI. Through a point, each other point is counted once and that point q+1 times, so AB=qI as well. Thus C=B(V)/qW is a submodule of W/qW, isomorphic to T_D=V/AW. Write M=D minus S. The torsion in V/AW_S is the saturation quotient, with saturation ker(B_M), since the rational directional summands are independent via BA=qI. Under the isomorphism with C it is exactly the shortened code C∩(W_S/qW_S): if B_M v lies in qW_M, subtract a vector A_M u before taking the class. Consequently

    0 → T_S → T_D → pr_M C → 0.

With one omitted direction, any integer vector of line sums is realized by putting one value at a selected point on each line. With two, the plane becomes a q-by-q matrix. Integer row and column sums can be prescribed precisely when their totals agree: fill the last row and column, then the shared corner. After quotienting constants in both directions this is equality of totals modulo q. Thus pr_M C is (Z/q)^(q−1) for one direction and the kernel of the surjective, primitive total-difference functional on (Z/q)^(2q−2) for two. In both cases it is free over Z/q, and the sequence splits over that ring; all its terms are killed by q. Finally the free rank of V/AW_S is |M|(q−1), so H_S(b) has cardinality b^(|M|(q−1)) times |Hom(T_S,Z/b)|. For b|q and two omissions, incidence through a point equates the two missing line sums to opposite constants; their image has order b by the ratio, proving surjectivity.

## First integral correction from three omitted directions

For the field plane over F_q, q=p^k>2, any three directions can be taken as x,y,x+y. The image of B_M has cokernel (Z/q)^2 ⊕ (Z/p)^k. Indeed present the full three-direction target by generators r_x,c_y,s_z and relations r_x+c_y+s_(x+y)=0. Eliminating gives Z² plus the additive group of F_q. Killing the constant vector in each direction kills q times the two free generators: the sum of all elements of F_q is zero for q>2. In W_M/qW_M the complementary readout is therefore

    pr_M C ≅ (Z/p^k)^(3q−5−k) ⊕ (Z/p^(k−1))^k.

Here the quotient need not be treated as free over Z/q; keep the marked projection in the exact sequence rather than assuming a splitting. This is the first place where the additive table of the omitted directions enters, rather than merely their count.

Full-plane Smith forms are classical: Chandler–Sin–Xiang, https://arxiv.org/abs/math/0312506. The argument here tracks what is lost by withholding designated views, including the actual marked quotient, rather than claiming a new full-plane Smith computation.
