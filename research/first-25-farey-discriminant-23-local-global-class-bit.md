# Discriminant 23: every local Farey triangle glues, but the integral chart can still be wrong

This extends the [hexagonal Farey descent](https://github.com/eliottcassidy2000/math/blob/9b37238d44d24ac65d7e9f9948868b3d38efe80d/research/first-25-eisenstein-farey-triangle-height-descent.md) and the [dual norm atlas](https://github.com/eliottcassidy2000/math/blob/d6c1bdcba1bf2716108e4cda3eb0f6a0de80144f/research/fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md). Replacing 3 in that area law by 23 reveals a missing global bit *even when all three sides are solved together at every prime*.

Take Q0=x²+xy+6y² and Q1=2x²+xy+3y², both of discriminant −23. The norm triangle (2,3,6) comes from the two coordinate basis vectors and their sum in Q1. It is realizable with a determinant-one basis in Q0 over every Z_p, hence simultaneously mod every positive integer by CRT, and over the reals. But it is not realizable in Q0 over the integers. Indeed Q0=(x+y/2)²+23y²/4 never takes value 2 on integral inputs.

## Same triangle, including the marked area at each prime

At every odd prime p choose a primitive u=(x,y) with Q0(u)=2 in Z_p. For p≠23, solve (2x+y)²+23y²=8 over F_p by intersecting the two sets of size (p+1)/2; a solution is nonsingular, so it lifts. At p=23 use y=0, x=5 mod 23, and lift. Extend u by v to determinant one; adding t u to v changes the polar coefficient B by 4t, so make B=1. Then the discriminant gives Q0(v)=(1+23)/8=3 and Q0(u+v)=6.

At p=2 solve x²+x+4=0 by Hensel starting at the odd root, and choose u=(x,1), v=(-1,0). The determinant is one; the polar coefficient is −2x−1 ≡1 mod 4, so once again an integral t sets it equal to one. The integer nonexistence therefore cannot be repaired by adding more local precision or by retaining the determinant as one more check.

## Exactly two descent basins

For any positive integral triple on the 23-area equation, sort A≤B≤C and replace the largest by C'=2(A+B)−C when this decreases it. The two C-roots are A+B±sqrt(4AB−23); both are positive since their product is (A−B)²+23. If the lower root is itself at least B, then 4AB≤A²+23, hence A≤2. With the discriminant square and nonnegative, A=1 forces B=6 and the lower root 6, while A=2 forces B=3 and the lower root 4. These give exactly the two terminal triples (1,6,6) and (2,3,4). The second terminal is (2,3,6) after one Vieta mutation. The first comes from Q0 with the third ray chosen as a difference. Every mutation is a unimodular change of the marked two-ray basis, so the basins cannot cross: one form represents 1, the other has minimum 2 (complete the square, or inspect y=0 and |y|≥1).

Thus one retained bit (the descent basin) exactly repairs the local-to-global comparison for **every** positive triple on the 23-area equation, when the two bases can be identified up to determinant ±1. It is sharper than a pair-data counterexample: there is a full compatible triangle at every prime, no matter how many local views are used. It does not supply a general absolute shtuka. The new comparison is between two marked global chart classes in one local genus.
