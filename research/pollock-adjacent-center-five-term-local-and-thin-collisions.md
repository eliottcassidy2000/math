# Pollock's five-term chart with adjacent centers: local coverage and sparse collisions

Let T_j=j(j+1)(j+2)/6 for j≥0. Fix any integer A≥1 and B=A+1. Using the symmetric second difference,
```
T_(A−1−a)+T_(A−1+a)+T_(B−1−b)+T_(B−1+b)+T_c
 = K_A + A a²+B b²+T_c,
K_A=2T_(A−1)+2T_(B−1).
```
The five indices are nonnegative when 0≤a<A, 0≤b<B, and c≥0. I prove the chart (without these short bounds) is locally onto at every modulus. Moreover for every fixed δ>0, uniformly in moduli M≤A^(1−δ) and residue targets, there are asymptotically AB/M² *distinct positive five-term values in that residue class*, all in [K_A,3A³+O(A²)+O(M³)]. This is not coverage of all positive integers.

## Cover every residue with the same two centers

At p=2 and p=3, set a=b=0 and choose c on an inverse branch of T. For p=2, T_(2u+1)=(2u+1)(u+1)(2u+3)/3≡u+1 mod 2 with derivative 1 mod 2, so it is bijective on Z₂. For p=3, restrict c to any one class modulo three; writing c=r+3u and expanding ( (c+1)^3−(c+1) )/6 gives a polynomial integral at 3, affine with slope −1/2 modulo three. It is likewise bijective in u on Z₃.

At p≥5, if both A,B are units then A a²+B b² represents every finite-field value, since each square image has (p+1)/2 elements and two translates of that size intersect. Choose c to leave a *nonzero* difference from the target: T_0=0 and T_1=1 are distinct. At least one of a,b is nonzero and therefore has unit derivative, which supplies all higher digits.

If exactly one of A,B is a unit, use that coefficient's square image plus the image of T. For f(x)=x³−x, the image has exactly (2p+χ(−3))/3 values, where χ is the quadratic character. Here is a short count. Ordered collisions off the diagonal are the points of x²+xy+y²=1 minus its diagonal points. Completing the square, the conic is (2x+y)²+3y²=4 and has p−χ(−3) points: the character sum for a nonzero level of a nondegenerate binary quadratic form is −χ(−3), by counting solutions to a difference of two squares. The removed diagonal points are the critical points 3x²=1. Each critical point gives a distinct double-root value with another simple preimage, and there are no triple roots. If there are d critical points and j three-root values, then the off-diagonal count is 2d+6j, so p−χ(−3) =3d+6j. Subtracting d+2j repeated values from p gives the formula. Moreover every image value has a simple preimage. The square image plus this cubic image overshoots p and hence covers every residue. Lift using c at a simple preimage. The case both A,B nonunits is impossible.

For a general M the Chinese remainder theorem supplies a,b modulo M and c modulo 6M. T_(c+6M)≡T_c mod M by its integer numerator. One may fix 0≤c<6M. The argument supports arbitrary prime powers, in particular the p²,q,r factors in a p²qr modulus, without changing centers.

## Short positive representatives, with almost no crashes

Choose all a∈[0,A), b∈[0,B) in the selected progressions modulo M, keeping the selected c fixed. This gives (A/M+O(1))(B/M+O(1)) choices and all five indices are nonnegative. If two distinct pairs give the same value, then
```
a₁²−a₂² = B h,     b₂²−b₁² = A h
```
for a nonzero integer h, because gcd(A,B)=1. The two coordinate differences are divisible by M, so gcd(A,B)=1 again gives M|h. There are O(A/M) possible h. For each h, the first difference of squares affords at most twice τ(B|h|) ordered pairs by factoring the difference; the second similarly contributes twice τ(A|h|). The elementary divisor bound τ(n)≪_ε n^ε now gives O_ε((A/M) A^ε) colliding ordered pairs, absorbing a factor of four in ε. Relative to the number of choices this goes to zero uniformly for M≤A^(1−δ), by taking ε<δ. Subtract an upper bound for colliding pairs to get the stated count. The upper endpoint follows from A a²+B b²< A³+B³ and c<6M.

At p=5 the cubic and a square image with unit square coefficient are both {0,±1}. Their sum covers all classes, but ±2 force a unique pair of image values. At all p≥7 the same pigeonhole argument in the single-unit case provides at least two image pairs for every target. This is an exact finite change in local redundancy, not an explanation of all five-summand coverage. Neither treating local residues as independent integer representations nor averaging over centers gives an exact target. Compare the [marked simplex inverse branch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/simplex-uniform-prime-digit-branch.md), the [common-shift obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-shift-ternary-pollock-capacity.md), and the [3→5 marked register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md). Unlike a rigid common shift this chart has two independent physical square legs.
