# Fruit, a signed Smith return, and the fourth tetrahedral coordinate

Read the three fractions as a sum. Put S=a+b+c, x=b+c, y=c+a, z=a+b. On the positive chamber, the three pair sums are the sides of a nondegenerate triangle with semiperimeter S and contact lengths a,b,c. Denote the actual score by F. Then

    F+3 = S(1/x+1/y+1/z),     x+y+z=2S.

For any target N, equivalently (x+y+z)(xy+yz+zx)=2(N+3)xyz. At N=4 this gives coefficient 14. In fruit coordinates the same condition is the inherited cubic with P=ab+bc+ca, Q=abc:

    S³−(N+2)SP+(N+3)Q=0.

These identities require nonzero pair sums. Positivity requires the separate triangle inequalities on x,y,z, or the original a,b,c>0. See the [original Bremner–MacLeod paper](https://publikacio.uni-eszterhazy.hu/2858/1/AMI_43_from29to41.pdf), [the corrigendum](https://publikacio.uni-eszterhazy.hu/8862/1/Corrigendum_%20An%20unusual%20cubic%20representation%20problem.pdf), and the repo's [literal digit audit](../creation_numbers_20260925.md), [rank-one and positivity audit](../collatz_mod6_20260921_fruit_rank_positive_multiples.md), [cubic quotient/three-isogeny](../session97_overnight_arithmetic_carriers_20261029/fractions/README.md), and [inverse height and phase work](../chanpak_prime_parity_inverse_20261122/FRUIT-INVERSE.md). The new replay computes 9G from G=(−4,28), reconstructs the primitive positive fruit triple, and verifies the signed return below. No new least-height or rank claim for the fruit curve.

## 1. Three positive arms; a fourth coordinate governs return

For N≠−3 set w=−(x+y+z)/(2(N+3)). The C4 cycle with four edge conductances x,y,z,w has a cofactor of its weighted Laplacian

    τ = xyz + xyw + xzw + yzw.

By the matrix-tree identity, each term deletes one of the four edges. Equivalently it is the symmetric degree-three cubic with one term for each coordinate face of a projective tetrahedron. This is the Cayley four-node cubic; the four coordinate vertices are its ordinary double points. For example the local quadratic term at [1:0:0:0] is yz+yw+zw, of full rank. No other singular point exists in characteristic zero: with no zero coordinate differentiate the reciprocal equation at a zero of τ; with one zero coordinate τ is nonzero; with two zero coordinates a derivative at one is nonzero.

The fruit curve is exactly the plane section x+y+z+2(N+3)w=0, with the triangle and nonzero guards. The three visible edge conductances form a positive series chain, and the *hidden* fourth conductance is a signed return connecting its endpoints. Schur elimination gives the precise return

    g = (1/x+1/y+1/z)^(-1) + w
      = S/(F+3) − S/(N+3).

For a positive fruit triple and N>−3, sign(g)=sign(N−F). The series-chain interior block has positive definite Dirichlet form. With one vertex grounded, the signed quadratic form has no negative direction for F≤N, has a one-dimensional nullspace at F=N, and has exactly one negative direction for F>N. This follows by Schur congruence to the positive interior block plus the scalar g. Thus the target 4 is a literal cancellation threshold, not a numerical comparison of edge magnitudes. Reversing the sign of w without changing its magnitude prevents the cancellation. This uses a signed mathematical conductance, not a passive unit-resistor tile.

In the old [tetrahedral marked-edge model](../micro_macro_descent_atlas_20261205/FOUR-VERTEX-BOUNDARY-QUATERNION-ATLAS.md), three perfect matchings are read from four vertices, acted on by S4 with Klein-four kernel. Marking vertex 0 identifies each matching with the one fruit paired to 0. Here the four coordinates label a cubic with four deleted-edge terms, so one must not identify those four terms with the three matchings. The fixed label selects an interface in both constructions. A second literal simplex view uses positive barycentric coordinates [a:b:c:S]: the fourth reports exactly half of total weight, so the three positive degrees of freedom before scaling lie on the midpoint triangle of the three edges incident to that vertex. This simplex section and the signed Cayley plane are two charts, not the same choice of positive tetrahedral coordinates.

## 2. The Pythagorean section is empty over Q for every integer score

Let Δ,r,R be area, inradius and circumradius of the triangle of sides x,y,z. Heron and the side-product formula give Δ²=Sabc, Δ=rS, and xyz=4RrS. Thus the score condition is precisely

    S² + r² = 4(N+2)Rr.

For example, xyz=SP−Q, Q=Sr², so the cubic reads S³−(N+2)xyz+Q=0. For a right triangle with rational sides, S=2R+r and R,r are rational. With T=R/r, rightness forces

    2T²−2(N+1)T+1=0.

A positive fruit triple has F≥3/2 by Cauchy–Schwarz. Hence integer target N≥2. Its quadratic discriminant divided by four is (N+1)²−2, strictly between consecutive integer squares, so it is not a rational square either. **No positive integer fruit score occurs on any rational right triangle**, not just the 3–4–5 or Berggren ray. Directly in slacks, if a+b is the hypotenuse then Pythagoras says ab=cS: the third slack c is exactly the inradius, and substituting gives the same quadratic. The 3–4–5 control has slacks 3,2,1 and score 3/3+2/4+1/5=17/10, not an integer.

At N=4 the real solution chamber exists, including real right shapes with T=(5+sqrt(23))/2; the rational right slice is what fails. Positive rational score-4 fruit does exist away from rightness, for instance the reproduced 9G. The old ratio bounds already show the rational positive score-4 shape cannot have equal slacks; more generally the positive isosceles integer-score case is only (a,b,c) proportional to (1,1,3) and N=2. For a=b, t=c/a obeys t²+(1−2N)t+4−2N=0; the discriminant is (2N+1)²−16, nonsquare for N=3 and between consecutive integer squares for every N≥4. At N=2 take the sole positive root t=3. For related uses of a marked parent and right-triangle closure see the [Berggren–Platonic packet](../platonic_fermat_berggren_overlap_20261206/README.md) and the [split-quaternion Pythagorean slice](../micro_macro_descent_atlas_20261205/PETERSEN-QUATERNIONS-AND-THE-INCOMING-PORT.md). This is a new slice comparison, not an alternative description of all Berggren moves.

## 3. Squaring the three visible ports breaks the integral score

**Primal squares.** If all three fruits are positive rational squares, scale to squares of relatively prime integer roots. Reduce the cubic at 3. If exactly one fruit is a unit, it cannot vanish. If exactly two are units, it requires N≡2 mod 3; if all three are units, it requires N≡0 mod 3. Therefore N≡1 mod 3, in particular 4, is impossible with all three fruits square.

**Complementary squares.** If the three pair sums x,y,z are positive rational squares, *no integer score is possible*. Let α and β be minimum and maximum 2-adic valuations of x,y,z. If α<β the gap is at least two. In each sum, x+y+z or 1/x+1/y+1/z, its valuation is the extreme valuation (α or −β), plus one exactly if that extreme occurs twice: after scaling, dominant unit squares are 1 mod 4 while the other terms have valuation at least two higher. The two extremes cannot both occur twice among three entries. Thus the valuation of their product is at most α−β+1<0. If α=β, rescale all three by 2^(−α); both sums are 3 mod 8, so the product is 1 mod 8. In neither case is it the even integer 2(N+3). This proof uses only the modular information erased by treating a plate of square areas as three arbitrary edge conductances.

There is a second explanation specific to N=4 at seven. Normalize the three rational-square sides by common square scale so their corresponding integer roots are primitive. If their 7-adic valuations are unequal, the extreme valuations dominate the two sums: no pair of leading square units cancels (−1 is nonsquare mod 7). Their product then has negative valuation, unlike 14. For three unit square residues, vanishing of either x+y+z or xy+yz+zx mod 7 forces the three residues to be 1,2,4 in some order, giving both vanish. This follows by testing a repeated residue up to scale: 2+t and 1+2t are both nonzero for t in {1,2,4}; the all-distinct case gives 7 and 14. The product has valuation at least two, again unlike 14. The two components of the plane reduction mod 7 meet in the square-residue branch instead of leaving an ordinary smooth crossing to lift. More generally v7(N+3)=1 is forbidden in this complementary-square model. No connection to the distinct tournament obstruction at 7 or 21 is asserted.

These restrictions apply to exact embeddings of **one line** as fruit values or as complementary sides. They do not imply that a magic square cannot exist, since magic does not force an integer fruit score on any of its lines.

## 4. What \`{f,+,*,g}\` can mean, without confusing it with three binary laws

Here are explicit choices, not an assertion about an unlocated earlier definition. With f=log and g=exp, the four maps form a composition square: log(xy)=log x+log y, and g(f(x)+f(y))=xy. Exponentiation uses a **marked scalar port** t, namely g(t f(x))=x^t. It is asymmetric in its two inputs; the prior [operation parent graph](../septic_double_prime_seams_20261203/OPERATIONS.md) keeps those two roles separate and shows why 2^3 and 3^2 do not define one undirected event. Related [transported operations and carry information](../difference_family_operations_20261004.md) emphasize that a quotient need not inherit native multiplication.

For the Pythagorean read use f(t)=t² and g(t)=sqrt(t) on nonnegative lengths. Then c=g(f(a)+f(b)) is the orthogonal closure. The same type of composition diagram does **not** identify the norm with scalar multiplication. Both examples sit in the family f_p(t)=t^p, g_p(u)=u^(1/p) with *equal-weight power mean* g_p((f_p(x)+f_p(y))/2): p=1 is arithmetic, p=2 quadratic, limit p→0 gives geometric. The factor 1/2 is necessary for this limit. The corresponding distinction in the earlier [Petersen 3–4–5 chart](../petersen_frieze_345_20261206/README.md) is between the two reduced carriers and the hypotenuse read on the intact carrier; the four-point geometry must retain what is being read, not just the three output numerals.
