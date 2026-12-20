# Why the even cubic pencil hull cannot use its last slot

Let P=(x,y) be an affine algebraic point of degree D=[Q(x,y):Q] on a nonsingular Weierstrass cubic over Q, and let D be even and at least 8. **Any D/2 distinct rational linear pencil directions contain a primitive one**: at least one ax+by generates Q(x,y). This improves [the convex-boundary budget](https://github.com/eliottcassidy2000/abstract-structures/blob/1d55afdc1b43926cfa4d2aaaaf5cce660d9cd3c5/abstract-concepts/bsd-primitive-pencil-menu-convex-boundary.md) by one in these degrees, by ruling out equality. It does not touch the production of a supported point or the arithmetic sector comparison in the [BSD recognition step](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61452-L61490).

## Equality in the boundary budget forces a finite affine rotation

Put D=2m. Suppose all m pencils are nonprimitive. For each pencil every occupied fiber has the same size, its field-relative degree. The budget 2Σ(f−1)≤2m implies all these degrees are two. Under a generic common real-linear projection on the two complex coordinates, all 2m vertices must be sharp hull corners and the m bad directions exhaust the 2m edges. The projection preserves exactly the key equalities of pencil values. To see that a two-dimensional image is possible, choose a complex noncollinear triple (a line meets the cubic in at most three points); if their projected determinant vanished identically as a polynomial in the two real projection parameters, their complex determinant would vanish as well.

Label the vertices in projected hull order v_i, but work with the original complex coordinates. Write e_i=v_(i+1)−v_i. For the pencil whose exposed edge is e_i, equal values pair the two strictly monotone boundary chains by their rank from that edge. In particular the chords from v_(i−1) to v_(i+2), and from v_(i−2) to v_(i+3), are both parallel to e_i in the original complex plane: all three satisfy the same rational linear pencil equation. Adjacent edges are parallel to distinct rational directions and hence linearly independent over C.

The first chord gives e_(i−1)+e_(i+1)=c_i e_i and constant nonzero adjacent determinant δ=det(e_i,e_(i+1)). Subtract the first chord from the second. Using the recurrence in the resulting e_(i−2)+e_(i+2) shows (c_(i+1)−c_(i−1))δ=0. Thus the c_i are two-periodic. The linear map taking e_0,e_1 to e_2,e_3 takes every e_i to e_(i+2) by the recurrence, and has determinant one. The corresponding affine map S taking v_0 to v_2 therefore takes each v_i to v_(i+2). It has exact order m, because its m-th power fixes three noncollinear vertices and a smaller power cannot fix v_0. Averaging an affine orbit gives a fixed center for S.

## No such two orbits on the cubic when m≥4

When m is even, S^(m/2) is central inversion: its determinant is one and it is a nontrivial involution. In short Weierstrass coordinates centrally paired points are (a±u,b±v). Subtracting and adding their two cubic equations gives
```
2b v = (3a²+A)u + u³,
v² = 3a u² + a³+Aa+B−b².
```
If b=0 there are at most three u and at most two v per u. Otherwise eliminate v using the first equation; the second becomes a polynomial of degree six in u with nonzero leading term, with v fixed by u. In either case the paired intersection has at most six points. The reduction to short Weierstrass form is an invertible affine change in characteristic zero.

For odd m≥5, diagonalize S about its fixed center as (X,Y)↦(ζX,ζ⁻¹Y), ζ a primitive m-th root. There are two disjoint m-point orbits. Each has XY=s≠0, since an orbit on one axis would give at least five points on a line. On any such conic, a polynomial of total degree three restricts to a Laurent polynomial in X of degrees −3 through 3. It is not identically zero because the smooth irreducible cubic has no conic component. Thus at most six points can lie on one conic. This rules out m≥7 and also rules out two quintets sharing one conic.

For m=5 with distinct conics, write the transformed cubic F=Σa_ij X^iY^j. Vanishing on an orbit (uζ^j,vζ^(-j)) with uv=s gives, from modes 0, 1 and −1,
```
a00+a11 s = a10+a21 s = a01+a12 s = 0.
```
Two distinct s force those six coefficients to vanish. The remaining modes require a20 u²+a03 v³=0 and a02 v²+a30 u³=0. Each of these two coefficient pairs must be either both zero or both nonzero. If both pairs are nonzero, multiplication gives the unique value s=a20 a02/(a03 a30). If only one pair is nonzero, F is one of the singular binomials a20 X²+a03 Y³ or a02 Y²+a30 X³. If neither is nonzero, F is zero. All alternatives contradict the two distinct conics on a smooth cubic.

This eliminates the equality case for every even D≥8. The degree-four rectangle is not excluded; the degree-six configuration actually attains equality, as shown below. The connection with the [marked circle chord construction](https://github.com/eliottcassidy2000/math/blob/75d206af316a747cd2f8e5756d97489538f33347/research/gauss-circle-chord-wedge-chan-pak-switching.md) is the two consecutive chords: retaining ranks on each shore upgrades a boundary count to a forced affine symmetry.

## The degree-six exception is real

Take two distinct roots a,b of T³−4T+1, and let c be its third root. The polynomial is irreducible by the rational root test and its discriminant is 229, so the ordered pair (a,b) generates the S₃ splitting field of degree six. Since a+b+c=0 and ab+bc+ca=−4, a²+ab+b²=4. The point (x,y)=(a,b) lies on the nonsingular Weierstrass cubic

    y²+xy=x³−x²−4x+5.

Indeed the left side is 4−a² and the right side is too, using a³=4a−1. Completing the square gives (2y+x)²=4x³−3x²−16x+20, whose cubic discriminant is −33680. The three nonparallel rational pencil values x, y, x+y are a, b, −c; each has degree three and none is primitive. Thus three pencils can fail at D=6, whereas the new theorem excludes exactly this type of saturation at every even D≥8. The pairwise matching here is the S₃ coordinate-permutation hexagon; each pencil forgets the order of the other two roots.
