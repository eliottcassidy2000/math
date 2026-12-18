# Two equal Witt conic marks give a six-generator scroll pullback

The [three-point equal-tag algebra](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69e24b5f25a7108b869e41b6154e8d1701869ef0/sources/witt-conic-equal-tag-diagonal-eight-generators.md) needs eight generators, including a cubic. If exactly **two** marked points are retained and assigned a common tag, the resulting algebra has six minimal generators, three defining relations, and no cubic generator. This is a comparison inside the generated weight-115 conic model, not a replacement of the original three-sector problem by two sectors.

Choose rational homogeneous coordinates X,Y,Z sending the two retained points to (1:0:0),(0:0:1), so the conic is XZ−Y²=0. This is possible since a smooth split conic with a rational point is the degree-two parametrized line, and the two given points are rational and distinct. The two tangent valuations on X^a Y^b Z^c are b+2c and b+2a. A monomial times a formal tag T^n therefore belongs to the equal-tag algebra exactly when
```
0≤n≤b+2 min(a,c).
```
Both filters are monomial in the same coordinates, so no cancellation between ordinary monomials alters either test. In particular the usual three-point parity hole has no analogue for the two equal named marks.

## Generators and all relations

Take X,Y,Z with tag zero, plus
```
W=YT,    U=XZT,    V=XZT².
```
Each Y supplies up to one tag, and each XZ pair up to two. This proves generation from the membership inequality. The three unmarked lines and W are indispensable in degree one. U and V have distinct bidegrees (2,1),(2,2); products of linear generators in those components are divisible by Y, so neither U nor V is generated below degree two.

All relations are the 2-by-2 minors of
```
[ XZ   U   Y ]
[ U    V   W ].
```
In particular the algebra is obtained from the elementary scroll presentation with independent S in place of XZ by the base change S↦XZ. To prove completeness directly, use
```
U²→XZ V,   YU→XZ W,   YV→UW.
```
These terminate, for example by weights wt(U)=3, wt(Y)=4, wt(V)=2, wt(W)=1, wt(X)=wt(Z)=0. An irreducible word either has Y and no U,V, or has no Y and at most one U. For fixed original monomial X^aY^bZ^c and tag n, if n≤b the normal word has no U,V and it allocates n to W. If n>b it uses W^b, one U when n−b is odd, and V^floor((n−b)/2). Remaining X and Z factors are fixed by a and c. Thus independent normal words map to distinct monomials in X,Y,Z,T, proving exactly the asserted kernel. In particular the three minors are enough even on the loci X=0 or Z=0; no localization is used.

The Hilbert series, with z marking plane degree and t marking the common tag, is
```
(1+z)/((1−z)(1−t)) *
  [1/((1−z)(1−z²)) − t/((1−zt)(1−z²t²))].
```
Write a,c as their minimum plus a one-sided imbalance; the latter gives the prefactor (1+z)/(1−z), and the finite geometric sum in the tag gives the bracket. Equivalently the ring is a normal affine semigroup ring, since the monomial criterion is exactly a system of integral linear inequalities in a full exponent lattice.

The contrast with [the independently marked algebra](https://github.com/eliottcassidy2000/math/blob/0d28f63a6622ebc9249d7dd17e7b622dd3636d78/research/witt-conic-marked-algebra-sharp-nineteen-generators.md) and the [three-arm support normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/29c372a2a7c0caa40094f45ab903ca5d586dfc02/abstract-concepts/witt-conic-cap-normalization-conductor-and-three-arms.md) is geometric. Two points let one use both opposite tangent axes in a single monomial chart. Keeping the third point destroys that chart, so the three-chord cubic cannot be recovered by the two-mark scroll switches. The [named-chart budget ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/8e1a82b98604250bdcf703828c3d5e961033e58f/concepts/coherence-vs-cost/witt-conic-asymmetric-chart-budget-pareto-frontier.md) concerns the simultaneous three-mark budget and is not implied by this two-mark simplification.
