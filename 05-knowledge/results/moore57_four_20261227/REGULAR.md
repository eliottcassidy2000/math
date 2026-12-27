# The noncommutative four-branch cases

**PROVED conditional on a degree-57 Moore graph, with FINITE-EXACT exclusions.** Suppose the six matchings of four selected branches can be labeled as right multiplications in **any group of order 56**. They need not generate it. Every prescription on their 224 leaves extends to a $-8$ eigenfunction modulo 71, with $71^{1296}$ extensions.

In particular, in any **connected** four-branch cover obstructing interpolation, the internal closed transport group has order **strictly greater than 56**. Indeed, connectivity gives transitivity on a fiber. Equality of its order with the fiber size forces regularity. Identifying the other fibers via one branch then realizes the matchings as multiplications in the regular group. Left multiplications can be converted to right multiplications by inverting labels. This argument does not assume that any such permutation acts on the rest of the graph.

The [abelian case and the general tests](ABELIAN.md) provide the restriction criterion, the quadratic form $q$, and the three complementary pair histogram identities. We use those same tests here. In the one case of dimension eight, the fourth moments of the histograms give a much smaller search.

## Enumerating the groups and the charts

Here is a short derivation of the list used by [the group checker](regular_groups.cpp). The number of Sylow 7-subgroups is one or eight.

* In the first case the group is $C_7\rtimes B$ for a Sylow 2-subgroup $B$ of order eight. The action is by signs, since its image in $\operatorname{Aut}(C_7)$ has order dividing both 8 and 6. Take $B$ in order $C_8,C_4\times C_2,C_2^3,D_8,Q_8$, with $D_8$ of order eight. Indeed the abelian list follows from the cyclic factors. A nonabelian group of order eight has an element of order four, since exponent two implies commutativity. Its cyclic subgroup has index two, the outside generator acts by inversion, and its square is identity or the central involution. These give $D_8,Q_8$. All sign maps are included. For $C_8$ use the parity of its generator exponent. For $C_2^3$ use any binary linear form. For the other three write elements as $a^u b^v$ with $u$ mod 4 and $v$ mod 2, and take any linear form on the two parities. Trivial actions with abelian $B$ were covered in [the preceding proof](ABELIAN.md).
* In the second case the eight Sylow subgroups account for 48 nonidentity elements. Only seven nonidentity elements remain, so a Sylow 2-subgroup is unique. Conjugation by a generator of $C_7$ is nontrivial, else the Sylow 7-subgroup would be normal too. It cycles the seven nonidentity elements of the normal subgroup, which must therefore all be involutions. Thus this subgroup is $C_2^3$. Its cyclic action is the unique one up to basis and choice of generator. For instance a nonidentity order-seven linear map is irreducible since it cycles the nonzero vectors. It generates the field of eight elements and acts by a generator of its multiplicative group. The table uses multiplication by $t$ modulo $t^3+t+1$.

After normalizing the edges from branch 0, denote the right multipliers on $12,13,23$ by $x,y,z$. Enumerate all triples of nonidentity elements, requiring
$$
 x\ne y,\qquad y\ne z,\qquad xz\ne1,\qquad xz\ne y.
$$
Together these are exactly the nonidentity returns on the four triangles and three quadrilaterals. If $x,y,z$ generate a subgroup of order $m$, the cover has $56/m$ identical components.

To compare two charts, label the subgroup in order of first visit from its identity by breadth-first search using $x,y,z$ in that order. The resulting three successors of every vertex specify the entire normalized chart on a component. Equal strings therefore certify equivalence. Also identify branch relabelings, computing the new multipliers by products along the three directed triangles through the new branch 0. This reduction discards only transformations preserving the internal tests.

The checker finds 9,293 distinct strings before identifying branch permutations. For each representative it computes the nullity of $D-7I$ over $\mathbb F_{71}$ on one component. Here $D$ denotes the cubic internal adjacency.

| $m$ | Nullity 0 | Nullity 2 | Nullity 4 | Nullity 6 | Nullity 8 |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 0 | 0 | 0 | 0 |
| 7 | 2 | 0 | 0 | 0 | 0 |
| 8 | 14 | 0 | 0 | 0 | 0 |
| 14 | 21 | 0 | 0 | 0 | 0 |
| 28 | 126 | 0 | 3 | 0 | 0 |
| 56 | 465 | 1 | 11 | 2 | 1 |

Only 18 representatives need further testing. Two of the disconnected representatives have cyclic generated subgroups despite the nonabelian ambient group. We retain them to keep the enumeration uniform.

## Through component dimension six

[The small-kernel checker](regular_small.cpp) follows the [abelian search](ABELIAN.md#excluding-the-kernels) with one change of coordinates. Right multiplications defining the edges commute with **left** translations. From the recorded successor table recover the latter by $L_g(1)=g$ and $L_g(va)=L_g(v)a$ for $a\in\{x,y,z\}$. Normalize projective coefficient vectors under these left translations. For $m=28$ the program checks explicitly that some left translation induces minus the identity on the entire kernel before halving the relative scalar list.

For $m=56$ the quadratic and translation reductions leave zero candidates in dimension two, between 216 and 13,008 per representative in dimension four, and respectively 920,376 and 460,512 in dimension six. None obeys all three pair histogram identities. For each of the three disconnected representatives, 333,189,072 combinations pass the quadratic test. The fourth moment leaves respectively 183,212, 362,072 and 182,312. In each case 181,512 survive the sixth through twelfth even moments and none survive the exact histograms.

## The eight-dimensional kernel

There is a single remaining case. Its group elements are $(a,b)\in C_7\rtimes C_8$ with product
$$
 (a,b)(c,d)=(a+(-1)^b c,b+d).
$$
The shifts $x,y,z$ are $(0,1),(1,5),(2,1)$, encoded as $7,36,9$ by $a+7b$. Write $r=20$ modulo 71, of order seven. Split the unknown function into four parts of the form
$$
 f(i,a,b)=w^a F(i,b),\qquad w=r,r^{-1},r^3,r^{-3}.
$$
Here $i$ is a branch and $r^3=48$. The adjacency preserves each such space because right multiplication adds to $a$ a quantity depending only on $b$ and the shift. [The dimension-eight checker](regular_eight.cpp) solves the four 32-coordinate systems, obtaining two free coordinates each. It checks the lifted basis against the full adjacency. The distinct characters give independent spaces, and the earlier rank computation shows that these eight dimensions exhaust the kernel.

Call the four coordinate pairs $A,B,C,E$ in that order. Write each nonzero pair as a direction $(1,s)$ or $(0,1)$ multiplied by a nonzero scalar. Include a zero direction for an absent pair. The checker expands the quadratic and the three fourth-moment differences of (1) in [the pair test](ABELIAN.md#three-tests-on-arbitrary-matchings) by exact arithmetic. For the latter it sums fourth powers of linear forms over the two exterior pair lists with opposite signs. All 330 monomials of degree four in eight variables are tested, including their multinomial coefficients.

* The quadratic contains only bilinear terms of types $AB,CE$.
* The second fourth-moment difference, for $02\mid13$, is multilinear of type $ABCE$.
* The first and third differences together form a two-vector of the shape
$$
 U(A,E)+V(B,C),
$$
where each function is cubic in its first argument and linear in its second. The checker verifies that neither two-vector vanishes for any pair of nonzero directions.

These forms suffice for the following reduction. First remove directions failing the multilinear condition. In each of the other two tests, either both contributions must vanish or neither may vanish. The two nonzero vector contributions must also be proportional. There remain 288 one-part, 10,512 two-part, zero three-part and 10,368 four-part direction tuples.

Set the first active scalar to 1. Left translation by $(a,0)$ scales each part by $w^a$, so the second active scalar after renormalizing need only cover ten representatives modulo the order-seven subgroup. This finishes the scalar list in cases with at most two parts. With all four parts present write the scalars as $1,b,c,e$. The vector test becomes
$$
 e U + b^3 c V=0
$$
on the chosen directions. For each choice of $b$ and each of the 70 possible $c$, a nonzero coordinate of $U$ determines $e$. Test the quadratic condition with these scalars. Across all support sizes **206,208** choices reach the integer pair histogram test, and **zero** survive. This finishes the full regular case.

## Reproduction

Place the files beside [ABELIAN.md](ABELIAN.md). Run `python3 -B check_regular.py` using Python 3 and C++17 with assertions enabled and the GCC or Clang parity intrinsic. [Wrapper](check_regular.py) · [recorded output](check_regular.out). The wrapper constructs the intermediate tables in a temporary directory. The earlier abelian calculation has its own replay. The two proofs together concern all regular group labelings. General four-branch interpolation remains open.
