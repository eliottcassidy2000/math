# Platonic unfoldings and the Prym variety of the fifteen Petersen edges

The icosahedron admits a translation cover of degree $60$ over the triangular torus even though its flags are [outside the direct quotient table](TILING-CONVERSE-FIBERS.md). The two statements concern different maps. A common surface covers both the torus and the icosahedral sphere, branching over their vertices. The dodecahedron has the same rotational group but its native regular pentagons unfold over a genus-two surface. On the same fifteen Petersen edges this changes a free cyclic triple cover into one ramified at two points.

The Platonic unfoldings, their genera and their regular-cover structure are established results. The presentation below constructs their oriented flags simultaneously and computes the native pair of intermediate curves. It also gives an isogeny for every complex $A_5$-Galois cover, using the [six fivefold axes and the earlier permutation trade](../riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md). [Athreya, Aulicino and Hooper, *Platonic solids and high genus covers of lattice surfaces*](https://arxiv.org/abs/1811.04131) · [Aulicino, *A New Approach to the Automorphism Group of a Platonic Surface*](https://arxiv.org/abs/1811.07052) · [Gutiérrez-Romo, Lee and Sanchez, §2.4 and Table 1](https://ems.press/content/serial-article-files/51234)

## Oriented flags construct both covers

Use a Platonic sphere of type $(p,q)$ made of flat regular $p$-gons with $q$ incident at each vertex. The quotient by its rotation group $G$ has three marked values, the face center, edge midpoint and vertex. Temporarily puncture the last. The remaining orbifold group is $\Gamma_p=C_p*C_2=\langle R,S\mid R^p=S^2=1\rangle$. Face rotation and edge half-turn give a surjection $\phi:\Gamma_p\to G$. The order of $\phi(RS)$ is $q$.

Put $\ell=\operatorname{lcm}(p,2)$. Record the derivative of each move in a developed face by $\chi(R)=\ell/p,\ \chi(S)=\ell/2$ in $C_\ell$. These are the positive face rotation and the edge half-turn in units of $2\pi/\ell$. In all the rows below $\chi(RS)$ generates $C_\ell$. The surface $B$ corresponding to $\ker\chi$ has a single point over the puncture. Geometrically one unfolds a regular $p$-gon using translations in a common planar coordinate, with one square at $p=4$ and two opposed polygons at odd $p$. Opposite parallel sides are glued by translations. Thus $B$ is the two-triangle torus at $p=3$, the square torus at $p=4$, and the double pentagon at $p=5$. The cyclic orbifold cover has ramification indices $(p,2,\ell)$, giving $2-2g_B=1+\ell/p+\ell/2-\ell$.

Use the subgroup $J=\operatorname{im}(\phi,\chi)\subset G\times C_\ell$ for the simultaneous surface $X$. There is an explicit gluing: index oriented edge flags by $(g,j)\in J$ and move by right multiplication with $(\phi R,\ell/p)$ and $(\phi S,\ell/2)$. The first cycles bound $p$-gons and the second pairs their oriented edges. The vertex runs are cycles of the product. Each coordinate projection commutes with these moves, giving the two covering maps after filling in the vertex runs. The cover over the solid has cyclic deck group $\chi(\ker\phi)$. It kills precisely the rotational holonomy because $χ$ restricted to loops upstairs measures rotation in a developed face. Over $B$ the deck group is $K=\phi(\ker\chi)$, and the unique possible inertia generator is conjugate to $\phi((RS)^\ell)$ or its inverse. Its order is $e=q/\gcd(q,\ell)$. One has $2g_X-2=|K|(2g_B-2)+|K|(1-1/e)$.

| Solid | $(p,q)$ | Degree over solid | Base $B$ | Deck group over $B$ | Inertia order $e$ | $g_X$ |
|---|---|---:|---|---|---:|---:|
| Tetrahedron | $(3,3)$ | 2 | triangular torus | $V_4$ | 1 | 1 |
| Octahedron | $(3,4)$ | 3 | triangular torus | $A_4$ | 2 | 4 |
| Icosahedron | $(3,5)$ | 6 | triangular torus | $A_5$ | 5 | 25 |
| Cube | $(4,3)$ | 4 | square torus | $S_4$ | 3 | 9 |
| Dodecahedron | $(5,3)$ | 10 | double pentagon | $A_5$ | 3 | 81 |

For $p=3$, $\chi$ is the abelianization since $C_3\times C_2\cong C_6$. Thus $K=G'$ is successively $V_4,A_4,A_5$, of orders $4,12,60$. For the cube the only possible nontrivial common cyclic quotient of $S_4$ and $C_4$ is $C_2$. It cannot identify the two generator assignments: the edge half-turn transposes two body diagonals, while $\chi(S)=2$ reduces to zero. Hence $J=S_4\times C_4$. For the dodecahedron the same product argument uses perfectness of $A_5$. In each case the orders of $J$ and $G$ give the degree over the solid. Equivalently this degree is the order of $\chi((RS)^q)$, since all vertex meridians of the sphere are conjugate in the flag group and generate the sphere's holonomy. The checker gives generators as finite permutations.

The triangular torus loops have particularly small words. Write $s_i=R^i S R^{-i}$ for $i=0,1,2$. The kernel of the projection to $C_3$ is the free product on these three involutions, by reducing words. Its even subgroup, $\ker\chi$, is free on $a=s_1s_0$ and $b=s_2s_0$. The boundary commutator $aba^{-1}b^{-1}=(s_1s_0s_2)^2$ is conjugate to $(RS)^6$ or its inverse. Indeed $s_1s_0s_2$ is conjugate to $(R^{-1}S)^3$, and $R^{-1}S$ is a conjugate of $(RS)^{-1}$. This produces the stated inertia directly on torus generators.

## The same five, six and fifteen labels on polar surfaces

For either native $A_5$ cover $X\to B$ put $Y=X/V_4$, $Z=X/A_4$, and $U=X/D_5$, where $D_5$ has order ten. Take $V_4$ inside its normalizer $A_4$. The three permutation sets respectively consist of fifteen double transpositions (the Petersen edges), five omitted letters, and six Sylow-five subgroups (the fivefold axes). The map $Y\to Z$ forgets the pairing of the four remaining letters and is cyclic of degree three. In these tables $1^a e^b$ means $a$ fixed sheets and $b$ cycles of length $e$.

| Polyhedron | Inertia on 5 letters | On 6 axes | On 15 edges | $(g_Z,g_U,g_Y)$ | Ramification of $Y\to Z$ |
|---|---|---|---|---|---|
| Icosahedron | $5$ | $1\,5$ | $5^3$ | $(3,3,7)$ | none |
| Dodecahedron | $1^2 3$ | $3^2$ | $3^5$ | $(7,9,21)$ | index 3 at two points |

**PROVED.** Nonidentity rotations of order five or three fix no double transposition under conjugation, whose centralizer is $V_4$. A five-cycle fixes its own Sylow-five axis and no other, and an order-three element cannot fix an axis since $D_5$ has no such element. This gives the rows by counting the remaining orbits; the five-letter action is the usual one. For a degree-$N$ action with $c$ inertia cycles its covering genus is $1+N(g_B-1)+(N-c)/2$. Over the torus all covers have the same local index five, so the cyclic threefold map is everywhere unramified. Over the double pentagon there are exactly two fixed singleton letters. Above each the relative map has one point of index three. Above the third point of $Z$ over the vertex the relative map is unramified. Twisting the pairing orientation leaves the branching counts unchanged. The genus-seven surface occurs at different positions in the two towers. This equality alone does not identify the curves.

## The square of the six-axis Prym

**PROVED.** For **any** connected smooth complex projective $A_5$-Galois cover $X\to B$, with intermediate curves as above, the following isogeny holds over $\mathbb C$:
$$ \operatorname{Prym}(Y/Z)\ \sim\ \operatorname{Prym}(U/B)^2. $$
Here Prym means the identity component of the norm kernel; the assertion is about abelian varieties up to isogeny. It gives an abelian surface squared for the icosahedral four-dimensional Prym, and a seven-dimensional abelian variety squared for the dodecahedral fourteen-dimensional Prym.

For a finite $A_5$-set $S$, use $\mathbb Q[S]$ for its permutation representation. Directly on conjugacy classes the relevant fixed-point counts are
$$
\begin{array}{c|rrrr}
\operatorname{ord}(g)&1&2&3&5\\ \hline
\text{letters}&5&1&2&0\\
\text{axes}&6&2&0&1\\
\text{edges}&15&3&0&0 .
\end{array}
$$
The two order-five classes give identical entries. At order two an involution belongs to two of the six $D_5$'s by counting their $6\cdot5$ incidences with fifteen involutions. Exactly the three involutions in its own $V_4$ commute with it. Thus as rational representations,
$$ \mathbb Q[\mathrm{edges}]-\mathbb Q[\mathrm{letters}]
 =2\bigl(\mathbb Q[\mathrm{axes}]-\mathbf1\bigr)=2W. $$
The augmentation representation $W$ on the six axes is absolutely irreducible of dimension five. Indeed a generator of a fixed axis cycles all the other five axes. The action is doubly transitive, so the complex permutation character has squared norm two.

For a subgroup $H$, put $e_H=|H|^{-1}\sum_{h\in H}h$. On any irreducible representation its rank is the multiplicity in $\mathbb Q[G/H]$ after complexification. Therefore $e_{V_4}-e_{A_4}$ and $e_{D_5}-e_G$ are idempotents supported only in the rational matrix block $\operatorname{End}_{\mathbb Q}(W)$, with respective ranks two and one. Inside that block a rank-two idempotent is conjugate to the sum of two orthogonal rank-one idempotents, and each rank-one idempotent is conjugate to $e_{D_5}-e_G$. The action on $J(X)$ sends rational idempotents to abelian subvarieties up to isogeny: clear denominators and take image. Pullback and norm identify the image of $e_H$ with $J(X/H)$ up to isogeny. For nested subgroups their projector difference picks out the Prym. This proves the formula and specifies the six-axis variety providing both factors. It does not assert an isomorphism of polarized Pryms. [Carocca and Rodríguez, rational projectors and intermediate Pryms](https://arxiv.org/abs/math/0305328)

## Two incidence correspondences and their integral cost

Fix either of the two $A_5$-equivariant cyclic rotations $R$ of the three edges over each letter. Such a rotation is right multiplication by a generator of $N(V_4)/V_4$. Let $M$ be the $15\times6$ incidence matrix with $M_{e,a}=1$ when conjugation by the double transposition $e$ fixes the fivefold axis $a$. In each three-edge fiber the three incident axis pairs partition all six axes: each $V_4$ has no fixed axis, each of its involutions fixes two, and an axis normalizer $D_5$ cannot contain $V_4$. Two distinct axes share exactly one involution, by double transitivity and the fifteen rows of size two. Consequently
$$ M^{\mathsf T}M=4I+J,\qquad M^{\mathsf T}RM=2(J-I), $$
where $J$ is the six-by-six all-ones matrix. For the second identity the diagonal is zero, all off-diagonal entries are equal by double transitivity, and every row sums to ten.

**PROVED.** The correspondences $M,RM$ realize the Prym isogeny above with kernel killed by six. On unramified fibers these are literal pull-push correspondences associating a point on the six-axis cover with the five incident points on the fifteen-edge cover. Take the closures in $U\times Y$ to obtain correspondences on the compact curves. Constant all-ones matrices factor through norm to $B$ and pullback. Summing the three rows of $M$ above a letter gives one copy of every axis, so both maps send $P=\operatorname{Prym}(U/B)$ into $\operatorname{Prym}(Y/Z)$. Their transposes send this last Prym into $P$, since all column sums of the transpose are two. Composition of these finite correspondences agrees with matrix multiplication on a generic fiber, which determines the correspondence cycle. The two forward maps together have return composite on $P^2$ given by
$$
\begin{pmatrix}4&-2\\-2&4\end{pmatrix}.
$$
Multiplication by $\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$ yields $6I$. Thus the kernel is finite of exponent dividing six, and equality of dimensions in the preceding theorem makes the map onto the full Prym.

**PROVED.** On the integral *sheet* lattices the corresponding map has index $192$. Let $W_{\mathbb Z}=\{v\in\mathbb Z^6:\sum v_a=0\}$ and let $D_{\mathbb Z}\subset\mathbb Z^{15}$ consist of records summing to zero on each three-edge fiber. Map $(v,w)\mapsto Mv+RMw$ from $W_{\mathbb Z}^2$ to $D_{\mathbb Z}$. The first lattice $W_{\mathbb Z}$ has discriminant six. The second is five copies of the two-dimensional root lattice of discriminant three. The Gram determinant of the image is $12^5\cdot6^2$ by the two-by-two Gram matrix above. Dividing by $3^5$ and taking the square root gives $192$. **FINITE-EXACT.** In the bases obtained by subtracting the last axis, and dropping the last dependent edge in each triple, the integral matrix has rank four mod two and nine mod three. Together with $192=2^6\cdot3$ this gives Smith entries $1,1,1,1,2,2,2,2,2,6$. These are integral obstructions for edge records. The order of the kernel on a particular Jacobian depends on the curve.

## The two copies are the two physical line-graph eigenvalues

Let $L$ denote the adjacency matrix of the line graph of Petersen on the same fifteen edges, and $K$ the zero-one matrix for distinct omitted letters. Here $L,M,R$ are integral correspondences on the actual intermediate curves, by the same generic-fiber construction. The six columns of $M$ are perfect matchings of Petersen. Indeed the product of two distinct involutions in one dihedral axis normalizer has order five, whereas two edges sharing a duad have product of order three. The five distinct edges in an axis therefore cover the ten Petersen vertices exactly once. An unmatched edge meets exactly two edges of a perfect matching; a matched edge has no adjacent matching edge. This proves the rectangular identity $LM=2(J-M)$.

For two distinct bypasses with no common duad, superimpose their two colored pairings on the five letters. The resulting graph is an alternating path of four edges: its two endpoints are the omitted letters, and a separate even cycle would require a common duad or identical omitted letters. The product of the two involutions is thus a five-cycle. It generates the unique axis fixed by both. Pairings within one bypass have no common axis. Consequently $MM^{\mathsf T}=2I+K-L$. On the line graph, a closed two-step walk has four choices. Distinct edges with one common duad have exactly one common neighboring edge (the third at that Petersen vertex). Distinct edges with no common duad and different bypasses have exactly one common neighbor: across their alternating four-edge path only the first and last duads are disjoint and from opposite colors. Inside one bypass no opposite-color duads are disjoint, so there is no common neighbor. This gives the integer form of the illustrated [two-step response](petersen-fifteen.png),
$$ L^2=4I+K,\qquad MM^{\mathsf T}=L^2-L-2I. $$

**PROVED.** For a sum-zero axis record $w$, $Mw$ has physical eigenvalue $-2$ and $(R-R^2)Mw$ has physical eigenvalue $+2$. Both have zero sum on each bypass. Their mutual Gram is zero by $M^{\mathsf T}RM=M^{\mathsf T}R^2M$. For the second image put $v=(R-R^2)Mw$; then $M^{\mathsf T}v=0$ and $Kv=0$. The two displayed identities force $Lv=2v$. The Gram on the two respective copies is $4I$ and $12I$, so over $\mathbb Q$ these are the entire five-dimensional eigenspaces on the relative sheet lattice. Equivalently the absolute physical walk on fifteen edges recovers the two factors of the Prym up to isogeny: use the correspondences $M$ and $(R-R^2)M$ on the six-axis Prym. They differ from the previous isogeny by the invertible rational two-by-two change of coordinates $R-R^2=I+2R$ on relative records. The same integral two-step walk becomes zero on relative records after reduction modulo two.

**FINITE-EXACT.** From the repository root run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/holonomy_platonic_covers.py`. It generates all five connected oriented-flag state sets, determines both kernel sizes and local return orders, computes the six intermediate genera, verifies the representation identity on every element of $A_5$, and computes the integral incidence matrix modulo two and three.
