# Two edge relations on one norm-circle Nim shell

Let $q=2^m$, $L=\mathbb F_{q^2}$ and $U=\{a\in L:a^{q+1}=1\}$. On the additive group of $L$, join two positions when their XOR belongs to $U$. Consider only the induced graph on positions at distance exactly two from zero. A shell vertex has a unique unordered pair of unit labels. For **every** $m$ its edges have the following partition.

| Source | Vertex labels | Shell-edge predicate | When it occurs |
|---|---|---|---|
| $K_5$ on five distinct unit labels of XOR zero | Its ten unordered edges | The two edges are **disjoint**; the move is the fifth unit | One induced Petersen piece for every five-label block |
| $K_{3,3}$ on the nonzero points of two distinct $\mathbb F_4$ directions | Its nine bipartite edges | The two edges **share an endpoint**; the move is the sum of their other endpoints | One induced rook graph for every pair of directions when $m$ is odd |

**PROVED.** If $s=a+b\ne0$ with $a,b\in U$, then $ab=s/s^q$ determines the pair from its sum. A triple of distinct units sums to zero exactly when it is a scalar multiple of $\{1,\omega,\omega^2\}$ with $\omega^2+\omega+1=0$. Indeed a unit $u$ with $1+u$ also a unit satisfies $(1+u)(1+u^{-1})=1$, hence the quadratic. Such a root belongs to $U$ precisely for odd $m$. For even $m$ there are no triples and the earlier Petersen partition applies. [Square binary levels and counts](PETERSEN-CIRCLES.md)

For odd $m$, the units split into $r=(q+1)/3$ directions, each the three nonzero points of an $\mathbb F_4$ line. Shell vertices are exactly sums of two units from distinct directions. Fixing the pair of directions gives a grid of nine vertices. Two labels with a common endpoint give an edge exactly when the remaining two points belong to the same direction. Conversely, if the pairs have disjoint support and their sum is a unit $u$, the two pairs and $u$ are five distinct points. Otherwise three of their four labels would belong to one direction, impossible since each input pair crosses directions. A five-block meets each direction at most once: summing two labels on one direction would give a unit, producing a forbidden four-point relation by uniqueness of pair sums (or a vanishing pair of distinct labels). Disjoint pairs in a grid consequently have no edge. Each grid is an induced line graph of $K_{3,3}$. Each five-block gives the induced disjoint-edge graph of $K_5$ on ten vertices in ten different grids, and its missing fifth label is determined by the edge. This proves exhaustiveness and uniqueness. At even $m$ the only surviving predicate is disjointness. Most odd levels lie outside the usual finite Nim field tower; the Nim operation used throughout is binary XOR.

**PROVED.** Contract each odd-level grid and discard its internal edges. The quotient vertices are the two-element subsets of the set of $r$ directions. Five directions give a Petersen piece exactly when their representative columns over $\mathbb F_4$ have a linear dependence. Any four directions are independent because every nonzero scalar multiple of a unit still lies on the circle, and all distinct-direction relations of lengths at most four have been excluded. Thus a dependence on five directions is unique up to a common nonzero scalar. Its three lifts give three disjoint Petersen pieces on the original shell. Each of the fifteen edges of the quotient piece has exactly three edges above it.

Here is why distinct projective pieces cannot contribute the same quotient edge. The span of five dependent directions has dimension four and contains precisely these five circle directions. Six such directions in dimension four would give a two-dimensional space of relations on six columns. In a two-row generator matrix of that relation space, the six columns would have to be nonzero and projectively distinct: a zero column or a proportional pair gives a nonzero relation vanishing on at least two coordinates. There are only five points of the projective line over $\mathbb F_4$. This also identifies the induced graph on the entire span: after scaling its five representatives, their only relation is $(1,1,1,1,1)$. The $4^4$ vertices carry the five-coordinate Hamming graph modulo the one-dimensional repetition code. Coordinate changes are single legal moves. The standard relation between linear Cayley graphs and Hamming quotients provides a broader setting. [Godsil, §16.9](https://www.math.uwaterloo.ca/~cgodsil/quagmire/QuantumWalks/pdfs/GrfSpc3.pdf#page=315)

**CITED + PROVED consequence.** Both predicates occur at every odd $m\ge5$. The weight-five entry in Schoof and van der Vlugt's Table 6.2 has the form $(q+1)/120$ times $q^2-6q+11+(-1)^m(6q-10)-qt_7$, with $|t_7|\le2$. The factor in parentheses is at least $q^2-14q+21>0$ for $q\ge16$. The rook edges number exactly $18\binom r2=(q+1)(q-2)$ while the Petersen edges number $15B_5\sim q^3/8$. Hence the fraction of rook edges is asymptotic to $8/q$ on the odd levels. They persist even when they become a vanishing fraction of legal moves. [Schoof–van der Vlugt, Table 6.2 and Proposition 6.1](https://reneschoof.github.io/vdvhecke.pdf#page=23)

**FINITE-EXACT.** The following enumeration considers every vertex and every legal label in each indicated shell. The level $q=8$ has three directions forming a basis of $\mathbb F_4^3$, so its entire ambient graph is $H(3,4)$. At $q=32$ both edge predicates occur. Its 55 grids account for 990 edges and its 165 Petersen pieces for 2,475 edges.

| $q$ | Shell vertices | Induced rook grids | Binary Petersen pieces | Projective Petersen pieces |
|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 | 0 |
| 8 | 27 | 3 | 0 | 0 |
| 32 | 495 | 55 | 165 | 55 |
| 128 | 8,127 | 903 | 16,254 | 5,418 |

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/kuratowski_shells.py` from the repository root. This construction explains which edge predicate each Kuratowski graph contributes. The passage from polygonal to simplex number sequences uses a different map. [Shape and dimension axes](../prime_cycle_surfaces_20261207/DIMENSIONS.md)

## A missing grid adjacency is an arithmetic progression with its center deleted

**PROVED using a FINITE-EXACT seed.** At the first mixed level $q=32$, choose a generator of the 33-circle and label its eleven quaternary directions by exponents modulo 11. Two disjoint grid labels are adjacent in the contracted graph exactly when their four directions **do not** form a five-term arithmetic progression with its center deleted. More precisely all five-circuits and all four-sets outside any five-circuit are respectively
$$
    \{c,c\pm d,c\pm4d\},\qquad \{c\pm d,c\pm2d\},
      \qquad c\in\mathbb F_{11},\ d\in\mathbb F_{11}^\times/\{\pm1\}.
$$
The same parameters index the grids via $\{c-d,c+d\}$. Thus the two 55s in the table have an explicit rotation- and Frobenius-equivariant bijection.

Multiplying units translates the cyclic addresses and Frobenius doubles them. Since 2 has multiplicative order ten modulo 11, these operations induce the entire affine group. In the field replay one circuit has directions $\{0,1,2,3,7\}$, an affine copy of $\{0,\pm1,\pm4\}$. The latter set has only the two scalar stabilizers $\pm1$: its center is recovered from the sum of its elements, and multiplication by $\pm4$ does not stabilize it. It therefore has 55 affine copies, exhausting the 55 circuits. Their four-subsets are distinct across circuits by the span argument above, so $\binom{11}{4}-5\cdot55=55$ four-sets remain. One, $\{0,1,3,4\}$, avoids all five-circuits in the replay and is an affine image of $\{\pm1,\pm2\}$. The latter has the same stabilizer count, giving every missing four-set. Equivalently the contracted shell is $KG(11,2)$ with a six-regular graph deleted: each missing four-set removes its three disjoint matchings, and affine symmetry makes the 165 removed edges regular on 55 vertices. Each of the 825 retained edges lifts to three legal Nim moves between physical grids.
