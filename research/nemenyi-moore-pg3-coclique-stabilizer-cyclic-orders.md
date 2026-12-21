# The projective-space coclique stabilizer is cyclic of order 1, 5, 7, 19 or 25

Assume a degree-57 Moore graph and a maximum coclique attaining the [projective-three-space extreme](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md). In the projective labeling, the 400 coclique vertices are points of PG(3,7), and the 2,850 exterior vertices are its lines, named by their neighbors on the coclique. Incidence is actual point-to-line adjacency. Thus the stabilizer acts faithfully as a collineation group in PGL(4,7), not as a correlation group. The field is prime so there are no additional semilinear field automorphisms.

**Claim.** The stabilizer is cyclic and its order belongs to $\{1,5,7,19,25\}$. These are allowed orders only; no nontrivial stabilizer or even the extreme itself is asserted to occur.

## No order-three collineation survives

If a projective element has order three, a lift has cube $cI$. For noncube $c$, $x^3-c$ is irreducible over $\mathbb F_7$, and the dimension would be a multiple of three, not four. Otherwise rescale the lift to have cube $I$. The three roots of unity are distinct and lie in $\mathbb F_7$, so the nontrivial multiplicity patterns of its eigenspaces are $(3,1),(2,2),(2,1,1)$.

| Multiplicities | Fixed points | Fixed lines | Fixed vertices |
| --- | ---: | ---: | ---: |
| $(3,1)$ | 58 | 114 | 172 |
| $(2,2)$ | 16 | 66 | 82 |
| $(2,1,1)$ | 10 | 18 | 28 |

A fixed line is an invariant two-dimensional vector subspace. It is either contained in an eigenspace, or spanned by one point from each of two different eigenspaces. This gives the listed counts. In each case there are disjoint fixed incidence edges: inside the three-space for $(3,1)$, one edge in each of the two two-spaces for $(2,2)$, and one in the two-space and one on the line joining the two simple points for $(2,1,1)$.

In any diameter-two Moore graph, fixed vertices of an automorphism are closed under unique common neighbors. If the set has at least two vertices, it induces a connected graph of diameter at most two and girth at least five. Such a graph is either a star or regular: the common-neighbor identity $A^2+A=J+D-I$ implies that nonadjacent vertices have equal degree, and disconnectedness of the complement forces the graph to be a complete bipartite graph with a singleton part. The two disjoint incidence edges rule out a star here. A regular one has $1+k^2$ vertices. Neither 172 nor 28 has this form. For 82 the required degree is 9 and the nonprincipal eigenvalues are the two irrational roots of $x^2+x-8$, which occur equally often. This would give total trace $9-81/2\ne0$. Hence no order-three element survives.

## Collapse the odd-prime possibilities

By [the nonsplit involution exclusion](https://github.com/eliottcassidy2000/math/blob/9593e7869b8c0fd46c7b52ce0b6226f70371457f/research/lagrange-moore-pg3-no-involution-by-single-shore.md), two does not divide the stabilizer order. By [the regular-unipotent test](https://github.com/eliottcassidy2000/math/blob/1561e20a8ef37fc371a22f1777b67169c4549cc3/research/euler-moore-projective-three-space-seven-symmetry.md), its Sylow 7-subgroup has order at most seven. Together with the order-three exclusion and the order of PGL(4,7), its order divides $5^2\cdot7\cdot19$.

If 19 divides the order, the number of Sylow 19-subgroups divides 175 and is 1 modulo 19, hence is one (check $1,5,7,25,35,175$). Conjugation on this normal $C_{19}$ must be trivial because $\operatorname{Aut}(C_{19})$ has order 18, coprime to the stabilizer order. An element of order 19 has a linear order-19 representative, with irreducible $3+1$ decomposition because $\operatorname{ord}_{19}(7)=3$. Its projective centralizer has order $(7^3-1)(7-1)/(7-1)=342$, excluding both five and seven.

If 19 is absent but seven divides the order, the number of Sylow 7-subgroups divides 25 and is 1 modulo seven. Again it is one, and its automorphism group of order six forces it to be central. A regular size-four unipotent has linear centralizer the units of $\mathbb F_7[N]/(N^4)$, giving projective order $7^3$, which excludes five.

If only five divides the order, it is 5 or 25. A group of order 25 is abelian, and an order-five collineation has irreducible linear representative because $\operatorname{ord}_5(7)=4$. Its projective centralizer is the cyclic field torus of order $(7^4-1)/(7-1)=400$. Therefore the subgroup of order 25, if present, is cyclic. In all three centralizer calculations there are no extra projective centralizers: commuting projectively with an order-$p$ representative could only multiply it by a scalar of order dividing $p$, and $\mathbb F_7^\times$ has order six for $p=5,7,19$.

This combines the named incidence restriction with Sylow compatibility, not just a list of separate elements. In particular no two of the surviving odd primes can coexist in the same stabilizer.
