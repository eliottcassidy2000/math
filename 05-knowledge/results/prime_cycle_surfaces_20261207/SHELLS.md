# The Euler characteristic in a rooted figurate polynomial

The repo constructs the five Platonic number sequences by choosing a vertex, triangulating the opposite faces, and coning them to that vertex. The same counting rule works on a surface of positive genus. It gives a way to measure, directly from figurate numbers, what changed when the prime cycle at level 5 was replaced by the prime cycle at level 17. [Platonic barycentric construction](../pollock_platonic_barycentric_space_20261204/README.md) · [Prime-cycle surfaces](PRIME-LINKS.md)

## A formula in every dimension

**PROVED.** Let $M$ be a finite, connected, closed combinatorially triangulated $d$-manifold, $d\ge1$, and mark a vertex $v$. Let $K$ be its antistar, the subcomplex of simplices avoiding $v$. Form the abstract cone $v*K$ and assign nonnegative integer coordinates to its vertices, allowing a support precisely when it spans a face. Let $P(n)$ count such assignments of total weight $n-1$, for $n\ge1$. Write $f_{j-1}(K)$ for the number of faces on $j$ vertices, with $f_{-1}=1$. Then

$$
P(n)=\sum_{j=0}^{d+1} f_{j-1}(K)\binom{n-1}{j},
\qquad P(0)=\chi(S^d)-\chi(M).
$$

Here $P(0)$ denotes polynomial extrapolation. Its physical height would be negative. To prove the count, specify the positive coordinates away from $v$. For a fixed $j$-element support the number of choices of these positive coordinates and the remaining nonnegative apex coordinate is $\binom{n-1}{j}$. At zero the binomial coefficients become $(-1)^j$, giving $1-\chi(K)$. The closed star of $v$ is a ball and its intersection with $K$ is a $(d-1)$-sphere. Inclusion–exclusion gives $\chi(M)=\chi(K)+(-1)^d$. This proves the formula for any choice of triangulation and root.

The full polynomial recovers the entire face vector of $K$ through its binomial coefficients. To recover topology beyond its Euler characteristic one can retain the boundary maps between the faces. In fact the local homology of the constructed cone at its apex is

$$
H_i(v*K,(v*K)\setminus\{v\};\mathbb Z)
\cong\widetilde H_{i-1}(K;\mathbb Z).
$$

The punctured cone retracts to $K$, and the cone contracts. Its alternating local Betti sum is exactly $P(0)$. For $1\le j\le d-2$, excising the open vertex star leaves $H_j(K)\cong H_j(M)$, by the relative homology of a ball modulo its boundary. This supplies a specific observable in a degree where an alternating sum can cancel.

## The correction for a surface

**PROVED.** Let $V$ be the number of surface vertices, $c$ the number of triangles avoiding $v$, and $\chi=\chi(M)$. Then

$$
\boxed{P(n)=n+(V-2)\binom n2+c\binom n3+(2-\chi)\binom{n-1}{2}.}
$$

Indeed $K$ has $V-1$ vertices and $c$ triangles. The identity $\chi(K)=\chi-1$ gives $V+c-\chi$ edges. Substituting these three counts in the general formula and using Pascal's identity gives the result. For an orientable surface of genus $g$ the last coefficient is $2g$. For a sphere all choices of pull triangulation yield zero in that coefficient. For regular polyhedra, pulling each polygonal face from a common order beginning with $v$ gives $c=(F-q)(p-2)$, where the faces are $p$-gons and $q$ faces meet at each vertex. Each nonincident face supplies $p-2$ triangles and every triangle in an incident face contains $v$.

| Surface or solid boundary | $V$ | $c$ | $P(0)$ | $P(3)$ |
|---|---:|---:|---:|---:|
| Tetrahedron | 4 | 1 | 0 | 10 |
| Cube | 8 | 6 | 0 | 27 |
| Octahedron | 6 | 4 | 0 | 19 |
| Icosahedron | 12 | 15 | 0 | 48 |
| Dodecahedron | 20 | 27 | 0 | 84 |
| Level-5 quotient on the projective plane | 6 | 5 | 1 | 21 |
| Level-17 Farey surface | 144 | 799 | 266 | 1494 |

For level 17 there are 816 faces, with 17 through the root, giving $c=799$. The projective plane has ten triangles with five through the root. Either defect can be read from four physical heights by the identity $P(0)=4P(1)-6P(2)+4P(3)-P(4)$. In particular, two surfaces with six vertices, the octahedral sphere and the hemi-icosahedral projective plane, give different answers already at physical height three.

**An additive consequence.** For a multiset of positive indices $n_i$, the surface term contributes $(2-\chi)\sum_i\binom{n_i-1}{2}$. Writing $b_j=\sum_i\binom{n_i}{j}$ and $k$ for the number of summands, this contribution is $(2-\chi)(b_2-b_1+k)$. Thus the three positive-degree moments used for the five Platonic heights need a fourth coordinate, the piece count, to compare arbitrary surface heights. The dependence is genuine on positive tuples of variable size. Four copies of 1 and four of 3 have the same $b_1,b_2,b_3$ as six copies of 2 and one of 4, by the fourth finite difference. Their piece counts are eight and seven. All five Platonic totals agree across this edit, whereas the totals on level 17 differ by exactly 266. Equality of the three moments still suffices at a *fixed* budget of positive rows.

**A three-row measurement from the incoming mainline.** For every $t\ge1$ replace

$$
(2t,3t+6,5t+5)\quad\longrightarrow\quad(2t+5,3t+1,5t+6).
$$

The incoming three-row identity proves that the changes of the sums of first, second and third powers are each one. Thus for *every* polynomial $f$ of degree at most three the gain is $f(1)-f(0)$. Here $P(1)=1$. The gain for the rooted triangulated surface is exactly $\chi(M)-1$. In particular it is $+1$ simultaneously for the five Platonic sequences, zero on the hemi-icosahedron, and $-265$ on the level-17 surface, for every positive $t$. This gives the Euler characteristic from two actual triples of positive figurate heights. It supplies adjacent sums along these rails on the sphere. Representing an arbitrary prescribed height with a bounded number of summands is a separate condition. [Incoming three-row theorem](../hex_harmonic_universal_pollock_seam_20261207/README.md)

**Boundary in higher dimension.** The five simplex degrees determine a closed seven-dimensional singularity link with $H_3\cong\mathbb Z^{162}\oplus(\mathbb Z/2)^8$. Every closed orientable seven-manifold has Euler characteristic zero, so its rooted polynomial has $P(0)=0$, exactly as for the seven-sphere. The cone's local $H_4$ at the apex recovers the entire displayed group. This is an explicit instance where even the curvature test which recovers the surface genus loses the information needed to recognize a homotopy sphere. [Integral calculation](HOMOLOGY.md)
