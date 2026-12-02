# Euclidean dimension of a cyclic binary incidence matrix

Take an odd prime $p$, two disjoint copies $x_i,y_i$ of $\mathbb Z/p$, and a nonempty proper set of offsets $D$. Prescribe unit distance between $x_i,y_j$ exactly when $j-i\in D$. A realization is injective, has no further unit distances (including on either shore), and a Euclidean isometry simultaneously shifts both labels by one. This retains the zero entries of the matrix. For a circulant tournament $D$ contains exactly one of $a,-a$ for each nonzero pair. The two shores remember which endpoint was the tail.

**PROVED.** The least real dimension of such a realization is
$$
                         2\left\lceil |D|/2\right\rceil .
$$
Thus every prime-order circulant tournament incidence with the cyclic symmetry and exact unit relation has the same dimension at a given order, regardless of its orientation. This is $2\lceil(p-1)/4\rceil$. It holds for general binary circulants with arbitrary diagonal entry under the stated nonempty, proper hypothesis.

A related circulant minimum-rank theorem uses Fourier polynomials to obtain symmetric orthogonal representations. The two independently positioned shores here allow signed cross coefficients, while an exact unit-distance realization also has to exclude unintended contacts within each shore. [Deaett and Meyer, *The minimum rank problem for circulants*](https://arxiv.org/abs/1511.07920)

**Lower bound.** Restrict the isometry to the affine span of the marked points. Its $p$th power fixes that span pointwise. Center at the average of all points. The resulting orthogonal map $U$ decomposes into fixed directions and rotation planes with frequencies in $1,\ldots,(p-1)/2$. Let $m$ be the number of distinct nonzero frequencies. The sequence
$$
        b(t)=\|x_0-U^t y_0\|^2-1
$$
has Fourier support contained in zero and at most $m$ conjugate pairs. It is nonzero as a sequence, and has exactly $|D|$ zero entries. Prime-order Fourier uncertainty gives $p-|D|+(2m+1)\ge p+1$. Since $2m$ is even and costs at least $2m$ real dimensions, the lower bound follows. [Tao, *An uncertainty principle for cyclic groups of prime order*](https://arxiv.org/abs/math/0308286)

**Construction.** Write $m=\lceil |D|/2\rceil$. On the angle circle mark $2\pi d/p$ for $d\in D$. If needed add a single angle outside the $p$-grid to bring the number of marks to $2m$. Form
$$
                      f(t)=\prod_{a\text{ marked}}\sin((t-a)/2).
$$
It is a real trigonometric polynomial of degree $m$, because the number of factors is even. On the grid it vanishes precisely at the prescribed offsets. Write $f=c_0+\sum_{r=1}^m(a_r\cos rt+b_r\sin rt)$. On the $r$th of $m$ orthogonal planes, let $U$ rotate by $2\pi r/p$, and give $x_0$ component $(1,0)$ and $y_0$ component $(a_r,-b_r)$. Hence the cross inner product at angle $t$ is $f(t)-c_0$. The top harmonic is nonzero. Both orbits have size $p$.

To make the two shores disjoint and avoid unintended same-shore contacts, multiply $x_0$ by $L$ and divide $y_0$ by $L$. The common squared length on the prescribed pairs becomes $R(L)=L^2 A+L^{-2}B+2c_0$, with $A,B$ the original positive squared norms. Unprescribed cross pairs differ from this by $-2f(t)$. All within-shore squared distances have the form $L^2 C$ or $L^{-2}C'$. Each equality with $R(L)$ excludes finitely many $L>0$, since $A,B>0$. Choose a large allowed $L$, making $R(L)>0$ and the shore radii distinct. Divide all coordinates by $\sqrt{R(L)}$.

**Sharp boundaries.** If only the one entries are prescribed, weight at least three has least dimension four, even at composite odd order for the regular simultaneous cyclic shift. In at most three dimensions, the two nontrivial regular orbits are polygons on circles around one rotation axis (in the plane, around one center). A unit sphere about a vertex of one polygon meets the circle of the other in at most two points, since its center is off the axis. In dimension four two regular polygons of radii $r,s>0$ in orthogonal planes with $r^2+s^2=1$ give every cross pair unit length. This also handles the all-ones matrix in the exact sense by choosing the radii generically. An all-zeros matrix has least dimension two for the regular shift. When one entries alone are prescribed, the weight-one and weight-two cases at prime order retain the two-dimensional construction.

Primality matters for the exact relation. At order 15 the function $\cos(4t)-\cos(t)$ vanishes on the union of the subgroups of orders 3 and 5, hence at seven grid points. Its two frequencies give an exact realization in four dimensions by the same construction and radius adjustment. The four-dimensional lower bound for three or more contacts still applies here. This is an exact failure of the weight-only prime formula, which would have predicted eight.

## From six paired rotations to seven

**PROVED.** Among tournaments with no single-triangle automorphism and the exact counts $(x,y)$ of single-five-cycle and paired-three-cycle cyclic subgroups, the least dimension for an injective point placement making all the counted generators Euclidean isometries is
$$
            2x+6\lfloor y/7\rfloor+2(y\bmod 7).
$$
Here tournament arcs are combinatorial data carried by the marked points. This statement imposes no prescribed lengths on them. The minimum is over all tournament sizes, with the empty case interpreted in dimension zero.

The [support classification](../symmetry_growth_fibers_20261201/TOURNAMENTS.md) partitions the nontrivial action into $x$ disjoint five-cycle supports, $h$ disjoint full seven-center Paley blocks, and $y-7h$ disjoint residual paired rotations, with $h\le\lfloor y/7\rfloor$. For each block group $G$ take the span $V_G$ of its displacement vectors $(g-I)v$ in the marked affine span, after centering at the overall barycenter. The other block groups fix all these vectors pointwise because they fix the moved labels of $G$. For an orthogonal action the displacement space is perpendicular to the fixed space, so the different $V_G$ are mutually orthogonal. A nontrivial odd-order rotation costs at least two dimensions. In a full Paley block, translations and multiplication by 2 act transitively on unordered pairs, since $\pm\{1,2,4\}$ covers all nonzero differences. The seven sites therefore form a regular simplex and cost six dimensions inside $V_G$ (subtract their common orbit average). Summing gives $2x+6h+2(y-7h)$, minimized by maximal $h$.

Use the ordered-sum extremizers of the support classification for equality. Realize a five-cycle by a pentagon, a residual paired rotation by two centered triangles of different radii with the prescribed cyclic orders, and each full Paley block by a regular six-simplex. Use mutually orthogonal subspaces with common origin, and place no label at the origin. Every prescribed symmetry extends by the identity on all other subspaces. Thus precisely six paired-rotation subgroups require **36 vertices and 12 dimensions** at their joint minimum, whereas precisely seven require **7 vertices and 6 dimensions**. Rotations in the first example act independently. Two different fixed centers in the Paley block generate all seven symmetries, and force equality of all 21 pair distances.
