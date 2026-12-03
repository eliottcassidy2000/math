# Three coordinates of a primitive triple from two solid-number repairs

Write $T(a)=a(a+1)(a+2)/6$ and $O(a)=(2a^3+a)/3$. Throughout a term is a positive ordinary figurate number; an empty slot contributes zero. We inherit the Berggren ray, the two Moore axes, the ordinary Platonic polynomials, and the reduction of Chan–Pak to two prime families. The new operation is to double the index of one solid while comparing its volume with eight original copies. [Berggren and Moore parameters](../berggren_sixth_moore_deletions_20261202/README.md) · [Platonic polynomials](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Prime generator reduction](../moore_chanpak_pollock_sign_axes_20261203/README.md)

## A common square and its two seams

**PROVED.** For every integer $a\ge1$, the following three edits give the three coordinates of a primitive right triangle:
$$
 t=1+8O(a)-O(2a)=2a+1,\qquad
 b=8T(a)-T(2a)=2a(a+1),\qquad
 c=O(a+1)-O(a)=2a(a+1)+1.
$$
These follow by expanding the cubics. Since $2b+1=t^2$, we have $c^2-b^2=t^2$. Any common divisor of the legs also divides both $t^2$ and $2b=t^2-1$. Conversely a primitive triple with positive even leg $b$ and hypotenuse $c=b+1$ must have exactly this form. The previously known hypotenuse shell therefore sits beside two dilation residuals. [Prior octahedral increment](../chanpak_packets_octahedral_20261203/STEPS.md)

At diameter two the Moore spectral parameter satisfies $t^2=4d-3$, so the candidate degree is $d=a(a+1)+1$. If such an odd-degree graph has a perfect matching, contracting its matched edges gives the even leg $2(d-1)$ as a genuine quotient degree. The trace-divisibility test forces $t\mid15$, leaving $a=1,2,7$. The pentagon belongs to the separate irrational-root case. At fixed *degree* two the polygon $C_{2D+1}$ instead realizes the Moore bound at each *diameter* $D$. An even polygon $C_{2D}$ misses the order bound by one. The polygonal and simplex figurate families meet at the triangular row; varying $s$ in $P_s(n)=n+(s-2)\binom n2$ changes the coefficient at fixed degree two, whereas summation increases the degree of the simplex row. [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) · [Arithmetic axes](../moore_chanpak_pollock_sign_axes_20261203/README.md)

| $a$ | Triple | Diameter-two degree | A four-slot certificate for the tetrahedral residual $b$ |
|---:|---|---|---|
| 1 | $(3,4,5)$ | 3, Petersen | $4$ |
| 2 | $(5,12,13)$ | 7, Hoffman–Singleton | $10+1+1$ |
| 7 | $(15,112,113)$ | 57, existence open | $56+56$ |

**FINITE-EXACT.** Whenever $2a(a+1)\le256{,}000{,}000{,}000$, eight equal tetrahedral rows compress to at most five rows including the prescribed new row $T(2a)$. The four-term complement through the indicated endpoint has 241 entries, all at most 343867. None has $2b+1$ square, by the small checker. Thus $b$ can always be filled in four slots there. At a general index $a$, this specific five-term repair succeeds exactly if $2a(a+1)\in4T$. In particular an all-index proof would require control of a quadratic target in four tetrahedra. [Four-term interval certificate](../pollock_dual_solids_eight_bridge_20261203/README.md) · [Checker](axes_check.py)

## Eight octahedra, a cube seam, and a boundary to transfer

**PROVED.** Eight equal octahedral rows satisfy $8O(a)=O(2a)+2a$. Hence this prescribed seven-slot repair succeeds exactly when $2a\in6O$. The certified six-term interval through $L=26{,}968{,}026{,}561{,}990{,}563{,}371{,}501{,}905$ has just three even exceptions, 80, 200 and 206. Thus through $a=\lfloor L/2\rfloor$ the repair works except at $a=40,100,103$. At these three indices a different seven-term representation exists by the previously certified prefix. The inputs here reach heights of order $10^{76}$, sparsely. Unbounded examples follow by setting $a=O(s)$, when $8O(a)=O(2a)+O(s)+O(s)$. [Six-term and seven-term certificates](../pollock_trillion_seed_small_form_20261203/README.md)

At integer mean $a$ perturb the eight indices to $a+h_i>0$ with $\sum h_i=0$. The required residual at the same doubled anchor is precisely
$$
 R=2a(1+\textstyle\sum h_i^2)+(2/3)\textstyle\sum h_i^3.
$$
Convexity of $O$ on the nonnegative integers gives $R\ge2a$. For $\max |h_i|\le H$, we have $R\le 2a+(2a+2H/3)8H^2$. Thus every such eight-row input with $2a>309$ and this upper bound at most $L$ has a seven-slot repair at the same prescribed anchor. This covers a whole box of inputs for each such $a$. Its proof uses the interval for residuals rather than a global six-term assertion.

The following obstruction matters when using face–vertex duality to search for these edits. Let $C(a)=a^3$ be the cube sequence. For the other dual pair let $I(a)=a+(5/2)a^2(a-1)$ and $D(a)=a+(9/2)a^2(a-1)$ denote the icosahedral and dodecahedral sequences. We have
$$
 3O(a)-2C(a)=a,\qquad 9I(a)-5D(a)=4a.
$$
For any common list of indices, preserving both dual totals therefore fixes the sum of indices. It fixes the sum of $a^3$ for the cube–octahedron pair and of $a^3-a^2$ for the icosahedron–dodecahedron pair. Both energies are strictly convex on nonnegative integers (their first differences increase strictly). In either model the eight equal indices $a$ therefore cannot be compressed into seven nonnegative indices preserving both totals: pad to eight by a zero, fix the mean $a$, and balance the indices to see that equality of energies requires the original constant list. The tetrahedron is self-dual; retaining its dual total imposes just its original height.

**Sharp real obstruction for the cube–octahedron pair.** If $S=\sum x_i$, $E=\sum x_i^3$ for eight positive indices and $S^3>49E$, no seven-row dual-preserving repair exists, even over nonnegative reals. Conversely if $S^3\le49E$, there is a real seven-slot solution: with sum $S$ fixed, its cubic energy varies continuously from $S^3/49$ (all equal) to $S^3$ (all mass at one site). Integrality is an additional constraint.

In particular, there is a sharp aspect ratio $r_*=1.8458\ldots$ such that $\max x_i/\min x_i<r_*$ always forces the obstruction. The exact ratio is the root between 1.8458 and 1.8459 of $15r^3-12r^2-36r+13=0$. To see this, normalize the indices to $[1,r]$ and maximize $E/S^3$. With the other coordinates fixed the derivative of $(c+x^3)/(s+x)^3$ has the sign of $sx^2-c$, so a maximum occurs at a box vertex. At the vertices with $j$ upper coordinates the threshold is $(8-j+jr)^3=49(8-j+jr^3)$. Each energy-to-cubed-sum ratio is strictly increasing for $0<j<8$ and $r>1$ by differentiation. At $r=1.8458$ all nine tests are strictly obstructed; at $r=1.8459$ only $j=2$ passes. This gives the stated first root and proves sharpness (six lower and two upper indices). The exact checker uses rational endpoints. This obstruction rules out precisely the proposed real dual-preserving strategy on the blocked cone; octahedral height alone can still be repaired there.

For an arbitrary cubic $F(a)=Aa^3+Ba^2+Ca$, a bounded integer shift $s$ gets $8F(a)-F(2a+s)=O(a)$ only at $s=B/(3A)$ eventually. This follows from its quadratic coefficient $4B-12As$. For the cube and octahedron this shift is zero. For the tetrahedron the shift is one, but it overshoots by $a+1$; lowering it by one gives exactly the even leg above. For both icosahedral and dodecahedral numbers the balancing shift is $-1/3$, forcing quadratic discrepancy for bounded integer shifts. Thus even the two face–vertex dual pairs have different arithmetic for one large replacement row.

## Unconditional affine repairs across the unsearched height interval

**PROVED with a finite certificate. For every positive integer $a$, eight equal octahedral rows of index $a$ can be replaced by at most seven nonnegative octahedral rows.** The certificate has 33 affine identities and period 2160. It uses no prior large finite range, analytic tail or conjecture. In particular the diagonal repair works throughout the gap between the two previous seven-term certificates. Its target heights $8O(a)$ are a sparse subsequence of all integers.

Here are small examples already covering all $a$ divisible by 3, 5 or 7 (density $19/35$ of indices). The larger bank covers every other index as well.

Write $a=qk+b$. Each row represents $8O(qk+b)$ by the seven indices $r_i k+s_i$.

| $(q,b)$ | Slopes $r$ | Shifts $s$ |
|---|---|---|
| $(5,0)$ | $(8,6,6,3,3,1,1)$ | $(0,0,0,0,0,1,-1)$ |
| $(7,0)$ | $(11,11,4,2,2,1,1)$ | $(0,0,0,1,-1,0,0)$ |
| $(9,0)$ | $(15,12,7,7,3,2,2)$ | $(0,0,0,0,0,1,-1)$ |
| $(9,3)$ | $(15,12,8,5,4,3,1)$ | $(5,4,3,1,1,1,1)$ |
| $(9,6)$ | $(15,12,8,5,4,3,1)$ | $(10,8,5,4,3,2,0)$ |

To verify the identities, compare coefficients of the cubics in $k$, or evaluate each at four distinct integers. At $b=0$ one has $k\ge1$; at $b=3,6$ the shifts already work for $k=0$. Zero indices can be discarded. For the all-index certificate, [diagonal_affine.txt](diagonal_affine.txt) lists 33 rows in the same format. Each $q$ divides 2160. The odd polynomial $O$ gives the paired residue $q-b$ by replacing every $s_i$ with $r_i-s_i$: substitute $-k-1$ in the first identity and change sign. Thus a single listed row covers both $a\equiv b,-b\pmod q$. Evaluating the two sides at $k=0,1,2,3$ certifies equality as cubic polynomials. The union of the paired classes covers all 2160 residues. Every slope is positive, and the original and reflected shifts satisfy $r_i+s_i\ge0$ in their respective templates. For $a>2160$ the selected $k$ is at least one. The checker also verifies explicitly the nonnegative indices at every $1\le a\le2160$, allowing the elementary $8O(1)=O(2)+2O(1)$ for the initial site. This completes the unbounded proof. Run `python3 -B axes_check.py --repair N` in this directory to obtain the explicit replacement indices for any positive index $N$. [Proof checker](axes_check.py)

The bank can be discovered without testing large target heights. Enumerate nonincreasing lists of at most seven positive slopes $r_i$ with $\sum r_i^3=8q^3$. For each $b$, put $z_i=qs_i-r_ib$. Comparing coefficients after centering $k$ at $-b/q$ gives the finite equations
$$
 \sum r_i^2z_i=0,\qquad
 6\sum r_i z_i^2=q^2(8q-\sum r_i),\qquad
 \sum(2z_i^3+q^2z_i)=0,\qquad z_i\equiv-r_i b\pmod q .
$$
The second equation bounds each $z_i$. These conditions are necessary and sufficient for templates with no nonzero constant rows. Cover the residual classes with the verified hits. Neither the completeness of this search over other moduli nor optimality of 33 is needed for the certificate.

The first row also repairs a three-parameter family of eight unequal inputs. Take
$$
 e=(3,2,1,1),\qquad f=(-3,2,4,1),\qquad h=ue+vf.
$$
Whenever the indices below are nonnegative, the eight indices $5k\pm h_i$ (four pairs) can be replaced by the seven indices
$$
 8k,\qquad 6k\pm5v,\qquad 3k\pm5u,\qquad k\pm1 .
$$
Indeed $O(y+z)+O(y-z)=2O(y)+4yz^2$. Relative to $u=v=0$ the left gains $20k\lVert h\rVert^2=20k(15u^2+30v^2)$ by $e\cdot f=0$. The right gains $4(6k)(5v)^2+4(3k)(5u)^2$, the same quantity. This permits perturbations on the scale of $k$, uniformly over an explicit cone.

**PROVED obstruction for the five-tetrahedral route.** In contrast there is no fixed affine-index template, even over the reals, compressing $m$ equal tetrahedral rows to $h<m$ on an unbounded arithmetic progression with nonnegative indices. More generally write a cubic solid number in centered coordinates as $F(x)=Ax^3+Lx+K$ with $A>0$. An affine identity from $m$ copies of $F(x)$ to $\sum_{i=1}^h F(r_i x+s_i)$ has $r_i\ge0$ because the output indices stay nonnegative. Infinitely many evaluations force a polynomial identity. The leading and linear coefficients give
$$
 \sum_i r_i^3=m,\qquad 3A\sum_i r_i s_i^2=L\left(m-\sum_i r_i\right).
$$
Hölder gives $\sum_i r_i\le(h^2m)^{1/3}<m$. Thus **$L<0$ forbids every such compression**, and any finite menu of these fixed affine templates can hit only finitely many indices. The same obstruction forbids infinitely many hits in a fixed-width tube around any one rational-slope affine template with bounded integer rounding corrections: pass to a common residue class and select one of its finitely many offsets. This argument does not constrain genuinely nonlinear residual rows.

For $Ax^3+Bx^2+Cx$ in the original index, the depressed coefficient is $L=C-B^2/(3A)$. In tetrahedron, cube, octahedron, icosahedron and dodecahedron order, its values are respectively $-1/6,0,1/3,1/6,-1/2$. The cube can exactly double its index for eight equal terms. The octahedral positive sign permits the displayed constructive repairs, while the self-dual tetrahedron and the dodecahedron rule them out. For tetrahedra the doubled anchor followed by smaller genuinely nonlinear fillers is a different operation and is compatible with the finite theorem above.

**A size bound on a bank of affine repairs.** For any of the five cubic sequences, an affine map from eight freely varying input indices to seven output indices satisfies the equality of the two heights on at most $3X^7$ tuples in $\{1,\ldots,X\}^8$. Indeed the Hessian of $\sum_{i=1}^8F(x_i)$ is diagonal and has rank eight at a common sufficiently large positive input. The Hessian of the output height has the form $M^\top\operatorname{diag}(F''((Mx+b)_i))M$ and has rank at most seven. Their difference is therefore a nonzero polynomial of total degree at most three. A nonzero polynomial of degree $D$ on a Cartesian grid of side $X$ has at most $DX^{k-1}$ zeros in $k$ variables: induct on the number of variables, applying the one-variable root bound away from the zeros of the leading coefficient. Consequently a bank of affine index maps covering a proportion $\delta$ of all input tuples needs at least $\delta X/3$ maps. The explicit three-parameter repairs avoid this rank barrier through their correlated inputs.

## How far can a Platonic map actually reach?

**PROVED.** Among coverings from a Platonic skeleton onto a diameter-two Moore graph of degree at least three, the only possibility, up to labeling, is the dodecahedral antipodal double cover of Petersen. Its face dual descends to $K_6$. Indeed covering maps preserve valency, and intersecting the Platonic valencies $3,4,5$ with the Moore list $3,7,57$ leaves 3 alone. The target has ten vertices. The three source sizes $4,8,20$ at valency three leave only 20, since a connected finite covering has constant fiber size. Two distinct vertices in one fiber must have distance at least five: a shortest path between them projects to a closed nonbacktracking walk, impossible at lengths less than the girth. In the dodecahedron every vertex has just one site at distance at least five, its antipode. This forces all fibers. In the model $G(10,2)$ the quotient is $G(5,2)$, and the dual on the six face pairs is complete. The checker constructs the twelve boundary pentagons, the ten vertex pairs and all fifteen dual edges. [Earlier dodecahedron–Petersen construction](../pfaffian_pentagon_boundary_20261129/PLATONIC.md)

Nor can the degree-seven case be rescued by taking a flag-regular polyhedral map on a closed surface. Suppose the Hoffman–Singleton graph were the skeleton of such a map. Its flag group would act freely and transitively on flags, faithfully on the simple graph of valency seven, and transitively on its directed edges. Its order would be $4|E|=700$, since $|V|=50$, $|E|=175$. The same obstruction applies to an arc-regular group of order 350. In both cases the number of Sylow 5-subgroups divides 28 or 14 and is 1 modulo 5, hence equals one. This normal subgroup has order 25 and acts freely on vertices, whose stabilizers have order 14 or 7. Its two orbits of size 25 form an invariant partition. Connectivity supplies a cross edge; arc transitivity makes every edge cross. The graph has a pentagon, giving a contradiction. For degree 57 even vertex transitivity is already excluded by the known automorphism restrictions. These restrictions concern regular maps; they decide neither ordinary surface embeddings nor existence of a degree-57 Moore graph. [Mačaj and Širáň](https://www.sciencedirect.com/science/article/pii/S0024379509003735)

## The prime and sevenfold lines act differently on the same triangle

For every odd parameter $t=2a+1$, the exact substitution $t\mapsto7t$ takes $a\mapsto7a+3$. Its action on the other readings is
$$
 (b,c,d)\longmapsto(49b+24,\ 49c-24,\ 49d-36).
$$
The Moore trace condition $t\mid15$ can never hold at both ends. In contrast both tournament path counts can occur. At $p=5$, reverse just $03$ in the forward tournament on vertices $0,1,2,3$ to get five paths. On $0,\ldots,6$, reverse $02,03,05,06,13$ to get 35 paths. The checker counts both by direct enumeration. Their triangle parameters correspond to $d=7$ and $307$; the first graph exists and the second degree is excluded. The transfer records a genuine arithmetic map and an explicit failure of the Moore existence predicate. The unrestricted Chan–Pak prime and sevenfold realization questions remain open. [Two generator lines and the role of 7 and 21](../moore_chanpak_pollock_sign_axes_20261203/README.md)

## A Pythagorean three-to-five edit valid for three solids at once

The earlier rank-five construction opens the two unmarked copies of a centered tetrahedron of index \(m\) into the four indices \((x,x,m-x-h,m-x+h)\) when \(h^2=mx\). A right triangle makes these parameters integral and measures exactly what the other Platonic pair loses. [Rank-five determinant and the marked refinement, §3](../rank_five_pollock_refinement_20261130/README.md)

**PROVED.** Given a positive integer right triangle \(A^2+B^2=C^2\) with \(B^2>AC\), and integer \(s\ge2\), make the following replacement of indices, keeping the first index marked:
\[
 s(2C^2,C^2,C^2)\quad\longrightarrow\quad
 s(2C^2,A^2,A^2,B^2-AC,B^2+AC).
\]
The sum of the indices and the sum of their cubes are each preserved. Consequently the same move simultaneously preserves the tetrahedral, cubic and octahedral totals, with the centered tetrahedral convention \(F(x)=(x^3-x)/6\). Every row is positive for all three shapes. The sum of the squares changes by \(2s^2A^2(A^2-B^2)\). Hence the ordinary icosahedral and dodecahedral totals change by precisely \(5s^2A^2(B^2-A^2)\) and \(9s^2A^2(B^2-A^2)\), respectively.

Indeed take \(m=C^2,x=A^2,h=AC\), before scaling. Then \(h^2=mx\), and the new flanks sum to \(2m\). Their cube-sum difference is \(6(m-x)(h^2-mx)=0\), while their square-sum difference is \(2x(2x-m)\). Insert these differences in each solid polynomial. The geometric information retained by the index list thus determines both the exact equalities and the two changes.

Every triple on the ray \(A=2a+1,B=2a(a+1),C=B+1\), \(a\ge1\), works: since \(B>A\), one has \(B^2-AC=B(B-A)-A>0\). The first triple gives the particularly small stencil \((50,25,25)\to(50,9,9,1,31)\) before scaling. The triples with candidate Moore degrees 7 and 57 yield the same move at their own parameters regardless of graph existence. The scale can be reduced to one whenever the smallest centered index is already at least two. [Exact examples](triple_check.py)
