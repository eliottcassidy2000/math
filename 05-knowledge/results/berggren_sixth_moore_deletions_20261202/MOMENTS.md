# Direction moments and a symmetry obstruction for the next spread

**PROVED with a finite-exact exclusion.** In the prescribed $q=7$ field chart, every compatible next spread has trivial stabilizer in the chart's group of eight rotations and eight reflections. Consequently any solutions occur in orbits of 16. The two moment equations below also reduce the unrestricted calculation to a finite search, which excludes asymmetric continuations of this particular chart. Degree-57 Moore existence remains open. [Unrestricted exclusion](ARBITRARY-SPREAD.md)

## One permutation for the boundary

Put $K=\mathbb F_{49}$, $\bar x=x^7$, $N(x)=x\bar x$, and $U=\{w:N(w)=1\}$. Use coordinates $(x,y)$ on $K^2$ over $\mathbb F_7$. The proposed spread contains the two marked lines $y=0$ and $y=\bar x$. It must contain exactly one graph
$$
 y=ax+b_a\bar x
$$
for each $a\in K^*$ with $N(a)\ne1$, with $b_a\ne0$. These are the 40 further affine lines, coming from intersections with the prescribed stars and avoidance of other lines of the prescribed root spread. The remaining eight lines meet the vertical line $x=0$. These are the conditions of the fixed field chart. [Field chart and regular-spread test](projective.py)

A boundary line projects to a one-dimensional $x$-direction and meets $x=0$ in a vertical $y$-direction. For any fixed $x\ne0$, the 42 affine lines give 42 distinct $y$ values. The seven remaining values require exactly one boundary line over that $x$-direction. The eight vertical directions are also distinct because a spread partitions the points. Label the $x$-direction by $w=x/\bar x\in U$, the vertical direction with generator $v$ by $\pi(w)=v^6\in U$. This defines a permutation. In normalized coordinates $z=y/\bar x$, the complementary seven values at $w$ form an affine $\mathbb F_7$-line $L_w=c_w+d_w\mathbb F_7$, with $d_w=v/\bar x$ and $\pi(w)=w d_w^6$.

Write $\mathcal A$ for the 42 pairs $(a,b)$ defining the affine graphs, including $(0,0)$ and $(0,1)$. For $1\le k\le5$ all power sums of degree $k$ over $K$ and over an affine $\mathbb F_7$-line vanish in $K$. Hence for every $w\in U$
$$
 \sum_{(a,b)\in\mathcal A}(aw+b)^k=0.
$$
A polynomial of degree $k<8$ with eight distinct roots is zero. Its binomial coefficients are units in characteristic seven. Thus **every mixed moment $\sum a^i b^{k-i}$ vanishes for $0\le i\le k\le5$**, including the zeroth moment by $42=0$ in $K$.

At degree six the affine line contributes $-d_w^6$. Consequently
$$
 f(w)=\sum_{(a,b)\in\mathcal A}(aw+b)^6=d_w^6.
$$
The leading coefficient is $\sum_a a^6=0$, since the 40 nonzero slopes are $K^*\setminus U$ and the sixth powers sum to zero on both multiplicative groups. Thus $\deg f\le5$ and $\pi(w)=w f(w)$. Summing over $U$ gives
$$
                         \boxed{\sum_{w\in U}w\pi(w)=0.}
$$
Indeed $w^2 f(w)$ has only powers 2 through 7, all of which sum to zero. Exactly **1,320 of the 40,320 permutations** satisfy this equation. The sixth moment alone is a necessary test.

The inverse direction correspondence provides the same test. Reindexing the sum gives $\sum_u u\pi^{-1}(u)=0$. Interchanging the two conventions for direction labels also inverts both unit arguments, conjugating that sum. Literally interchanging $x$ and $y$ changes the affine chart: the old graph $y=0$ becomes the vertical line and the 49 remaining lines are all graphs in the swapped chart. In particular the 40 prescribed nonzero slopes with one occurrence each need not reappear there. The lower mixed moments above concern the original 42 graph coefficients.

## A second equation on the eight affine offsets

Set $D_w=\pi(w)/w$. The missing line at $w$ has monic polynomial $Z^7-D_wZ-E_w$, where $E_w=\bar c_w-D_wc_w$. Its roots are the complementary values to the 42 graph points. Multiply by $S_w(Z)=\prod_{(a,b)\in\mathcal A}(Z-aw-b)$ to get $Z^{49}-Z$. Comparing the first seven coefficients below the leading term, those at degrees $41,40,39,38,37$ in $S_w$ vanish, and those at degrees 36 and 35 are $D_w$ and $E_w$ respectively. In particular $E_w$ is a polynomial of degree at most seven in $w$. Its coefficient at degree seven is zero: that coefficient equals the seventh signed elementary symmetric function of the slopes, whereas their polynomial is
$$
 \prod_{(a,b)\in\mathcal A}(T-a)=T^2\frac{T^{48}-1}{T^8-1}
    =T^2(T^{40}+T^{32}+T^{24}+T^{16}+T^8+1).
$$
Thus $E_w$ has degree at most six and **$\sum_{w\in U} w E_w=0$** by the same power-sum argument. Before excluding the two marked graph points, this condition has rank exactly two over $\mathbb F_7$ for every moment-compatible $\pi$. Indeed the possible $E_w$ range over one $\mathbb F_7$-line and satisfy $\bar E_w=-E_w/D_w$. For a nonzero value, $(wE_w)^6=-1/(w\pi(w))$. The eight contribution lines cannot all coincide, since that would make $w\pi(w)$ a fixed nonzero constant, contrary to $\sum w\pi(w)=0$ in characteristic seven. Two distinct lines span $K$.

Removing lines containing 0 or 1 excludes $E_w=0$ and $E_w=1-D_w$, which can coincide. Over all 1,320 direction permutations the independent choices then give **631,542,741** boundary profiles, of which **12,966,509** satisfy the offset equation. The per-permutation totals after filtering range from 7,889 to 34,296. The replay counts by summing an additive histogram on the 49 field values. These counts precede any symmetry quotient and any choice of the 40 remaining affine graphs.

The two boxed and offset conditions extend to the analogous chart over every odd prime power $q$. Replace $7,8,42$ by $q,q+1,q^2-q$. The power sum at degree $q-1$ detects the omitted line direction, and the coefficients at indices $q-1,q$ in the complementary polynomial detect its direction and offset. In the slope polynomial $T^2(T^{q^2-1}-1)/(T^{q+1}-1)$ the shifts below the leading term are all multiples of $q+1$, so the needed highest coefficients vanish. A constant $w\pi(w)$ would again sum to a nonzero field element because $q+1=1$ in the field. For nonprime $q$, the lower-moment expansion gives an individual mixed moment only when its binomial coefficient is nonzero in the characteristic. The finite exclusions below concern $q=7$.

## At $q=3$ the next spread is forced without regularity

Here $K=\mathbb F_3[i]$, $i^2=-1$. The four nonzero slopes outside $U$ are $a=\pm1\pm i$, all of norm 2. Disjointness from the two marked graphs requires $N(b_a)\ne2$ and $N(b_a-1)\ne2$. With $b_a\ne0$, this leaves precisely $b_a=\pm1$. If two slopes differ in just their real coordinate or just their imaginary coordinate, their difference has norm one. Different allowed centers also have difference of norm one, which would make the two graphs intersect. The four slopes form a connected square under those comparisons, so **all four centers are equal**.

Multiplying all four slopes by any $w\in U$ permutes them. If their common center is $1$, the three missing normalized values are $-1,1+i,1-i$. These are noncollinear and cannot form a boundary line. For common center $-1$ the missing values are $-1,-1+i,-1-i$, giving the line $-1+i\mathbb F_3$ at every $w$. Its vertical direction label is $-w$, so the four physical vertical directions are distinct. This is the unique unrestricted next spread. Translation $y\mapsto y-ax$ and scaling $y\mapsto y/b$ transport any marked child $M_{a,b}$, $b\ne0$, to this calculation and permute the prescribed root stars. Consequently all 72 children of the $q=3$ field chart have their next star forced. The 1,296 incompatible pairs of these forced stars rule out completion of this prescribed chart even with arbitrary spreads. [Pair-intersection census](PROJECTIVE.md)

## Eliminating three involutions

Write a generator of $U$ as $\zeta$. Projective rotations act by $(x,y)\mapsto(hx,\bar h y)$ with $h/\bar h=\zeta$; conjugation on both coordinates is a reflection. These transformations preserve the marked lines, affine slope conditions, and the boundary incidence conditions. Under the half-turn, $w\mapsto-w$, $z\mapsto z$ and $(a,b)\mapsto(-a,b)$. Under a reflection with index $r$, the actions are
$$
 w\longmapsto\zeta^r/w,\qquad z\longmapsto\bar z,\qquad
 (a,b)\longmapsto(\zeta^{-r}\bar a,\bar b).
$$
The vertical direction labels transform by the same permutation as $w$. Reflections of even index are conjugate, as are those of odd index, so $r=0,1$ suffice. For a spread invariant under one of the three actions $g$, require $\pi g=g\pi$. Choose a boundary line $L_w$ for one representative of each $w$-orbit. Its direction is fixed by $d_w^6=\pi(w)/w$, and it must avoid 0 and 1. For a fixed $w$, the chosen line must also be invariant under the action on $z$. Its images then supply all remaining boundary lines.

For each orbit of the 40 slopes, choose one center $b\ne0$ and propagate it by $g$. A fixed slope requires a fixed center. Two graphs with different pairs $(a,b),(a',b')$ share a projective point precisely when
$$
                     N(a-a')=N(b-b').
$$
For nonzero differences this follows from $x/\bar x=-(b-b')/(a-a')$ and surjectivity onto $U$; the cases with one zero difference follow directly. Reject collisions within an orbit, against either marked graph and between different orbits. At each representative $w$ reject any normalized value $aw+b$ of its slope orbit that lies in $L_w$. Equivariance checks the other $w$-directions. A complete surviving assignment is a spread: the 42 distinct affine values fill the complement of the specified seven-element line in each slice, and the eight boundary lines partition the vertical points. This proves that the following finite search is exhaustive within each symmetry class.

| Required involution | Commuting direction permutations | Survive sixth moment | Boundary choices leaving every slope orbit at least one center | Center-search nodes | Solutions |
|---|---:|---:|---:|---:|---:|
| Half-turn | 384 | 40 | 25,587 | 743,155 | 0 |
| Even reflection | 96 | 14 | 6,112 | 9,811 | 0 |
| Odd reflection | 384 | 58 | 29,089 | 1,407,762 | 0 |

Every nontrivial subgroup of the dihedral group of order 16 contains an involution, proving the stabilizer claim. The involution table uses the direction condition and exhausts all remaining offsets directly. The test applies to arbitrary spreads in this chart, including nonregular ones. It imposes no automorphism requirement on an unknown Moore graph.

Reproduce the enumeration with `python3 -B moments_check.py`. The standard-library replay constructs $K=\mathbb F_7[i]$ with $i^2=-1$, checks all $8!$ direction permutations, and branches on the slope orbit with the fewest compatible centers. [Exact replay](moments_check.py)
