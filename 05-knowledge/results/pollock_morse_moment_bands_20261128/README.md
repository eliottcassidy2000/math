# Pollock's five: the K5 handlebody and an optimal three-count band

2026-11-28. A sphere of fixed first and second moments gives an exact real topological model, while its integer points give three consecutive Pollock targets, with a sharp mod-four obstruction to four at the same moments. This extends the [Clebsch/Petersen chart](../pollock_five_clebsch_and_defect_20261126/), the [joint moment and K3 study](../pollock_joint_local_moments_and_selector_20261126/), and the [55/57 marked move](../chanpak_mills_carry_transfers_20261128/). The tetrahedral conjecture, distinct from the [icosahedral and dodecahedral results](https://doi.org/10.1093/imrn/rnaf180), is not settled.

Use $F(x)=(x^3-x)/6$, with positive centered index $x\ge1$ ($F(1)=0$). Write five indices as $x_i=c+y_i$, where $c$ is their mean and $\sum y_i=0$. Then the height is
$$
 N=\sum_i F(x_i)=5F(c)+cQ+B,\qquad
 Q=\tfrac12\sum_i y_i^2,\quad B=\tfrac16\sum_i y_i^3 .
$$
The sphere at fixed $Q>0$ lies in a four-dimensional sum-zero space and is a 3-sphere. This section's topology is on the full real sphere, before imposing the positive-index cut or the lattice.

## 1. Five basins, ten connecting handles

On the sphere, Lagrange's equations give $y_i^2/2=\lambda y_i+\mu$. Thus a critical point has exactly two distinct values $a>b$, with multiplicities $m$ and $5-m$. The tangent vectors have zero sum within each block. The restricted Hessian is positive on the high block and negative on the low block, since $\lambda=(a+b)/2$; its index is $4-m$. This is Morse, even though several points have the same value. With $U=Q^{3/2}/\sqrt{10}$ and $V=Q^{3/2}/\sqrt{135}$, the strata are:

| $B$ | Index | Count | Meaning from below |
| --- | ---: | ---: | --- |
| $-U$ | 0 | 5 | Five minima, one distinguished lowest coordinate each |
| $-V$ | 1 | 10 | One connecting handle for each pair of minima |
| $V$ | 2 | 10 | The ten dual compressions |
| $U$ | 3 | 5 | Five maxima |

The ten connections are not inferred just from the critical-point counts. Let $v_i$ denote the direction with coordinate $i$ equal to $-4$ and the other four equal to 1. Between $v_i$ and $v_j$, normalize each positive linear combination to the sphere. This arc is fixed by permutations of the other three coordinates, so the round gradient of $B$ is tangent there. The only interior point with two distinct coordinate values is the equal-coefficient midpoint (two lows, three highs), and the Hessian gives its one descending direction. The arc is therefore a genuine pair of descending trajectories to the designated minima. The one-handle graph is $K_5$, not just some graph with five nodes and ten connections.

By Morse handle attachment, the sublevel for $-V<B_{\rm cut}<V$ is a genus-six handlebody: start with five balls and join them by ten handles. Thus each regular central level is a connected genus-six surface. For $-U<B_{\rm cut}<-V$ the level is five disjoint spheres, and by the antipodal map the same holds for $V<B_{\rm cut}<U$. At $B=0$, the two handlebodies give a genus-six Heegaard splitting of the 3-sphere. The antipodal quotient of the zero level is the real projective Clebsch surface, nonorientable of genus seven (the antipodal map preserves orientation on the 3-sphere and reverses the $\{B=0\}$ normal). The known [Clebsch line geometry](https://www.math.rug.nl/~top/potop.pdf) is used below; the computation here is its actual placement in the moment sweep.

## 2. Exactly one skeleton parity class is missing from the straight-line charts

There is a direct map of the negative handlebody $\{B\le0\}$ onto the graph $K_5$. Let $s_3$ be the third-smallest coordinate. Assign vertex $i$ weight $(s_3-y_i)_+$ and normalize the weights to sum to 1. At most two weights are positive. At least one is positive: if three coordinates tie for minimum $-a$ then $a>0$ and the other two, $r,s$, have $r+s=3a$, so
$$
 6B=r^3+s^3-3a^3=24a^3-9ars\ge \tfrac{15}{4}a^3>0 .
$$
The map is continuous and reads a point on a vertex or edge of $K_5$. On the connecting arcs of §1 its normalized weights are exactly the coefficients of the arc, so there is a section on $K_5$. On integral first homology it is an isomorphism: the section gives surjectivity, and the handlebody and $K_5$ both have free rank six. Boundary inclusion surjects on that homology.

A rational line of the Clebsch surface lifts to a circle of type $(u,-u,v,-v,0)$ with the pairs on disjoint labels. As $(u,v)$ goes around the circle, the alternating two pairs trace a square in $K_5$. All fifteen undirected four-cycles of $K_5$ occur, one per rational line. Equivalently the ten handles are indexed by the ten two-label supports, and the fifteen disjoint-support pairings are the Petersen edges of the earlier note.

The four-cycles generate exactly the **index-two** subgroup of even edge-length parity in $H_1(K_5;\mathbb Z)$. For a direct check, fix a root 0 and use the oriented star triangles $T_{ij}=(0,i,j,0)$ as a basis, with $T_{ij}=-T_{ji}$. Four-cycles through 0 give $T_{ij}+T_{jk}=0$ in the quotient. These relations also force $T_{ij}=T_{ik}$ for distinct nonroot labels, so outgoing triangles at each label agree, and antisymmetry along triangles of nonroot labels makes the common class have order at most two. Edge-length parity is zero on every four-cycle and nonzero on a triangle, so the quotient is exactly $\mathbb Z/2$. In particular the straight-line circles do not generate the full skeleton readout of surface homology. This is a precise geometric reason to distinguish straight-line charts from the rest of the surface, not an obstruction to general integer points.

## 3. Three consecutive integers, crossing both topological thresholds

At $Q=4$ use the three integer offsets
$$
 (-2,-1,1,1,1),\quad(-2,0,0,0,2),\quad(-1,-1,-1,1,2).
$$
They have $B=-1,0,1$, respectively. Since $4^{3/2}/\sqrt{135}<1<4^{3/2}/\sqrt{10}$, these witnesses are respectively in a lower spherical level, the central genus-six level, and an upper spherical level. Translate all indices by any integer $c\ge3$. Without changing *either* the sum of the five indices or their sum of squares, this gives the exact adjacent heights
$$
 \boxed{5F(c)+4c-1,\quad 5F(c)+4c,\quad 5F(c)+4c+1.}
$$
The first triple is 31, 32, 33; for $c\ge4$ every summand is strictly positive. The surgery picture is literal: translation raises the heights but leaves the common moment sphere and all three positions in its sweep unchanged.

**Optimality of three at fixed first and second moments, even without an integral mean.** Let the raw sum and raw sum of squares be fixed at $S$ and $Q_2$, and let $k$ be the number of odd indices. For odd $x$, $F(x)\equiv0\pmod4$; for $x=2u$, $F(x)\equiv u\pmod4$. Consequently
$$
 Q_2\equiv k+4N\pmod8 .
$$
The residue $Q_2\bmod4$ determines $k\bmod4$. Among $0\le k\le5$, only $\{0,4\}$ and $\{1,5\}$ permit two counts of odds. For fixed $k$, at most two classes of $N\bmod4$ survive (only one parity). If $k=0$, all indices are even and $N\equiv S/2\pmod4$ is forced; if $k=5$, $N\equiv0\pmod4$. Thus in either ambiguous case at most three residues survive. **No four consecutive heights can occur at one fixed $(S,Q_2)$**, and the displayed triple proves the bound is attained infinitely often. A tiling strategy that preserves both moments needs a genuine change of fiber to go beyond three.

## 4. Swap the two transverse spreads to prescribe any single gap

The two-low/three-high saddle suggests exchanging a spread in the pair with a spread in the triple. In the following lists the fifth index $z$ is held fixed; it can be at the high center when that center is integral, or can move independently:
$$
 (A+u,A-u,A+1+v,A+1-v,z)
 \longrightarrow
 (A+v,A-v,A+1+u,A+1-u,z).
$$
Choose $u=(g+1)/2$ and $v=(g-1)/2$ for any desired integer gap $g\ge1$. Both spreads are integral when $g$ is odd and half-integral when $g$ is even; take $A$ in the same coset to give integer indices. The sums and square sums agree exactly. Using $F(A+w)+F(A-w)=2F(A)+Aw^2$, the height difference is $(A+1-A)(u^2-v^2)=g$. Take $A$ large enough and $z\ge2$ for five positive summands. This shows that the four-consecutive obstruction is about a *joint* readout, not a ban on any individual gap.

For a fixed $g$, this gives $\gg_g X^{5/9}$ distinct pairs of heights up to $X$: choose $A$ in a dyadic interval $[Y,2Y]$ in the appropriate unit-step coset, and $2\le z\le Y^{2/3}$. Base heights for successive $A$ differ by $\asymp Y^2$ (with leading difference $2A^2$), while the $z$ range occupies less than $Y^2/5$ for large $Y$. Distinct $A$ bands are disjoint and $F(z)$ is strictly increasing. There are $\asymp Y^{5/3}$ pairs and all lie below $O_g(Y^3)$.

## 5. The thin balanced window is thinner than the real topology suggests

At fixed integral center $c\ge2$ and positive indices, $y_i\ge1-c$ implies $\sum y_i^3\ge(1-c)\sum y_i^2$. Therefore $\Delta=N-5F(c)\ge(2c+1)Q/3$. To cover a window $0\le\Delta\le H$, the admissible vectors are in a radius $O(\sqrt{H/c})$ ball in the rank-four $A_4$ lattice. Counting the four independent coordinates gives at most $O(1+(H/c)^2)$ different heights, improving the earlier moment-plane count for this purpose. In a growing window $H=o(c^2)$ the represented fraction tends to zero at that center. This does not bound representations that move between centers. Globally, counts up to $X$ that have *some* representation of index diameter at most $R$ number $O((X^{1/3}+1)(R+1)^4)$: choose the minimum index and the other four differences. Thus a bounded or $o(X^{1/6})$ diameter library cannot give unrestricted coverage at scale $X$.

A constructive next problem is to link these exact three-count bands across genuinely different $(S,Q_2)$ fibers with positivity. More straight-line charts, or more modular checks within one moment fiber, cannot achieve that by themselves. The homology parity is a statement about real paths on the moment sphere, not a second proof of the mod-four arithmetic obstruction.

Run **node replay.js** for the integer identities, the residue masks, the first 1,000 prescribed gaps, and the integral index of the fifteen projected line cycles.
