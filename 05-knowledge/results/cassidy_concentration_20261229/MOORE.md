# A single angular sum distinguishes the symmetries of the exterior

**PROVED, conditional on a Moore completion.** Give the 2,968 rows any bijective labeling by
$$
      \mathcal B=\{u\in\mathbb Z^3:1\le\|u\|^2\le80\}.
$$
These are the nonzero points of a **ball**. Its outer shell has only 24 points. Write $n_x$ for the squared norm at row $x$. The exterior graph $L$ consists of the 53 retained branches of 56 slots at one root, with the reciprocal matchings between branches as edges. Its degree is 52. Use the [angular calibration](../cassidy_tournament_20261229/ANGLE.md) $r=49846957/50000000$ and $80C=2\pi r/\arccos r$.

* The bare graph $L$ remembers its branches. Every automorphism extends uniquely to the full graph fixing the root. The possible nonidentity **prime** orders on $L$ are restricted to $3,5,7$.
* No nonidentity automorphism preserves even the **last decimal digit** of $n_x$ everywhere. In particular no nonidentity lattice isometry works, even when it is allowed to exchange branches.
* A single real reading at each row, using only its neighbors, suffices. Put
$$
                 B(x)=\sum_{y\sim x}\cos\frac{2\pi r n_y}{80C}.
$$
For **every** nonidentity $P\in\operatorname{Aut}(L)$ at least **102** rows satisfy $B(Px)\ne B(x)$. A second reading using five short radial tests has an explicit separation exceeding $2\cdot10^{-13}$ on at least 102 rows.

The labeling need not be supplied to identify branches. The statements constrain what a lattice model could preserve. The existence of the graph remains **OPEN**.

## From bare adjacency to the fixed rows

The [earlier panel argument](../moore57_panel_pairing_parity_20261202/README.md#an-extension-theorem-for-local-symmetries) starts with the branch partition. Here form $W$ from $L$ by joining pairs with no path of length one or two. It consists of the branch cliques and the cross-branch missing graph $M$. Each branch is a 56-clique. Another such clique would have to contain two slots $x,x'$ from one branch and some outside member. The latter allows at most four slots on that branch. The pair $x,x'$ has at most twelve common $M$-neighbors by the [different-class count](../moore57_lines_20261228/STARS.md#why-these-tests-are-necessary). This would give at most sixteen members. Thus the 56-cliques recover all branches. Now every automorphism extends uniquely by the panel argument, or by [canonical recovery of the four hidden classes](../moore57_lines_20261228/COLOR.md). Uniqueness preserves the order.

For a prime-order symmetry let $f$ count fixed branches among all 57, $b$ fixed retained branches and $t$ fixed slots per fixed branch. The matchings between fixed branches identify their fixed sets. If $f\ge2$ and $t>0$, then
$$
                              t=f-1.
$$
Indeed from one fixed slot into another fixed branch, direct transport and transport via each fixed intermediate give $f-1$ distinct fixed slots. Every fixed destination must come this way by uniqueness of the short route. The full fixed graph is then $f$-regular on $1+f^2$ vertices with the same unique-route rule, including root and parents. For a nonidentity symmetry $f\in\{2,3,7\}$. For completeness, its nonconstant eigenvalues solve $z^2+z=f-1$. If $\sqrt{4f-3}$ is irrational, equal multiplicities and trace zero force $f=2$. Otherwise put $s=\sqrt{4f-3}$. Trace gives $s\mid f(f-2)$, hence $s\mid15$ since $16f(f-2)=(s^2+3)(s^2-5)$. The nontrivial possibilities below 57 are 3 and 7.

Involutions are excluded by the [fixed-star reduction](../../../research/littlewood-moore-involution-adjacent-partner-matching.md) and [projector trace obstruction](../moore_merged_count_addresses_20261124/INVOLUTION-CORRECTION.md#closure-at-2-and-the-cost-of-a-symmetric-lift). They would require the same trace to equal 22 and 54. Now a symmetry of prime order $p\ge3$ has $f\equiv57\bmod p$, $t\equiv56\bmod p$. For $p=3$ at least one erased branch is fixed so $f\ge3$. For $p\ge5$ all four erased branches are fixed. The preceding alternatives give

| $p$ | $f$ | $b$ | $t$ | cycle type on the retained rows |
|---|---|---|---|---|
| 3 | 3 | 2 | 2 | $1^4\,3^{988}$ |
| 5 | 7 | 3 | 6 | $1^{18}\,5^{590}$ |
| 7 | $1\bmod7$ | $f-4$ | 0 | $7^{424}$ |

For the first row exactly one of the four erased branches is fixed. For the others, $t>0$ would require $f=7$ and $p\mid50$, so only 5 works. A vanishing $t$ requires $p\mid56$. This proves the list of necessary types.

In particular the [cyclic coordinate shift](../cassidy_tournament_20261229/CROSSING.md#what-is-preserved-when-the-coordinates-change) fixes ten rows on the body diagonal, whereas an order-three action would fix four. More is visible before completion if the shift preserves the branch partition and the matchings. In that case $bt=10$, with $b,t\equiv2\bmod3$. The route argument within the exterior gives $b-1\le t\le b+3$ since at most four extra destinations are missing. Thus only $b=2,t=5$ survives. On these ten slots $M$ contains precisely the complete bipartite graph minus the direct matching. The full fixed-graph condition rules out extending it.

## Last digits and five small markers

For a partition by any colors with class sizes $s_j$, a color-preserving permutation of prime order $p$ must fix at least
$$
                           \sum_j(s_j\bmod p)
$$
rows. This is sharp for permutations of a set, by filling each class with disjoint $p$-cycles. For the last digits $0,\ldots,9$ of the squared norms the sizes are
$$
             (276,294,260,224,372,326,348,272,248,348).
$$
The lower bounds at $3,5,7$ are $10,23,28$, respectively, exceeding $4,18,0$. Taking a prime-order power excludes any nonidentity color-preserving automorphism. Ten is the least modulus giving this obstruction. For every modulus 1 through 9 the order-three lower bound is 1 or 4. In the former case one can split a 3-cycle to leave four fixed points. These are set permutations only.

A smaller coloring uses the five disjoint markers
$$
 S_1:\{1,3\},\qquad S_2:\{4,12\},\qquad S_3:\{16,48\},\qquad
 S_4:\{5\},\qquad S_5:\{6\},
$$
where the sets list squared norms. The first three are the six axial and eight body-diagonal directions at successive doublings. The last two are the signed coordinate orbits of $(2,1,0)$ and $(2,1,1)$. Their sizes and that of the complement are $14,14,14,24,24,2878$. The resulting lower bounds $7,23,7$ again suffice. Six colors are optimal for this fixed-count test. With only five colors the bound at 5 is at most 20 and congruent to $2968\equiv3\bmod5$, hence at most 18.

## From neighbor sums to at least 102 differences

Set $z=2r=49846957/25000000$. The polynomials $Q_0=2$, $Q_1=z$, $Q_{k+1}=zQ_k-Q_{k-1}$ give $Q_k(z)=2\cos(k\arccos r)$ and are monic integral in positive degree. Thus equality of two readings $B$ forces equality of the entire neighbor histograms of squared norms. A highest differing shell would give a polynomial vanishing at $z$ with nonzero leading coefficient of magnitude at most 52, impossible by the rational root test.

For nonidentity $P$ some $S_j$ is moved. Write $m=|S_j\setminus P^{-1}S_j|$ and $v=1_{S_j}-1_{P^{-1}S_j}$. The two signs each occur $m$ times, $1\le m\le24$. Among neighbors of the positive sites at least
$$
                       52m-\binom m2-m^2
$$
are adjacent to no negative site. Each positive pair costs at most one shared neighbor by girth, and so does each opposite pair. The same bound holds with the signs reversed. Consequently $Lv$ has at least $105m-3m^2\ge102$ nonzero entries. This is the discrepancy in the neighbor counts of the chosen marker between $x$ and $Px$, so the full readings differ there too.

One can avoid high-precision polynomial comparisons using $\eta=1-r$ and $c_j(x)=|L(x)\cap S_j|$. Put $B_0(x)=\sum_{j=1}^5\eta^j c_j(x)$. At the first differing digit the leading gap beats the tail, giving
$$
                  |B_0(x)-B_0(Px)|\ \ge\
                    \eta^5\left(1-\frac{52\eta}{1-\eta}\right)>2\cdot10^{-13}.
$$
This uses the rounded calibration, with $\eta=1-\cos(2\pi r/(80C))$. The readings break symmetries on a proposed exterior. No equation forces its matchings to preserve them.

Run `python3 -B moore.py | diff -u moore.out -` for the [finite counts](moore.out) and arithmetic bounds.
