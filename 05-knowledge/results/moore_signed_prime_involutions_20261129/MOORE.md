# What the pentagons determine about prime cycles in a Moore double cover

**CONDITIONAL on existence of the degree-57 Moore graph.** Its diameter is two, its order is 3,250 and its girth is five. In every signed two-sheeted covering, the returns of the pentagons through any one root determine the returns of all primitive cycles. Among covers in which any odd cycle returns to its original sheet, the smallest possible number of base pentagons doing so is **3,136**. A connected, non-bipartite Ramanujan cover would need **at least 23,887,236 and at most 34,207,164** out of 58,094,400 pentagons to return on the original sheet.

The involution here exchanges sheets of the cover. On projection it induces the identity on the base. Ishida's preprint proves that a hypothetical degree-57 base has no involutory automorphism. A nontrivial action of an Atkin–Lehner involution on that base would contradict this constraint. The two-character decomposition survives on the cover. [Ishida, Theorem 1.1](https://arxiv.org/abs/2606.29183v2) · [Earlier repository correction](../moore_merged_count_addresses_20261124/INVOLUTION-CORRECTION.md) · [Degree-57 existence status and diameter-two tree](https://arxiv.org/abs/2610.04815)

## Root pentagons determine the entire sign character

Let $G$ be a degree-$d$ Moore graph of diameter two. Take an undirected edge signing $s_e\in\{+1,-1\}$. A negative edge exchanges the sheets and a positive one preserves them. A walk has return sign $\chi_s(C)=\prod_{e\in C}s_e$ with multiplicity. Switching at vertices changes the names of the two sheets there and preserves the sign of every closed walk. Cover classes here are taken **over the labelled base**, with sheet renamings permitted. Ordinary Ihara primes are primitive cyclically non-backtracking closed walks up to cyclic rotation. The reverse orientation counts separately. A prime of length $h$ and positive return has two primitive lifts of length $h$. A negative return gives one of length $2h$, because two circuits are first needed to return on the starting sheet. Projection onto the primitive base word rules out any shorter period. Each orientation has the same sign as its reversal. [Stark–Terras on coverings and graph Artin L-functions](https://www.sciencedirect.com/science/article/pii/S0001870800919170) · [Prior three-step sheet return](../moore_two_sheet_returns_and_collatz_20261129/README.md)

From a fixed root $x$ the first and second distance layers form a tree of radius two when only parent edges are kept. Every remaining edge joins leaves in distinct branches, by the unique common neighbor of nonadjacent vertices and the absence of triangles. Adding such an edge gives a pentagon through $x$. Conversely a pentagon through $x$ uses exactly one such edge. These are the fundamental cycles of the tree and give a basis of the binary cycle space. Switching makes the whole tree positive, after which each remaining edge sign is read by its own pentagon. Equally, one can switch the tree to all negative.

Write $n=d^2+1$, $E=nd/2$, and $r=E-n+1=d(d-1)^2/2$. There are $r$ independent pentagon measurements at each root and $P=nr/5$ unoriented pentagons in all. If all rooted returns are negative, the signing is equivalent to all negative. This is precisely the bipartite parity double, in which a walk switches sheets according to its length modulo two. If all are positive, the cover splits as two copies of the base. Every other signing has both signs among the pentagons at **each** root. At degree 57, $(E,r,P)=(92{,}625,89{,}376,58{,}094{,}400)$. These claims concern all graph primes, including repeated-vertex walks. In the Petersen graph there is a simple nine-cycle and there are 240 oriented primitive cycles of length eleven, all with repeated vertices since the order is ten. An integer-prime length and graph primitivity answer different questions. [Scalar and marked prime-cycle conventions](../prime_cycles_gauss_chanpak_20261129/README.md)

## The four smallest positive return counts

Let $w$ count positive pentagons and write the signing as the all-negative signing with a set $F$ of edges flipped. Then $w$ counts the pentagons meeting $F$ oddly. Let $a$ be the smallest $|F|$ after switching. With the tree at $x$ made all negative, the support size equals the number $w_x$ of positive pentagons at $x$. Thus $a\le w_x$ at every root and $na\le5w$.

Every three-edge path belongs to exactly one pentagon. Its endpoints are distinct and nonadjacent by girth, and the common neighbor completing the path is unique. Consequently each pair of incident edges is on $d-1$ pentagons and each single edge is on $K=(d-1)^2$. Two disjoint edges in a pentagon must be joined by an additional edge between their endpoint sets. There can be at most one such edge by girth five, and the resulting three-edge path has a unique completion. Thus disjoint edges occur together at most once.

For any support of size $a$, sum the pointwise inequality $\mathbf1_{t\ {\rm odd}}\ge t-2\binom t2$ over pentagons meeting the support in $t$ edges. This gives
$$
 w\ \ge\ aK-2\binom a2(d-1).
$$
For $d=57$ and $w\le2K$, the root bound gives $a\le9$. For $3\le a\le9$ the displayed lower bound exceeds $2K$. Hence every class through this cutoff has a representative with zero, one or two flipped edges. Distinct such supports give distinct classes, since their nonempty symmetric difference has at most four edges and the same lower bound gives positive weight. Exact counts follow.

| Support relative to the parity double | Positive base pentagons $w$ | Labelled-base switching classes |
|---|---:|---:|
| Empty | 0 | 1 |
| One edge | 3,136 | 92,625 |
| Two incident edges | 6,160 | 5,187,000 |
| Two disjoint edges on a common pentagon | 6,270 | 290,472,000 |
| Two disjoint edges on no common pentagon | 6,272 | 3,993,990,000 |

There are $n\binom d2$ incident pairs and $5P$ disjoint pairs with a common pentagon. Subtract these from $\binom E2$ for the last entry. Positivity of each count shows attainability on every hypothetical base. The coefficient in the oriented primitive length-five census of the cover is $4w$, from two directions and two split lifts per positive unmarked pentagon. The table also gives the upper tail on replacing $w$ by $P-w$ via negating all edge signs.

## A necessary pentagon range for graph RH

The adjacency identity $A^2+A=(d-1)I+J$ follows by counting common neighbors. At $d=57$ the base nontrivial eigenvalues are $7,-8$ (multiplicities 1,729 and 1,520), both within $2\sqrt{56}$. Thus the base and its connected bipartite parity double would satisfy graph RH. In a different connected double the ordinary adjacency decomposes into the old block $A$ and the signed adjacency $A_s$. This double is non-bipartite by the rooted pentagon criterion. All eigenvalues of $A_s$ therefore need modulus at most $2\sqrt{56}$ for graph RH. [Ihara–Bass criterion for regular graphs](https://math.dartmouth.edu/~colloq/s03/2003-June-05_1053717081.pdf)

Put $q=d-1$ and take the uniform empirical eigenvalue measure of $Y=A_s/\sqrt q$. Its moments satisfy
$$
 m_1=m_3=0,\quad m_2=d/q=:h,\quad m_4-m_2^2=h,\quad
 m_5=\frac{10(2w-P)}{n q^{5/2}} .
$$
Length-four closed walks necessarily backtrack, giving $d(2d-1)$ per vertex with positive sign. Every length-five closed walk is a pentagon and has ten rooted orientations. If all normalized eigenvalues lie in $[-2,2]$, integrate $(2-y)[y^2-h+b y+b h/2]^2\ge0$. The resulting bound is
$$
 m_5\le 2h-2bh+b^2(2h-h^2/2).
$$
Take $b=2/(4-h)$ and reflect $y\mapsto-y$ for the other inequality. Hence $|m_5|\le 2h(3-h)/(4-h)$. At $d=57$ this bounds $|2w-P|$ by less than $10{,}319{,}931$. Each edge occurs on an even number of pentagons, so summing parity of intersections with $F$ gives even $w$. The exact necessary window is therefore
$$
 23{,}887{,}236\le w\le34{,}207{,}164
$$
for this moment test. In particular every one- or two-edge perturbation in the table yields a connected cover failing graph RH. The positive-return fraction alone does not establish the adjacency norm bound.

## Which sign averages are exact?

Fix the base and sample uniformly from its $2^r$ labelled-base switching classes. A primitive walk of odd length has a nonzero binary edge vector, hence its return sign is exactly fair. Two distinct pentagons yield independent signs. In particular $w$ has mean $P/2$ and variance $P/4$. The root pentagons are jointly independent, while the $P$ global signs have only $r$ bits available. Two longer primes with the same binary edge vector always have identical signs in this experiment.

There is also a fixed-cover statement for $d\ge3$. Write $S=A_s$. If $s$ is neither exceptional class, each root $x$ lies on a negative pentagon. Telescoping the signed differences around one such pentagon gives $4f(x)^2\le 5\sum_{uv\in C}(f(u)-s_{uv}f(v))^2$. Summing over vertices, an edge appears in at most $5K$ chosen pentagons with root. The resulting quadratic form gives $\lambda_{\max}(S)\le d-4/(25K)$. Apply the same argument to $-s$ using a positive pentagon at each root to obtain the same bound on $-\lambda_{\min}(S)$.

By the signed Ihara–Bass determinant formula, the signed non-backtracking transfer eigenvalues, besides $\pm1$, satisfy $z^2-\lambda z+q=0$ over eigenvalues $\lambda$ of $S$. Their moduli are bounded by some $\theta<q$, with $\theta\ge\sqrt q$, because $|\lambda|<q+1$. Its trace at length $j$ sums the signs of all rooted cyclically reduced walks and has size $O_G(\theta^j)$. Removing proper powers costs $O_G(q^{j/2})$, by summing the rooted counts over lengths at most $j/2$. Dividing by $j$ gives an excess of positive over negative **oriented, primitive** classes of size $O_G(\theta^j/j)$ at each length $j$. The unsigned count is asymptotic to $q^j/j$ by the same determinant argument applied to the connected non-bipartite base. Hence the positive fraction tends to $1/2$ exponentially. The parity double instead has constant sign $(-1)^j$ at each length. This gives both a graph sign-distribution theorem and its exact exceptions. It does not estimate ranks of elliptic twists or frequencies of prime outputs in an affine orbit.

**FINITE-EXACT controls.** Run [moore.py](moore.py) with Python 3, also in optimized mode. It enumerates pentagons and separately constructs their root bases on $C_5$, the Petersen graph and the Hoffman–Singleton graph. It computes the pentagon counts directly on all 64 two-lifts of Petersen up to base switching, obtaining weights $0,4,6,8,12$ with multiplicities $1,15,32,15,1$. It also checks the degree-57 arithmetic and the square-root cutoff with integer rounding. No degree-57 graph is assumed to be available to the checker.
