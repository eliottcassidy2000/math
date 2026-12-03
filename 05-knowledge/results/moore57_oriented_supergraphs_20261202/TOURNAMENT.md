# Reversing the Moore edges in a total order

**PROVED, conditional on a degree-57 Moore graph $G$.** Fix any total order on its 3,250 vertices. Orient each missing edge forward and each edge of $G$ backward, obtaining a tournament $T$. Count a directed Hamilton path once in its direction of traversal. Then $H(T)$ is odd and
$$
                   2^{20961}<H(T)<\tfrac9{10}\,2^{26853}.
$$
There is a selected order which is a Hamilton path of the complement and satisfies $2^{22308}<H(T)<2^{26725}$. Moreover **every order gives more than $2^{20957}$ distinct directed cycles of length 3,093**, counting cyclic rotations once. A spanning directed cycle exists for precisely the fraction $1-2/\binom{3249}{57}$ of all orders. None of these intervals asserts that every intermediate odd integer occurs.

The earlier lower exponents were 19,503 and 20,445. The upper estimates come from the previous scaled permanent bounds. On the original tournament their proofs use only the order, the Moore spectrum and the edge reversals. A complement Hamilton spine is needed to call the order a directed display path and to define the earlier marked mate. The ordinary bound applies also when two successive sites are a Moore edge. The vertices of $T$ here are the graph vertices themselves. A backward arc is defined relative to the supplied order; one directed arc by itself has no intransitivity. [Prior matching insertions and high-count order](../moore_fixed_order_spectra_20261124/GRID-INSERTIONS-AND-UNMARKED-ROWS.md) · [Uniform and selected upper estimates](../moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md) · [Odd-cycle formula and oddness](https://arxiv.org/abs/2307.05569)

## A chain-graph cut decides spanning cycles

If $A\to B$ is a directed separation in $T$, then for $a\in A$, its neighbors in $G$ on side $B$ are exactly the $B$ sites preceding $a$. Those sets are nested. Since $G$ has no square, every set other than a largest one has size at most one (a largest set of size at least two is unique). All singleton neighbor sets use the same $b$. Thus the crossing graph is covered by at most one vertex of each shore. This also covers an empty cut or a single star. If both shores have size at least two, removing the two covering vertices disconnects $G$.

A degree-57 Moore graph remains connected on deletion of any two vertices. For surviving $u,v$, pick a neighbor $w$ of $u$ distinct from $v$ and the erased sites, avoiding also neighbors of an erased site adjacent to $v$. Each erased site excludes at most one additional candidate because each pair has at most one common neighbor. The direct or unique two-step route from $w$ to $v$ then survives. Consequently every directed separation of $T$ has a singleton shore.

A source $v$ requires precisely $N_G(v)$ to precede it. A sink $u$ requires precisely $N_G(u)$ to follow it. They cannot coexist. Their ranks would be 58 and 3,193. If $u,v$ were adjacent the sink would have to precede the source. If nonadjacent their unique common neighbor would have to precede the source and follow the sink. Since the strong components of a tournament are totally ordered, the only two-component possibilities have one source or one sink and a strong 3,249-site remainder. Three or more components would force a cut with both parts of size at least two or a source and a sink. For each site there are $57!3192!$ orders making it a source, and the same number for a sink. These events are disjoint, giving failure probability $2/\binom{3249}{57}$. Camion's theorem identifies the strong orders with those having a spanning directed cycle. Every complement-spine order is strong, since an internal vertex of a directed path can be neither its tournament's source nor its sink. [Camion’s theorem on strong tournaments](https://doi.org/10.1016/j.disc.2007.12.042)

## Reusing a gap between alternating pairs

Divide the order into the first and last 1,625 sites, called left and right. Each crossing Moore edge supplies a block $R_i\to L_i$. A transition to block $j$ uses the nonedge $L_i\to R_j$. We inherit the following lower bound $M$ on the number of distinct size-$m=1547$ crossing matchings:
$$
 M=\left(\frac{22^{22}}{23^{21}}\right)^m
   \left(\frac{77^{77}}{78^{76}}\right)^{156}
   \frac{\alpha^{156}\beta}{(78!)^2},
\quad
 \alpha=\frac{156}{156-60.6},\quad x=\frac{60.6}{154},\quad
 \beta=1-x+x^2/2-x^3/6 .
$$
It is a bound for the underlying balanced graph cut and is independent of legal spine adjacency. For a choice of $r$ retained blocks, the inherited switching argument gives at least $r![(r-238)/(r-237)]^{52929}$ orders fitting a fixed Hamilton path on the original unmatched left vertices as prefix and one on the original unmatched right vertices as suffix. These paths exist by Rédei's theorem. This estimate allows the two extra incident spine reversals in the converse of the mate as well. [1547-edge matching certificate](../moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md#2-uniform-native-lower-bound-spread-the-auxiliary-deficit) · [Switching injection for forbidden transitions](../moore_fixed_order_spectra_20261124/DEGREE57-FACTORS.md)

Fix a counted matching. Protect the earliest $q$ of its **matched** left endpoints and the latest $q$ matched right endpoints. At least $L=m-2q$ matching edges avoid both protected sets. Choose a deterministic pool of $L$ such edges, and remove $k$ of them. The expected number of crossing Moore edges among the two sets of removed endpoints is at most
$$
                      \mu=k+56k(k-1)/(L-1).
$$
Each removed matching edge counts once, and each eligible off-diagonal contact needs both of its indices selected. Hence at least $1-\mu/(ck+1)$ of the choices have at most $ck$ such edges. Given the two removed sets of a favorable output, the number of possible completions of their matching is at most $(c!)^{k/c}$ by Brégman's inequality and concavity of $d\mapsto\log(d!)/d$ on positive integers. A zero degree gives zero completions. [Prior sparse-deletion proof](../moore_fixed_order_spectra_20261124/GRID-INSERTIONS-AND-UNMARKED-ROWS.md#retain-the-matching-in-the-completed-path)

In each internal gap after $L_i$ and before the next $R_j$, allow any number of additional left sites followed by any number of additional right sites.

1. Insert the removed left sites in increasing original order. In each gap following a protected left endpoint, the last current left site is earlier than the site being inserted. This holds even in a previously used gap, since all prior insertions were earlier. At most one of the $q$ protected endpoints has no following internal gap.
2. After all the left sites, insert the removed right sites in **decreasing** original order, always immediately before the first current right site in their chosen gap. In a gap preceding a protected right endpoint, that first right site is still later than the site being inserted, by the same induction. At most one protected endpoint lacks a preceding internal gap.
3. At either step the two required directed arcs are forward in the total order. Across the candidate gaps, the current left endpoints are distinct, the current right endpoints are distinct, and their shores are disjoint. A forbidden Moore neighbor of the new site therefore spoils at most one gap across **both** incident-arc tests. There are at most 57 such neighbors, plus at most two spine neighbors for the mate. At least $B=q-60$ choices survive at each of the $2k$ insertions.

Trimming the original 78-vertex prefix and suffix recovers the old unmatched sets. Every internal right-to-left transition is exactly one retained pair. These transitions recover their order, the singleton lists and the gap assigned to each inserted site. The remaining ambiguity is precisely the matching-completion multiplicity bounded above. Thus the old distinct-gap factor becomes $B^{2k}$, with no subtraction of previously used gaps. With $(q,k,c)=(370,561,40)$ the lower bound is
$$
 M\,r!\left(\frac{r-238}{r-237}\right)^{52929}
 \binom Lk\left(1-\frac{\mu}{ck+1}\right)
 \frac{B^{2k}}{(c!)^{k/c}}>2^{20961}.
$$

For the selected monotone satellite order, use the inherited edge-rooted grid of 3,136 sites with a crossing 28-regular bipartite graph, $m=1568$, and $M=(27^{27}/28^{26})^m$. Every satellite has only 55 Moore neighbors in this grid, so $B=q-58$ allows both mate changes and one missing internal gap. The off-diagonal degree in $\mu$ is 27 and the switching factor becomes $[(r-110)/(r-109)]^{27r+1}$. At $(q,k,c)=(352,703,23)$ the strict lower exponent is 22,308. Insertions preserve the original first and last blocks, hence the existing 114-site prefix construction lifts the bound to the selected full order. [Satellite matching and prefix construction](../moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md)

## More than $2^{20957}$ cycles at one prescribed length

In each of the counted size-1547 matchings, set aside the largest matched left site $z$ and its matched right endpoint $y$. Apply the same protected-pool deletion to the remaining $1546$ pairs. Arrange the $r=1546-k$ retained blocks around a directed circle. There are at least $(r-1)![(r-227)/(r-226)]^{52812-r}$ admissible orders. Indeed each block has at most 56 forbidden successors and predecessors among the other blocks. Across the full balanced cut there are at most $\lfloor 3250(57+8)/4\rfloor=52812$ edges by the least eigenvalue bound on its signed cut vector; the $r$ matched edges are unavailable as off-diagonal transitions. Introducing each forbidden transition and swapping its head with another block gives at least $r-3-4\cdot56=r-227$ good switches per bad circle, as in the inherited switching proof.

Insert $z$ in one gap following a left endpoint and preceding the next right one. It is later than every matched left endpoint, and its 57 graph neighbors spoil at most 57 distinct gaps. Keep this chosen gap untouched afterwards. On the other gaps apply the repeated-insertion proof, now with $B=q-58$ for the original tournament. Each resulting circular ordering covers all originally matched sites except $y$, hence has length $3093$. Its largest left site identifies $z$. Delete $z$ and read each right-to-left transition. These determine the retained blocks, their circular order and all insertion lists. The missing right site $y$ has at most 57 choices, being adjacent to $z$. The other completion ambiguity is bounded by $(c!)^{k/c}$ as before. Taking $(q,k,c)=(369,562,40)$ gives
$$
 M\,(r-1)!\left(\frac{r-227}{r-226}\right)^{52812-r}
 \frac{r-57}{57}\binom Lk\left(1-\frac{\mu}{ck+1}\right)
 \frac{B^{2k}}{(c!)^{k/c}}>2^{20957},\quad L=1546-2q.
$$
This holds even for an order with a source. In the ordinary Hamiltonian count each of these cycles contributes two via the single-cycle terms of the odd-cycle formula. [Grinberg–Stanley](https://arxiv.org/abs/2307.05569)

## Finite controls

**FINITE-EXACT.** Direct subset dynamic programming over all 120 orders of $C_5$ gives exactly $\{5,11,13,15\}$. For Petersen, the 30,240 orders up to permutation of the five ground labels give **4,291 distinct counts**, from **1,233** through **13,901** with gaps. Each extreme occurs at two of these order types. Only 720 order types fail strong connectivity, as predicted by the fraction $2/\binom{9}{3}=1/42$. With Petersen vertices the ten lexicographic pairs of $\{0,1,2,3,4\}$, position maps attaining the two extremes are $0136794852$ and $0125487369$ respectively. [Petersen automorphism quotient](../moore_mazur_contacts_20261129/PETERSEN.md)

Run `python3 -B completion_bounds.py` for the three exact lower-bound comparisons, using downward-rounded dyadic arithmetic. Compile [the small-order census](completion_orders.cpp) with `c++ -O3 -std=c++17 completion_orders.cpp -o /tmp/moore-completion-orders` and run the binary. Each DP entry counts paths on a subset ending at a specified last site.
