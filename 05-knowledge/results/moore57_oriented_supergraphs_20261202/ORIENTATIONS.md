# Some orientations carry more than $4.91\cdot10^{100}$ spanning paths

**PROVED, conditional only on existence of the degree-57 Moore graph.** Fix any such graph $G$ and orient its 92,625 edges individually. Write $h(D)$ for the number of *ordered* directed spanning paths, and $M(G)=\max_D h(D)$. Then
\[
  \min_D h(D)=0,\qquad 1,2,3,4,5\text{ are attainable},\qquad
  4.91\cdot10^{100}<M(G)<5.5\cdot10^{3450}.
\]
The [five-head construction](FIVE.md) proves all five positive small totals using a 15-vertex induced subgraph. Here the lower bound is attained as an inequality by some single orientation. The entire integer spectrum between these bounds remains **OPEN**. The bare graphs $C_5$ and Petersen already have different patterns of gaps. The [routing proof](ROUTING.md) establishes Hamiltonicity of the undirected support and provides the starting point for counting. Earlier work gave a [3,138-vertex path](../moore57_graph_spine_tiles_20261124/moore57-hamilton-path.md). The [Brouwer–Haemers sufficient condition](https://research.tilburguniversity.edu/files/959851/2008-28.pdf) requires, in this integral strongly regular case, $-s\le\mu+1$ and gives no conclusion at $s=-8$, $\mu=1$.

Zero follows by orienting all incident edges away from each of two nonadjacent vertices, creating two sources. For one path, choose an undirected spanning path and orient every edge forward in its vertex order. The only possible spanning word is the chosen order. This last construction characterizes traceability of any support via attainability of one. The Moore routing here supplies the requisite path.

The same routing puts **every edge on a Hamilton cycle**. Choose its first endpoint as root, so its other endpoint is a head. Rotating the starting branch of a circular order conjugates its seam permutation and leaves the cycle-count parity fixed. For odd cycle count put the designated head at position 0 of the chord splice. For even cycle count put it at one of the last two heads of the split-and-isolate construction below. The splice includes the required root spoke. Thus each adjacent pair also occurs as the endpoints of an undirected spanning path. [Physical cycle splices](ROUTING.md)

## A directed count of exactly two

Choose two branches $X,Y$ to remove from the cyclic routing. Call the 55 surviving heads' circular order $B,\ldots,A$. Index the 56 routes of the matching composition $A\to X\to Y\to B$ by their slot $s$ in $X$. Write $a_s,b_s$ for their endpoint **leaves** in $A,B$. The direct matching $A\to B$ sends $a_p$ to $b_{Q(p)}$ for a permutation $Q$ without fixed points: a fixed point would close a quadrangle on four distinct branches.

Select $p$ and $q=Q(p)$ as follows. Remove the heads of $X,Y$ and the two $X$–$Y$ matched pairs indexed by $p,q$. These six vertices induce a 6-cycle $C$: each leaf is incident with its own head and its matching partner, and the two heads are nonadjacent. The root sees precisely the opposite heads of this cycle. Across the special boundary $A\to B$, use all 54 remaining three-edge routes and the direct edge $a_p b_q$. Formally complete the matching by the ghost $a_q b_p$. Relative to the original composition the new seam interchanges precisely $p,q$. The permutation $Q$ gives at least 28 distinct unordered pairs, even if it consists entirely of transpositions. Composing their different transpositions with the fixed ordinary matchings gives different full monodromies, so at most one choice gives the identity. Choose any other one.

Use $b_p$ as the **fixed physical entry vacancy** at $B$. At the last boundary the vacant track must then leave $A$ at $a_q$, so the ghost is never used. There are 55 real heads to route. The nonidentity monodromy has $c\le55$ cycles. Merge all $c-1$ other cycles into the distinguished one with star transpositions. For odd $c$, pad this to 54 moves with repeated pairs and use the last move to isolate the vacancy. The result is one circuit through the entire residual graph except the root. Cut its incoming spoke at any head and prepend the root, giving a spanning path of $G-C$ starting at the root. For even $c\le54$, pad to 53 moves, then split and isolate on the final two heads as in the next section. These consecutive heads lie on different circuits. Their boundary is ordinary. Cut the incoming spoke of the first head and outgoing spoke of the second and join their leaves across the unused horizontal edge. This connects the two circuits into a single path with head endpoints. Prepend the root. In both cases each of the 54 physical three-edge runs is used once.

Orient $C$ cyclically, orient every edge of $G-C$ forward in this residual path order, and point all crossing edges from $C$ into $G-C$. Every directed spanning path must visit all six cycle vertices first, then the entire residual order starting at the root. Its exit from the cycle can be either of the two heads. There is exactly one cyclic traversal ending at each. This proves attainability of two for **every** hypothesized support. The same proof applies at degree seven with six slots and five surviving heads.

The [physical replay](two_path_gate.py) constructs both directed words for 350 choices of root and order in the actual Hoffman–Singleton graph. It also verifies all 54 detours, the fixed vacancy, the special seam, and the residual path on 56 degree-57 synthetic charts spanning both monodromy parities, including a direct seam whose permutation is a product of 28 transpositions.

## Counting branch routings in one orientation

Fix a root and a directed circular order of its 57 branches. Mark an initial vacant slot in the first branch. The 57 transitions of the [vacancy construction](ROUTING.md) are transpositions $(*,x)$ with one of the 55 other tokens $x$. The current permutation is the initial seam permutation composed on the right with the switches already performed. Its cycles with the vacancy removed give the physical directed circuits when the final permutation fixes $*$. A head inserted by a switch lies on the circuit containing the corresponding token $x$.

Let $c$ count cycles of the initial seam permutation on 56 slots. If $c$ is odd, use 56 switches to reach one 56-cycle. Exactly one further switch splits off the vacancy as a singleton, leaving one physical circuit. If $c$ is even, use 55 switches to reach one 56-cycle. Among the 55 choices of the next switch, 54 leave the cycle containing the vacancy of size at least two. Use the last switch to isolate the vacancy. This leaves two physical circuits. The penultimate chosen token is on the first split-off circuit, and the final chosen token is on the other one. Both circuits contain heads.

Here is a finite lower bound on the number of successful words, uniform in the seam permutation. For $m=56$ let $B_t(c)$ bound below the number of length-$t$ words leading from any permutation with $c$ cycles to one cycle. Put $B_0(c)=[c=1]$. A distinguished cycle of length $\ell$ offers $\ell-1$ splitting and $m-\ell$ merging transpositions. At $c=1$ every choice splits. At $c\ge2$ the two extreme possible lengths are 1 and $m-c+1$. Taking the minimum of the affine expression at these endpoints gives
\[
\begin{aligned}
B_{t+1}(1)&=55 B_t(2),\\
B_{t+1}(c)&=\min\{55B_t(c-1),\ (c-1)B_t(c-1)+(56-c)B_t(c+1)\}.
\end{aligned}
\]
Interpret $B_t(57)=0$. The two finite minima are $L_e=54\min_{c\ \mathrm{even}}B_{55}(c)=54\cdot55!$, attained at $c=56$, and $L_o=\min_{c\ \mathrm{odd}}B_{56}(c)$ attained at $c=55$, with $L_o>6.75\cdot10^{75}$. The factors 54 and 1 count the finishing choices above. These are guarantees for counts, with no claim of optimality over seam types.

Sample an orientation by making three independent choices. Orient all 56 leaf matching edges between a given pair of branches coherently by a fair quotient arc. At each head choose 28 incoming and 28 outgoing leaf spokes uniformly. Orient the 57 root spokes by independent fair coins. Every prescribed circular order has probability $2^{-57}$ of agreeing on all its consecutive matchings. Each prescribed ordered bounce through a head has probability
\[
 a=\frac{28\cdot28}{56\cdot55}=\frac{14}{55}.
\]
A single required leaf spoke at a head has probability $1/2$.

For a one-circuit word, choose any of the 57 heads. According to the direction of its root spoke, cut the incoming edge there and prepend the root, or cut the outgoing edge and append the root. Only one leaf spoke at that head must agree. Thus the expected number of directed spanning paths from this word, conditional on horizontal agreement, is at least $57a^{56}/2$.

For a two-circuit word, choose one head from each circuit. There are at least $1\cdot56$ unordered choices. For an ordered pair $(i,j)$, finish the first circuit at $i$, pass through the root, and begin the second circuit at $j$. This requires two root directions, a single leaf spoke at each chosen head, and a prescribed bounce at each other head. Both orders together give expectation $a^{55}/8$ for each unordered pair.

All counted directed paths are distinct in any fixed orientation. They retain exactly 55 horizontal edges on each of the 57 successive branch boundaries. Their directions recover the full circular order. The missing edge on each matching recovers its vacancy, hence every switch. The placement of the root identifies the selected head or ordered head pair. Starting the circular order at one fixed branch removes cyclic duplication. Consequently
\[
 M(G)\ge\left\lceil \frac{56!}{2^{57}}
 \min\left\{L_o\frac{57}{2}a^{56},\ L_e\frac{56}{8}a^{55}\right\}\right\rceil
 >4.91\cdot10^{100}.
\]
The same reasoning counts a subset of the paths present. Unused edges can contribute additional spanning paths.

## A finite upper bound for every orientation

Let $r_v$ be the outdegree in $D$ and set $f(r)=(r!)^{1/r}$ for $r>0$, $f(0)=0$. For each possible last vertex $t$, replace its row of the directed adjacency matrix by ones. Each spanning path ending at $t$ now supplies a distinct permutation supported by this matrix, using the new successor from $t$ to the first vertex. The permanent also allows several cycles. The [Brégman permanent inequality](https://doi.org/10.1006/JCTA.1996.2727) bounds the resulting sum by
\[
 h(D)\le f(3250)\sum_t\prod_{v\ne t} f(r_v).
\]
If a nonterminal row is zero its contribution vanishes. On integers $0,\ldots,57$, $f$ is nonnegative, increasing and discretely concave. The replay certifies every needed second difference by enclosing each root between consecutive multiples of $10^{-6}$ using integer powers. Replacing outdegrees $(u,v)$ with $(u+1,v-1)$ for $v-u\ge2$ weakly increases both their sum of $f$-values and their product, since the smaller value receives a larger increment. In the displayed elementary symmetric sum, terms omitting neither member use their product, and terms omitting exactly one use their sum. Since the mean outdegree is $57/2$, balancing gives
\[
 h(D)\le 1625 f(3250)\big[f(28)f(29)\big]^{1624}\big[f(28)+f(29)\big]
 <5.5\cdot10^{3450}.
\]

## Two exact readings of the sparse range

For even order, every directed spanning word determines a perfect matching $M$ from arcs in odd positions. Contract its directed matched pairs $p=(p^-,p^+)$ with $p^-\to p^+$, keeping the two endpoint roles. Form the digraph $L_M$ on pairs with arc $p\to q$ exactly when $p^+\to q^-$ is present in $D$. Expansion and contraction of words are inverse, yielding
\[
                              h(D)=\sum_{M\text{ perfect}} h(L_M).
\]
The sum ranges over perfect matchings of the undirected support. Girth five ensures there is at most one original edge between two pairs. The underlying unmarked quotient alone discards the endpoint choices needed by this identity. [Other restrictions on the degree-57 matching quotient](../berggren_sixth_moore_deletions_20261202/CONSTRUCTION.md)

For any graph, let $\mathcal W$ be its ordered undirected spanning words. Two words are compatible if they never demand opposing orientations of the same edge. Sets of pairwise compatible words are jointly orientable because the constraints are individual edge signs. If $m=|E|$ and $E(Q)$ is the union of edges demanded by words in $Q$, then the exact orientation spectrum is encoded by
\[
  \sum_{D} z^{h(D)}
   = \sum_{Q\subseteq\mathcal W\ \mathrm{compatible}}
           2^{m-|E(Q)|}(z-1)^{|Q|}.
\]
Expand $z^{h(D)}=(1+(z-1))^{h(D)}$ and interchange the sums. In particular, the maximum is exactly the maximum size of a compatible set of words, and a fair independent orientation has mean $|\mathcal W|/2^{n-1}$. The distribution records arbitrary gaps.

**FINITE-EXACT.** On $C_5$, its 32 orientations give totals $0,1,5$ with multiplicities $20,10,2$. On Petersen, all 32,768 orientations yield precisely the eight consecutive totals $0,1,\ldots,7$, with multiplicities $26480,2880,1200,800,480,48,640,240$. There are 120 undirected Petersen spanning paths up to reversal. The census enumerates every ordered spanning word on the support, then fills its unconstrained edge directions. [Integer replay for the censuses, word recurrence and degree bounds](orientation_check.py)
