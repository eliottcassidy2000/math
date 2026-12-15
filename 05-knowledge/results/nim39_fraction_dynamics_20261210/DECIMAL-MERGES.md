# Reversible last letters, and exactly what has to cross a cut

**PROVED.** In a four-way report whose first bit is XOR, last-letter reversibility leaves exactly one free Boolean function. If every split must merge from its two child reports, the normalized possibilities reduce to two, the relative sheet rule and the decimal carry. For a specified interaction graph one can still merge exactly. The extra number of bits at any subtree is an affine rank over $\mathbf F_2$.

For a quadratic correction on the edges of the five Platonic graphs the optimal peak costs, in order tetrahedron, cube, octahedron, dodecahedron, icosahedron, are **0, 1, 0, 4, 2**. Any optimal tree for the dodecahedron has to encounter a face together with its five external neighbors. This is a statement about the graph correction defined below. It makes no geometric claim that the original marked cover has twenty independent slots.

## A local test before the count

For any deterministic report with four possible values on words of $n$ letters from a four-letter alphabet, fix position $j$ and a context $c$ of the other $n-1$ letters. Let $m_v(c)$ count completions with report $v$. Conditional on that context, the number of **ordered distinct** completions with equal reports is
$$
             \sum_v m_v(c)(m_v(c)-1)=\sum_v(m_v(c)-1)^2.
$$
Consequently the average of the right side vanishes for each position exactly when every one-letter test is bijective, provided every context has positive mass. Averaging the counts **inside** the square instead would let the report of just the first letter pass. This is the finite four-letter version of keeping the conditional variance in [THM-2519, last-digit collision drift](../../../01-canon/theorems/THM-2519-last-digit-collision-drift-and-k13-dirichlet-boundary.md). The thirteen-branch setting of that result is separate.

Write each letter $d_i=x_i+2y_i$ with bits $x_i,y_i$ and take $X=\bigoplus x_i$, $Y=\bigoplus y_i$. If the report is $(X,H)$ then the local test at every position is equivalent to
$$
                  H=Y+g(x_1,\ldots,x_n)                         \tag{1}
$$
with addition now over $\mathbf F_2$. Indeed the two choices with given $x_j$ must toggle $H$ on flipping $y_j$. Thus $H+Y$ is independent of every $y_j$. Conversely (1) first recovers $x_j$ from $X$, then $y_j$ from $H$. The first-bit assumption matters. An arbitrary four-valued report need not present any prescribed bit in this way.

Normalize by insisting on zero for the all-unchanged word and the given letter when it is alone. Then $g(0)=g(e_i)=0$. For **every** such $g$ one obtains an involution of words preserving all low bits and the occupied sites. In a fixed order let $g_j$ evaluate $g$ with low bits after $j$ replaced by zero. Replace
$$
                   y_j\longmapsto y_j+g_j+g_{j-1}.
$$
This is its own inverse and only changes a site with $x_j=1$. Telescoping gives the desired correction simultaneously at all zero-padded prefixes. Thus on any allowed family of supports with colors free, every such report has the same distribution as the ordinary relative report. A guard can forbid a letter, so actual bijectivity on four choices still requires all four to be legal.

The signed placement counts matter separately. The [tournament realization](DECIMAL-JOINS.md) has unequal multiplicities per color, so this permutation of the underlying letters need not preserve decorated counts.

## Which reports actually factor through the signed endpoints?

If (1) depends only on the three absolute parities of color counts, compare a word containing two first moves with the one obtained by deleting both, meaning setting those slots to unchanged. Their parities and $Y$ agree. Taking all other low ones to be first moves shows that deleting any two ones from $x$ leaves $g$ fixed. Repetition and normalization give $g=0$. Hence **only the relative XOR** among normalized reports (1) descends through the signed endpoints. The [product ending](DECIMAL-SHEETS.md) needs an extra intersection even though it passes every local test.

For symmetric $g$ write $L=\sum x_i$ in ordinary integers. There is a unique expansion
$$
               g(L)=\bigoplus_{k=2}^n c_k\binom Lk\bmod2,\qquad
               c_k=\bigoplus_{j\subseteq_{\rm bit} k}g(j).
$$
In characteristic two $(1+t)^L$ factors as $\prod_{a:L_a=1}(1+t^{2^a})$. Thus the binomial matrix is the subset sum on bit masks, which squares to the identity since a proper Boolean interval has even size. This identifies the exact higher interactions, including the decimal term $c_2=1$ alone. For a finite expansion used at **arbitrary** lengths with highest nonzero $c_d$, the least period is $2^{1+\lfloor\log_2 d\rfloor}$. Indeed this is a period by the bit formula. Shifting by half of it changes the sum by a nonzero binomial polynomial with leading index $d-2^{\lfloor\log_2 d\rfloor}$, by multiplying by $1+t^{2^{\lfloor\log_2 d\rfloor}}$. Every smaller possible least period would divide that half. A machine reporting the correction at every step therefore needs exactly that many states. Distinct residues of $L$ must be distinguished by some future run of ones, and counting modulo the period suffices.

## When a recursive count can forget its tree

For any subset use the report on that subset with all other sites unchanged. For a split $S=A\sqcup B$, suppose the two child reports alone determine the parent. At fixed low vectors either high report can be freely varied. Thus the discrepancy
$$
                   g(x_A,x_B)+g(x_A,0)+g(0,x_B)
$$
can only depend on $X_A,X_B$. It vanishes when either vector is zero, hence when either low parity is zero. Its only possible form is $\epsilon X_AX_B$ for a bit $\epsilon$. Conversely this suffices for the merge.

* On a **fixed binary tree**, iterating gives $g=\sum_{i<j}\epsilon_{\mathrm{lca}(i,j)}x_ix_j$, with the coefficient at the least common ancestor. Each node places either all or none of the cross edges. These are exactly the graphs recursively built by disjoint union and complete join. This uses the hierarchy of [the earlier least-common-ancestor and Petersen discussion](../fixed_twists_conductors_reverse_potential_20261025/lca/LCA_AND_PETERSEN_MERGES.md) with an explicit binary operation.
* If **all splits** work, applying the preceding calculation to one tree gives a quadratic function. Isolating each leaf shows that all coefficients incident with it must be equal. By symmetry of each pair all coefficients are the same. For $n\ge2$ the answers are $g=0$ and $g=\binom L2\bmod2$. Both work under every bracketing. These are exactly addition in the Klein group and in the four decimal units via powers of 3.
* The first obstruction to allowing a change of bracketing occurs at three letters. A tree with just the edge $12$ works by combining leaves 1 and 2 first. The cut $1\mid23$ cannot tell which of 2 and 3 supplied a single low one.

## Exact cost for an arbitrary graph

Use a simple graph $G$ on the named slots and set $g=\sum_{ij\in E(G)}x_ix_j$, each edge counted once. There are no orientation or tie conventions. This is a graph of interactions, distinct from a graph forbidding adjacent moves. On a guard that forbids both endpoints of every edge the correction would always vanish.

A subtree on $S$ must send its normalized pair $(X_S,Y_S+g_S)$ and may send additional bits to its parent. There is no feedback. Require exact computation at the root for all letters. Write $M_S$ for the adjacency matrix from $S$ to the outside. The **minimum number of extra bits**, attained at every subtree simultaneously, is
$$
              w(S)=\operatorname{rank}_{\mathbf F_2}[\,\mathbf1\mid M_S\,]-1 .
$$
At given parity $X_S$ the vector $M_S^\top x_S$ ranges over exactly $2^{w(S)}$ values, by the rank of the joint linear map. Fix the second report bit too, which is possible independently using a high bit in $S$. Any two distinct boundary vectors differ at some outside vertex. A single low one there distinguishes the two target reports. Hence these states cannot be merged, even by nonlinear encoding.

For the converse, store coordinates for the boundary vector given the parity. At a merge add the two child vectors restricted to the exterior. The internal cross term $x_A^\top M_{A,B}x_B$ is also determined. The child vectors supply both $M_{A,B}^\top x_A$ and $M_{A,B}x_B$. Choose any solution for $x_A$ from the former and pair it with the latter. The ambiguity lies in the left kernel. This proves sufficiency recursively.

In particular, at a root split with no further costs the cross matrix must be constant. More generally $w(S)$ is the affine dimension of the outside-neighborhood rows. Adding every cross edge, or complementing the entire graph, translates these rows and preserves the cost.

## Petersen, a closed knight tour and the five solids

**PROVED.** The Petersen graph needs exactly two extra bits at peak. Use its presentation on disjoint pairs from $\{0,1,2,3,4\}$. Any binary tree first exceeding two leaves has a subtree of size three or four. For any two vertices, at least four *other* vertices distinguish their neighborhoods. Adjacent vertices have no common neighbor and nonadjacent ones have one. Thus at these subtree sizes all exterior rows are distinct, giving affine dimension at least two. For the upper bound, first split off $01,02,12$, then split off $03,04,34$ from the remaining seven, and group the remaining $13,14,23,24$ into two pairs. On the seven the three exterior coordinates have weight one or three, so their sum is one. On the four, the sum of the four exterior rows is zero since each exterior vertex is adjacent to zero or two of the four. Thus both widths are at most two. All smaller subtrees have at most three leaves.

**PROVED.** A cycle of length at least 13 also has optimum two. Intervals have at most two boundary vertices on the inside, hence width at most two. Any binary tree has a subtree with size between one third and two thirds of its leaves, by descending through a largest child until first at most two thirds remain. Both sides have at least five vertices. If there were only two distinct exterior rows, at least one would be zero since each nonzero row can occur at most twice. With only one nonzero pattern, the cut graph would be complete bipartite on its incident vertices. A cycle separating two parts of size at least two has two disjoint cut edges, and a complete bipartite graph containing them would give a four-cycle. This proves the lower bound. Thus a **closed knight tour on 64 squares**, using just the tour edges as interactions, has cost two. The [63 actual probes](KNIGHT.md) recover a different target, the chess-line parities from an anchored path.

**FINITE-EXACT.** Label the vertices and count unordered-child rooted full binary trees. For each nonempty subset calculate the least possible peak
$$
 b(S)=\max\left(w(S),\min_{\varnothing\ne A\subsetneq S}
                 \max(b(A),b(S\setminus A))\right)
$$
with singletons zero. At the optimum root budget count **all** fitting trees by multiplying child counts, summing once per unordered split and assigning zero to any subset above budget. A child need not itself optimize. The programs use exact binary rank.

| Graph | Peak extra bits | Attaining trees |
|---|---:|---:|
| $K_5$ | 0 | 105 |
| $K_{3,3}$ | 0 | 9 |
| Four-vertex path | 1 | 15 |
| Pentagon | 1 | 15 |
| Petersen | 2 | 104,625 |
| Tetrahedron | 0 | 15 |
| Cube | 1 | 135 |
| Octahedron | 0 | 3 |
| Dodecahedron | 4 | 98,693,908,110,000 |
| Icosahedron | 2 | 1,063,125 |

The dodecahedral search uses all $2^{20}-1$ nonempty subsets. Budget three cannot reach any subtree larger than four leaves. At budget four no subtree of sizes 7 through 9 or 11 through 13 is attainable, and exactly twelve ten-sets are attainable. A first node exceeding six has at most twelve leaves, forcing one of the ten-sets. They have a direct description. Take a pentagonal face and its five neighbors outside the face. The crossing edges form a ten-cycle, with the five vertices of the face having zero exterior row. The other five rows sum to zero, so the width is at most four, and splitting into two fives finishes that subtree. Its five interior vertices identify the original face. This gives twelve distinct ten-sets and hence accounts for them all. The complement is the analogous set at the opposite face. The dual icosahedron has smaller peak, so this storage requirement is sensitive to which side of the polyhedron supplies the letters.

Run **python3 -B decimal_merges.py** for graphs through twelve vertices and the [four-ending tests](DECIMAL-TESTS.md). For the dodecahedron run

~~~sh
c++ -std=c++17 -O3 decimal_dodecahedron.cpp -o /tmp/decimal-dodeca
/tmp/decimal-dodeca
~~~

The latter program counts at budgets three and four directly. The total number of trees before imposing any budget is $37!!<2^{73}$, within its unsigned 128-bit accumulators.
