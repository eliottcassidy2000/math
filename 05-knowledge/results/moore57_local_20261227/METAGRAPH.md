# Chan–Pak as a forest test and the legal lifts of a pentagon

**PROVED equivalences.** At each order, a single determinant test on a tournament metagraph detects a prescribed positive height. One version needs only the incidence quotient by a maximal free relabelling group. A smaller version uses the usual merged classes and a weighted tree of one-comparison reversals. Both use individual incidences. Neither requires a table of Hamiltonian-path totals. The assertion of coverage for every admissible target remains **OPEN**.

**PROVED switching theorem.** A directed pentagon switch on a tournament lifts through the five bracketings of four inputs. The graph of actual shortest directed-triangle schedules is always a hexagon, octagon or decagon. Contracting the commuting steps recovers Mac Lane's pentagon.

## The two orders and the two holes

A tournament orients every unordered pair of distinct vertices, without ties. Use the ordinary convention that reversing all comparisons gives its converse. Write $h(T)$ symbolically for the number of directed spanning paths. Adding a universal source forces it to be first and preserves the remaining path exactly. Therefore the all-order spectra restricted to odd sizes and to even sizes coincide. The [all-order exclusions, THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) apply to both.

A parity that **does** distinguish 7 and 21 is the parity of the number of odd directed cycles, counted up to rotation. In the [positive odd-cycle packing formula](../chanpak_21_latin_row_transport_20261209/README.md), a packing of $j$ disjoint cycles carries weight $2^j$. Modulo four, only the empty packing and single cycles survive. Thus 7 would require odd cycle count and 21 even. Multiplying by three via adjoining a directed triangle as a subsequent component switches that parity. It supplies no inverse move for excising a triangle from a strong tournament. The two mathematical obligations differ. Seven is prime. At 21, the only nontrivial factorization through strong components would already require 7, leaving an independent strong-core case.

## The incidence graph

Start with the [labelled complement metagraph](../session25_spectrum_wiring_20261021/SYNTHESIS.md#3-all-order-labelled-odd-girth) at $n\ge3$. A line from $T$ keeps a directed spanning spine fixed and reverses every other comparison. In the labelled graph the agreements of the two endpoints are exactly that spine. Form a flag for each end of each line, keeping its member vertex. Erase the pairing between the two flags of a line, leaving only the edges from flags to their members. The result is a forest of stars. Pairing data can be forgotten for this test. The multiplicities of individual flags cannot.

Let a subgroup $P\le S_n$ act by relabelling. Use the quotient of this incidence forest, with one edge per orbit of flags. If $P$ is a 2-group, its action on the member vertices is free. Indeed a nonidentity permutation of 2-power order has an involutive power, and an involution interchanges a pair and reverses its comparison. Thus each flag orbit over a member orbit meets any specified member in exactly one flag. The forest still has one star per member orbit. This construction does not require counting orbits of paths at a node.

Conversely any relabelling group acting freely on **all** tournaments must be a 2-group. Otherwise an element of odd prime order acts on unordered pairs without ever interchanging the endpoints of a stabilized pair. Orient one representative of each orbit and translate, obtaining a fixed tournament. The largest compression by this free-action method is therefore $2^{v_2(n!)}$. It can be realized by splitting the labels into blocks of the distinct powers of two in the binary expansion of $n$, and permitting all recursive swaps of the two children in a complete binary tree on each block. A block of size $2^j$ contributes $2^{2^j-1}$ from its internal nodes, giving $2^{n-s_2(n)}$ overall, the full 2-part of $n!$ by summing the floors $\lfloor n/2^i\rfloor$ for $i\ge1$.

Let $A_n$ be the adjacency of this quotient forest. For any positive integer $q$,
$$
 \boxed{ \det(\sqrt q\,I-A_n)=0
 \quad\Longleftrightarrow\quad
 \text{some order-}n\text{ tournament realizes }q. }
$$
Indeed in the determinant only fixed points and pairwise disjoint transpositions survive. At most one transposition per star is possible. In block form, the equivalent **integer** test uses its member-to-flag incidence $B$ and the matrix
$$
 \begin{pmatrix}qI&B\\B^t&I\end{pmatrix}.
$$
Eliminating a flag gives a unit subtraction at its member. Thus a kernel vector exists precisely when the transpositions at some star balance the prescribed fixed-point weight. The correspondence to the original paths follows from freeness at the member. No field reduction or congruence test is being substituted for singularity over the rationals.

There is a direct contraction interpretation. With member value $x_v$ and flag values $y_f$, update each $y_f$ to $-x_v$ and then $x_v$ to $-q^{-1}\sum_{f\sim v} y_f$ using the updated flags. On each individual member coordinate this is strict contraction below the target, identity at the target and expansion above it. The presence of expanding components prevents the single global operator norm from detecting an intermediate height. The test uses an exact fixed direction.

## Descending all the way to merged nodes

Use now the ordinary [merged metagraph with its parallel lines](../metagraph_parity_views_20261203/README.md). These are the literal fixed-spine tiling lines, before identifying mirror lines. Keep two flags at a loop. A single additional tree on these same nodes suffices. For the auxiliary adjacency let $a_{uv}$ count individual arcs of a representative of $u$ whose reversal gives a tournament of merged class $v$. This number is independent of the representative, including choice of converse. The underlying graph is connected since all labelled orientations are connected by single reversals. Retain just a spanning tree rooted at the transitive node and its two directional weights per edge.

For a vertex $v$ let $\alpha_v$ be the product of the forward weights along its root path, $\beta_v$ that of the backward weights. Both are one at the root. Let $B$ be member-to-flag incidence from the **merged tiling lines**, and use the corresponding diagonal matrices of weights. The prescribed target $q$ occurs at order $n$ exactly when
$$
 \boxed{\det
 \begin{pmatrix}
     q\,\operatorname{diag}(\alpha)&\operatorname{diag}(\beta) B\\
     B^t&I
 \end{pmatrix}=0.}
$$
This matrix uses no vertex labels, automorphism orders, marked Hamiltonian paths or node path totals. It needs the two layers of the metagraph just specified. A bare unweighted simple graph loses that information.

To prove the test, let $m_v$ denote the number of labelled orientations in the merged orbit. Counting single reversals in both directions gives $m_u a_{uv}=m_v a_{vu}$. The transitive orbit has size $n!$, so $m_v/n!=\alpha_v/\beta_v$, independently of the tree. Count pairs consisting of a labelled orientation from this orbit and one of its directed spanning spines. Each incident fixed-spine flag has exactly $n!$ lifts, one for each assignment of labels to positions. Consequently if $d_v$ denotes the number of flags, $n!d_v=m_v h(T)$ for any representative. The determinant cancels at the member exactly when $q\alpha_v=d_v\beta_v$. This also explains why equating a merged node's degree to the desired number would fail.

The [ordinal atom reduction](../atomic_symmetry_descent_20261117/ATOMS.md) and known small witnesses reduce the missing assertion to the two target families $p,7p$ for primes $p\ge11$. For each such $q$ fix the **single size**
$$
 N(q)=1+\max\{j\ge0:5^j\le q^3\}.
$$
Indeed a realization must have exactly one nonsingleton strong component by atomicity, and the [Busch lower bound used in the six-site reduction](../chanpak_21_latin_row_transport_20261209/README.md) bounds its order by $N(q)$. All remaining singletons may be discarded and an arbitrary number of sources inserted. Thus Chan–Pak is exactly the assertion that these two sequences of forest matrices are singular at their indicated sizes. Rounding each size up to the next even order, or each to the next odd order, gives two more individually equivalent versions. Constructing all nodes at these logarithmic orders is still expensive. Nothing here forces the kernel to exist.


## A pentagon acquires one, three or five commuting steps

Consider a directed rim $0\to1\to2\to3\to4\to0$ inside **any tournament**. The five chords have arbitrary orientations. One [pentagon switch](../moore3250_pentagon_score_fibers_20261201/README.md) reverses only the rim. Suppose instead that each permitted step reverses a currently directed triangle. Every step preserves the labelled scores. The following construction may temporarily change chords outside a prescribed sparse Moore support. If that support alone must remain mutable, it contains no triangle, and the intermediate steps are unavailable.

**Shortest schedules.** At least three triangle reversals are needed. One triangle cannot give the rim, and an even number of triangles flips an even number of edges in net parity. Three steps are possible on every triangulation of the pentagon. Orient the boundary of each face in the cyclic order of the rim. Each interior diagonal is demanded in opposite directions by its two faces. Give precedence to the face whose demand matches its initial direction. The precedence graph is an orientation of a three-vertex path, so a linear extension exists. Each chosen face is then a directed triangle at the moment of the reversal. Boundary edges are reversed exactly once and each diagonal twice.

These are **all** shortest schedules, even if the ambient tournament is much larger. Three triangles use nine edge occurrences. Each triangle contains at least one nonrim edge, and those edges must occur evenly. Thus at least four occurrences are nonrim and only four are available. The five rim edges each occur once. Two triangles use two rim edges each and are ears, each with one chord. The third uses the remaining rim edge and the two chords, because every nonrim edge must cancel and one edge cannot occur four times among three triangles. This is a triangulation. In particular a reversal sequence of that length cannot use a vertex outside the pentagon.

**The graph of schedules.** Keep the three steps ordered. Allow two local changes, either commuting adjacent edge-disjoint faces, or replacing two consecutive faces filling a quadrilateral by the two faces of the other triangulation in their legal order. The latter move is always possible. The four boundary edges are correctly oriented at the start of the two-step segment, and the new diagonal chooses which of its two new faces goes first. Both orders of factorization reverse that boundary and restore the chosen diagonal.

On a given triangulation the middle face of the dual path either lies between the ears in precedence, giving a single schedule, or is a source or a sink, giving two schedules related by a commutation. Each incident diagonal change is available in exactly one schedule for this triangulation, since its two faces must be consecutive. The two schedules, when present, therefore split a vertex of the ordinary five-triangulation cycle into an edge. Contracting all commuting edges gives the [Mac Lane pentagon on four factors](../mac_lane_tournament_comparisons_20261208/README.md), identifying bracketings with triangulations by designating a base edge. Four successive boundary arcs are the inputs, and the fifth is the reversed output. The two routes around the contracted pentagon have the same net switch. Keeping the order before contraction records the extra comparisons.

Write $b_i=1$ when $i\to i+2$ modulo five. In the triangulation fanning from $i$, the middle face has vertices $i,i+2,i+3$. It is a source or sink precisely when $b_i=b_{i+3}$. Thus the schedule graph is
$$
 C_{5+k},\qquad k=\#\{i:b_i=b_{i+3}\}.
$$
An odd cyclic binary word has an even number of changes. Consequently $k=1,3,5$, giving $C_6,C_8,C_{10}$. There are respectively $2\binom54=10$, $2\binom52=20$, $2\binom50=2$ chord assignments. A literal five-cycle of schedules is impossible. Coherence requires the commutations to be identified.

**FINITE-EXACT controls.** Run `python3 -B check_metagraph.py | diff -u check_metagraph.out -`. The [checker](check_metagraph.py) tests all $10^3$ ordered triangle triples and the 32 chord orientations. Separately it tests single-comparison transport on all merged tournament classes of orders three through six, using relabellings and arc reversals only. No total number of Hamiltonian paths is computed for any node. [Output](check_metagraph.out).

