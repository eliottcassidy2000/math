# Two-site supports, the Kuratowski graphs, and Petersen face choices

## What changes along the two figurate axes

With $m$ labels and $k$ indistinguishable entries, the simplex number $S_k(m)=\binom{m+k-1}{k}$ counts every multiset. Exactly $\binom ms\binom{k-1}{s-1}$ use $s$ labels. Keeping the first two support sizes gives

$$
m+(k-1)\binom m2=P_{k+1}(m),
$$

the $(k+1)$-gonal number. At $k=2$ both axes give triangular numbers. Increasing $k$ on the polygonal axis adds multiplicities on the same pairs. Increasing $k$ on the simplex axis admits larger supports. The first missing term is $\binom m3\binom{k-1}{2}$ when both $m,k\ge3$. [Figurate support filtration, §3](../../../03-artifacts/drafts/figurate-two-axes-macmini-S109.md)

The actual two-site supports on five labels are the edges of the 4-simplex skeleton $K_5$. Reading their *disjointness* gives $KG(5,2)$, the Petersen graph. Reading one choice from each of two separate three-label alphabets gives the nine edges of $K_{3,3}$. Its disjointness relation requires different rows and different columns. The three diagonal cells already form a triangle in that relation. These operations remember which labels were used. A figurate number by itself remembers only how many choices were made.

Both Kuratowski graphs can be recovered from the same Petersen graph. Mark the pair $\{a,b\}$ and delete it. With $U$ the remaining three labels, the pairs $\{a,i\}$ and $\{b,i\}$ for $i\in U$ give two shores. Distinct indices give direct cross edges. The diagonal from $\{a,i\}$ to $\{b,i\}$ is subdivided by $U\setminus\{i\}$. Suppressing those three degree-two vertices gives $K_{3,3}$. Alternatively, use the usual two pentagons and contract the five matching spokes between them. The two remaining edge steps on the five contracted sites are $\pm1$ and $\pm2$, giving $K_5$. This marks how to recover the axes from a common object. The graph minors have no summand or smooth-dimension labels of their own. [THM-4701, Kuratowski graphs and Petersen](../../../01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md) · [Earlier explicit minors](../petersen_kuratowski_flow_triangles_20261128/README.md)

There is an integral version. The $K_5$ circulation lattice is $\bigwedge^2 I_5$ of rank six, by contracting oriented edges of $\bigwedge^2\mathbb Z^5$ with the sum functional. The bipartite analogue is $I_a\otimes I_b$, of rank $(a-1)(b-1)$, since the margins vanish. In particular $K_{3,3}$ has circulation rank four, and $K_{3,19}$ gives rank 36 on 57 edges. For $K_{a,b}$ the two rotations of the sites act on the same integral lattice as the two rotations of a Brieskorn–Pham Milnor fibre. This extends the rectangular axis to all five specified degrees. [Previous flow lattice proof](../pollock_gauss_circle_gap_spectrum_20261129/KURATOWSKI-RANK-36.md) · [Integral extension](HOMOLOGY.md)

## How many supports in a Moore representation can be short?

A simple diameter-two Moore graph of degree $d\ge2$ has $d^2+1$ vertices. Adjacent vertices have no common neighbor, and nonadjacent distinct vertices have exactly one. Represent each vertex $u$ by a set $B_u$ so that adjacent sets are disjoint and nonadjacent sets meet in exactly one site. The neighborhood sets $B_u=N(u)$ always work. The repo already proves that the minimum maximum set size is $d$ for $d\ge4$, whereas Petersen uses size two. Degree two at diameter two gives $C_5$, realizable by the two-endpoint supports of a pentagon. At general diameter the degree-two Moore graphs are all the odd cycles. For degree three and diameter at least two the only Moore graph is Petersen. Degree seven gives Hoffman–Singleton at diameter two. Existence at degree 57 is open. [Prior optimal-width proof](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) · [Moore degree and diameter classifications](../moore_degree_condensation_fermat_voltage_20261206/README.md)

**PROVED.** Suppose $d\ge5$ and all $|B_u|\le d$. Every support has size $d$ or $d-1$. At most two have size $d-1$, and if two occur their vertices are adjacent. In particular, at least 48 of the 50 Hoffman–Singleton vertices need seven sites in every such representation. At least 3,248 of 3,250 vertices need 57 sites in the conditional degree-57 case. Existence of a representation attaining two short supports remains open here.

For an edge $uv$, exactly $(d-1)^2$ other vertices are nonadjacent to both endpoints. Each determines a cell of $B_u\times B_v$ by its two intersection sites. Distinct vertices cannot occupy the same cell, since their supports would meet twice. Thus $|B_u||B_v|\ge(d-1)^2$, and the upper bound $d$ at the other endpoint forces $|B_u|\ge d-1$.

Fix a site $a\in B_u$, and let $r_a$ count all supports containing it. Each of the other $r_a-1$ such supports belongs to a vertex nonadjacent to $u$. Among the $d$ neighbors of $u$, exactly one is also its neighbor. Hence that other support meets the supports of precisely $d-1$ neighbors of $u$. At a fixed neighbor $v$, at most $|B_v|$ supports through $a$ can meet $B_v$, since each cell in $\{a\}\times B_v$ can be used at most once. Consequently $(r_a-1)(d-1)\le d^2$, giving $r_a\le d+2$.

Suppose two short supports meet at $a$. Their two vertices are nonadjacent. Apart from them, exactly $d^2-2d$ vertices are nonadjacent to both, by the unique common neighbor. At most $(d-2)^2$ of these meet the two supports away from $a$, by the same cell injection. All others contain $a$, forcing $r_a\ge2+d^2-2d-(d-2)^2=2d-2$. This exceeds $d+2$ for $d\ge5$. Hence short supports are pairwise disjoint, and their vertices form a clique in a triangle-free graph.

## Which six of the twelve Petersen pentagons form a surface?

The incoming mainline gives two different fillings. The six pentagons through one Petersen vertex form a contractible complex. Filling all twelve produces a wedge of six 2-spheres. The existing conic model identifies the two hemi-dodecahedral embeddings. Here is a local criterion for those embeddings and the exact cost of changing their faces. [Incoming rooted pentagon fillings](../moore_pentagon_fillings_smooth_simplex_20261208/README.md) · [Earlier conic and spinor-norm description](../pythagorean_form_conic_graphs_rp_margin_20261018.md)

**PROVED.** On the labeled Petersen graph exactly two subsets of its twelve pentagons give closed surfaces by filling each chosen simple pentagon once. Both surfaces are projective planes. Among all other choices of six pentagons at least eight of the thirty possible corners fail the surface condition. Eight is attained.

A corner consists of an unordered pair of incident edges. The link of a vertex of degree three is a circle exactly when each of its three corners occurs once (each individual face passes through a vertex at most once). Every corner lies in two pentagons, by the rooted-branch matching with $d-1=2$. Alternatively, after fixing the two neighbors at the corner, pair their two remaining neighbors using the unique common-neighbor law. So form a graph $J$ on the twelve pentagons with one edge for each shared corner. Two different pentagons cannot share a path of three edges, because completing its endpoints takes their unique common neighbor. If two shared corners are nonconsecutive on a pentagon, they cover all five vertices and a second pentagon containing them would coincide with the first: the induced pentagon has no chord. Thus $J$ is simple and 5-regular.

One hemi-dodecahedral face system selects exactly one pentagon at every corner, and the complementary six then do the same. This partitions $J$ into two shores of six. A 5-regular bipartite graph on those shores is $K_{6,6}$ minus a perfect matching, hence connected. Its only two proper binary colorings give exactly the two surface choices. Each has Euler characteristic $10-15+6=1$, hence is a projective plane.

Fix six candidate faces and one of the valid choices. Let $a$ be the number removed from that choice, which equals the number added from its opposite. Use the nearer valid choice so $0\le a\le3$. Write $s$ for the number of missing matching edges of $J$ with both endpoints flipped. A corner becomes defective exactly when one endpoint in $J$ changes membership. The $2a$ flipped vertices induce $a^2-s$ edges. The number of defective corners is therefore

$$
10a-2(a^2-s)=2a(5-a)+2s.
$$

For a nontrivial change this is at least eight. Swapping a pair joined in $J$ realizes equality. Exactly four corners become absent and four become doubled in such a swap, since six pentagons keep the total number of corner incidences equal to thirty. This is one concrete difference between a collection of prime cycles of the correct size and one that actually closes to a surface.
