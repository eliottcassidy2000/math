# Which pentagons can have an odd number of even partners?

**CONDITIONAL on a degree-57 Moore graph.** At one vertex $v$, label each of the 89,376 pentagons through $v$ by the number of disjoint pentagons with which it induces an orientation-even graph. Reduce each number modulo two. The resulting word of 89,376 bits satisfies **4,731 independent binary linear constraints**. There is a direct geometric reason. Its support on the physical leaf edges is a mod-two sum of six-cycles, each using three branches twice.

## Constructing the word

Take the full two-level radial tree at $v$. Its 57 branch heads each have 56 leaves. Between each pair of branches is a perfect matching. Each edge $e$ of this leaf graph $L$ closes a unique pentagon $C_e$ with the tree. The [rooted gluing theorem](../moore_even_graph_gluing_20261202/README.md) identifies this basis and proves the automorphism sign formula for arbitrary sets of retained matchings. The [three-branch transport theorem](../moore_mobius_prime_packets_20261124/README.md#local-multiplicities-must-fit-one-common-graph) identifies Petersen subgraphs at $v$ with six-cycles on three leaf branches.

By the [even-partner census](TILES.md), the bit on $e$ equals $f(C_e)\bmod2$, where $f$ counts the induced Petersen subgraphs containing $C_e$. Each Petersen through $v$ contributes its six physical leaf edges once. They form a six-cycle using two edges from each of three interfaces. Conversely, any Petersen contributing to $f(C_e)$ contains $v$ and contributes exactly in this way. Therefore the support word is the mod-two sum of the edge indicators of precisely these six-cycles. In particular:

* at each of the 3,192 leaves, an even number of incident pentagons have an odd even-partner count;
* in each of the 1,596 interbranch matchings, an even number of its 56 pentagons do;
* retaining the associated leaf edges and the full radial tree gives a support whose **root-preserving** automorphisms all have positive orientation character. Orient the tree outward and each matching according to the same order on branch labels. An inverted pair reverses an even number of retained edges.

The first property is ordinary even vertex degree in the selected leaf graph. The third property concerns edge reversal by automorphisms of the marked assembly. They arise from the same Petersen incidences and concern different graphs and different predicates.

## Exactly how many independent checks?

Write $p:L\to K_{57}$ for the map taking each leaf to its branch, and $p_*$ for summation of binary edge weights in each interface. The first two checks say exactly that the word lies in
$$
    \ker\big(p_*:Z_1(L;\mathbb F_2)\longrightarrow Z_1(K_{57};\mathbb F_2)\big),
$$
where $Z_1$ is the space of edge sets of even degree. This map is onto for any valid degree-57 chart.

To see this, let $X$ be the adjacency of $L$ and $D$ the block-diagonal matrix of all-ones blocks on the branches. The integer route identity $X^2+X=56I+J-D$ holds, since two leaves in one branch already have a common branch head, whereas leaves in distinct branches use the direct edge or a middle leaf. On branch-constant vectors $X$ acts as the adjacency of $K_{57}$. On the orthogonal subspace of vectors summing to zero on each branch its eigenvalues are 7 and $-8$. The top eigenvalue 56 is simple, so $L$ is connected. [Earlier integral obstruction on centered modules](../moore57_switching_flags_20261124/TRANSPORT.md)

Suppose a binary weight $b_{ij}$ on the base edges annihilates the image of $p_*$. Its pullback sums to zero on every cycle of $L$. Integration along paths then gives signs $u_x$ on physical leaves with $u_y=(-1)^{b_{ij}}u_x$ across the $ij$ matching. The branch means of $u$ obey the same sign relations, since all matchings are perfect. If one mean is nonzero, all are and their signs exhibit $b$ as a base cut. If all means vanish, the 57 vectors obtained by restricting $u$ to one branch each span an $X$-invariant real subspace in the centered part. In this basis the action has zero diagonal and signed off-diagonal entries. If $r$ of its eigenvalues are 7, its trace gives $15r=8\cdot57$, impossible. Thus the only annihilating weights are base cuts. Cuts are precisely the annihilator of the full base cycle space (integrate along paths again), proving surjectivity.

The two cycle dimensions are $89,376-3,192+1=86,185$ and $1,596-57+1=1,540$. The joint kernel thus has dimension **84,645** and codimension **4,731** in the physical edge space. This rank counts the independent checks just displayed. Realizability still requires actual three-branch six-cycles and mutually compatible integer counts.

**FINITE-EXACT controls.** In Hoffman–Singleton the corresponding image dimension is 15 and the kernel dimension is 70. All 126 physical leaf bits at each root are one because $f=5$ throughout. In Petersen the leaf graph is a six-cycle above a triangle. Its one binary cycle traverses every base edge twice, giving image dimension zero; surjectivity really does need the degree-specific argument. Here $f=1$. Both known graphs therefore agree with the word from Petersen incidences. Their literal numbers of even partners per base are respectively 605 and one. Run the [binary row-reduction and six-cycle replay](votes_check.py) with `python3 -B votes_check.py`.
