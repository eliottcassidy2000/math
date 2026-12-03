# The 57 spare vertices as one ear and 27 source–sink pairs

Fix an embedding of a degree-57 Moore graph $G$ in the [3,307-site host](../moore57_oriented_supergraphs_20261202/HOSTS.md) and keep **all** core edges. Thus statements involving $G$ are **CONDITIONAL on its existence**. The spare branch has one head $b$ and 56 leaves $z_i$. Internally it is a star. Only the root $r$ is an old neighbor of $b$. A spare leaf $z_i$ meets the anchor leaf with label $i$ and all nonanchor core leaves whose label differs from $i$. It has exactly 3,081 possible old neighbors and misses 169 old vertices.

## The exact path-cover profile with girth five

**PROVED.** Among spanning subgraphs of this host that retain $G$ and have girth five, the greatest number of sites coverable by $k$ vertex-disjoint undirected paths, allowing singletons, is
$$
           \min\{3307,\ 3253+2k\},\qquad 1\le k\le3307.
$$
The greatest cycle length is 3,253. One fixed 2-connected subgraph realizes all these bounds. With a single orientation it also realizes them for directed cycles and paths. In particular at least 52 sites must be omitted for one path and at least 54 for one cycle. The smallest spanning path cover attainable in this class has **27** paths.

Each spare leaf can have at most one contact in the core. Two contacts would close a triangle or quadrangle with a core path of length at most two. Every spare leaf internal to a visiting path therefore uses its edge to $b$. At most two leaves can do that in a vertex-disjoint packing. At most $2k$ further leaves can be endpoints. Adding the core and $b$ gives the upper bound; the same argument with no endpoints applies to a cycle.

For equality take a [Hamiltonian cycle of the core](../moore57_oriented_supergraphs_20261202/ROUTING.md). Choose 28 pairwise vertex-disjoint cycle edges whose endpoints are all nonanchor leaves. There are only 114 other vertices (the root, heads and anchor leaves), so at least $3250-228=3022$ edges have two eligible endpoints. Greedy selection consumes at most three eligible cycle edges per choice. Assign the 56 different spare labels bijectively to the 56 selected endpoints so that each avoids its own label. Each endpoint forbids just one label, and the endpoints of every selected edge have different labels by the host rule. Hall's criterion follows: a set with at least two forbidden labels collectively accepts all 56; a set with a single forbidden label has size at most 55.

Keep the 56 assigned leaf-to-core contacts, all spare spokes and $rb$, with no other new edges. Every new cycle traverses a segment of the spare tree between core contacts. For two leaf contacts the segment from the core back to the core has length four, and its core endpoints are distinct. For a segment using the $rb$ contact the length is three, and its other core endpoint is a leaf at graph distance two from $r$. Two such excursions cannot occur in a simple cycle, since each uses $b$. Hence the girth remains five. The core is 2-connected by its spanning cycle. Adding the ear between two of its sites through two spare leaves and $b$ preserves 2-connectivity; each remaining leaf then lies on a two-edge ear between $b$ and its assigned core site. The edge $rb$ can be added last.

Orient the core cycle, and name the selected arcs $e_j=u_j\to v_j$ for $j=0,\ldots,27$. Write $a_0,b_0$ for the spare leaves assigned to $u_0,v_0$. For the traversal, use the ear $u_0\to a_0\to b\to b_0\to v_0$ in place of $e_0$. The actual edge $e_0$ stays in the graph. This gives a directed cycle on 3,253 sites. For $j>0$, the two leaves assigned to $v_j,u_j$ are $s_j,t_j$. Orient **all** incident arcs out of $s_j$ and into $t_j$. They are genuine sources and sinks of the entire digraph. Choose the directions of other edges arbitrarily, consistently with the cycle. For any nonempty $I\subseteq[27]$, cut the traversal at its arcs $e_j$ for $j\in I$. At each cut append $t_j$ after $u_j$ and prepend $s_j$ before $v_j$. This covers $3253+2|I|$ sites in $|I|$ directed paths. With all 27 cuts the cover spans. For larger $k$, split these paths further. Removing or restoring both leaves of a marked pair changes two sites and one component with all other directions fixed.

## Counting all maximum-edge girth-five extensions

**PROVED.** For a fixed labelled embedded core, any girth-five extension inside the host has at most 113 new edges, hence at most 92,738 in total. The only candidates are one edge $rb$, 56 spare spokes and at most one core contact per spare leaf. Adding an old core nonedge would close a triangle. At equality all these possibilities are used, and the 56 contacts must be distinct, since two leaves with the same contact would make a square through $b$. Conversely every admissible injection of the spare leaves into the core gives a girth-five extension, by the excursion argument above. The path-cover extremizer belongs to this class.

Put $q=56$. For a fixed $j$-set of spare labels, the number of old vertices all $j$ can contact is $b_j=q(q-j)+[j=1]$. This counts the $q$ ordinary nonanchor branches with $q-j$ available labels each, and the possible anchor. The number $A_k$ of injective contact assignments for a specified $k$-set of labels satisfies
$$
 A_0=1,\qquad A_k=\sum_{j=1}^k {k-1\choose j-1}(-1)^{j-1}(j-1)!\,b_j A_{k-j}.
$$
Indeed inclusion–exclusion on equality of chosen contacts groups together partitions of the label set, with a block of $j$ equal contacts weighted by $(-1)^{j-1}(j-1)!b_j$. The signed factor follows by summing signs of permutations with a prescribed cycle partition: for any assignment with a repeated contact the sum of signs over permutations preserving its fibers is zero. Isolate the block containing a fixed label to get the recurrence. Equivalently the answer is
$$
 q!\,[x^q](1+x)^{q^2}\exp\!\left(x-\frac{qx}{1+x}\right).
$$
This follows by exponentiating the block weights divided by $j!$ through degree $q$. For 56 labels it gives a 196-digit integer beginning $142038949757$, counting actual labelled host edge sets for the specified embedding.

## The endpoint permutation reads the cycles of the core

**PROVED.** Keep the orientation just constructed, including any chosen directions on the other core edges. For $I\ne\varnothing$ retain $G,b,a_0,b_0$ and precisely the pairs $(s_j,t_j)$ with $j\in I$. Its spanning covers by $|I|$ directed paths are in bijection with directed cycle covers of $G$ satisfying both conditions below.

- The cover uses the special arc $e_0$ and every $e_j$ with $j\in I$.
- Every cycle in the cover contains at least one of the arcs indexed by $I$.

There are exactly $|I|$ prescribed sources and $|I|$ prescribed sinks as path endpoints: each is forced and there are no endpoint places left. The two unmarked leaves $a_0,b_0$ must be internal. They force both used incidences at $b$, so every terminal uses its own core contact. Remove the terminals, contract the special ear to $e_0$, and restore all $e_j$ with $j\in I$. No restored $e_j$ was already used since $u_j$ ended a cut segment. This makes the asserted cycle cover. Conversely, cut all the active arcs, insert the special ear and attach the terminals. The second condition ensures that no disjoint closed cycle remains.

If the spanning paths go from $s_i$ to $t_{\pi(i)}$, restoring the cuts identifies exactly the cycles of the permutation $\pi$ with those of the core cover. For one pair the directed Hamilton-path count is exactly the number of core Hamiltonian cycles through $e_0,e_j$. With two pairs the crossed pairing counts Hamiltonian cycles through all three arcs; the straight pairing counts two-cycle covers with the two active arcs on different cycles. At any scale the one-cycle permutations count Hamiltonian cycles containing all the prescribed arcs. Deletion can thus measure marked cycle counts of a fixed oriented core, using actual vertices and edges of the host.

## In the full host each old path has many lifts

Here we allow the full set of host edges, including triangles and squares. Start with any ordered spanning path $P$ of the old core, of length 3,249. A spanning path of the host with the same endpoints and with old subsequence $P$ puts each new vertex in a gap of $P$. Every nonempty gap contains one spare leaf, or is the unique gap containing $b$. The latter has the form $x,z_i,b,z_j,y$ with $i\ne j$, or $r,b,z_i,y$, or $x,z_i,b,r$, where $x,y,r$ here denote old gap endpoints. A sole $b$ in a gap would require two different old neighbors. These exhaust the possibilities since no spare leaves are adjacent.

An exact count follows by choosing the special gap and its directed or undirected word, as appropriate. For each other gap $g=(x,y)$ write $A_{gi}=1$ when $x,z_i,y$ is an allowed word, and zero otherwise. If $J$ is the set of spare leaf labels still unused, the count for this choice is
$$
 [\prod_{i\in J} X_i]\ \prod_{g\ne g_*}\left(1+\sum_{i\in J} A_{gi}X_i\right).
$$
An empty gap retains its original arc. Sum over the possible oriented words in the distinguished gap. Splitting the path at a vertex splits the product into two factors, which can be combined recursively by summing over disjoint allocations of the spare labels. The identities of consumed labels prevent using the same physical leaf in two subcomponents.

There is a uniform quantitative consequence. Write $(a)_m=a(a-1)\cdots(a-m+1)$. For a given ordered $P$, choose any ordered pair of spare labels for the three-internal-vertex ear. At least $3249-2\cdot169=2911$ gaps accept the ear (the first leaf must meet the earlier endpoint and the last leaf the later endpoint). At least 2,911 gaps accept **each** remaining singleton leaf by the same bound. Assign them one at a time to different gaps. Every old ordered path therefore has at least $56\cdot55\,(2911)_{55}$ distinct spanning lifts with its same endpoints. In an orientation $D$ of the core, orient the new edges independently and fairly. Each lift needs 112 specified new directions. Therefore some single extension to the host has at least
$$
               h(D)\;56\cdot55\,(2911)_{55}\,2^{-112}>10^{160}h(D)
$$
such directed paths when $h(D)>0$. Distinct old paths have disjoint lifts. If $D$ has a designated source or sink, its new incident edges may be forced in the appropriate direction: this can only increase the survival probability of the counted paths. Extra edges on old vertices can also be oriented consistently.

There is a version with two **new** terminals. As the two marked spare leaves vary, a lift with those leaves as endpoints exists precisely when neither old endpoint is an old branch head. A branch head has no neighbor in the spare star. If both old endpoints are leaves, choose different compatible port labels; anchor endpoints each force their own distinct label, and nonanchor endpoints each accept 55 labels. For the other 54 leaves use the same internal construction. If an old endpoint is the root, route between the outer terminal and root via $b$, connect the other outer terminal directly, and deposit all 54 remaining leaves singly into different internal gaps. Orient the resulting word and make its two new endpoints a global source and sink.

More uniformly, for any fixed oriented Moore graph $D$ with $h(D)>0$, one may choose its embedding and two fixed spare leaves as global source and sink such that a single orientation extending $D$ carries at least
$$
 h(D)\frac{3022}{3250}\frac{54}{56}\,54\cdot53\,(2911)_{53}\,2^{-108}>10^{153}h(D)
$$
directed spanning lifts. Choose the root uniformly and the anchor uniformly among its heads. For any fixed old site the probability of being the root, a head or an anchor leaf is $114/3250$ by regularity and the unique branch containing a distance-two site. Thus a fraction at least $3022/3250$ in expectation of the old paths have two nonanchor leaf endpoints. For each such path, uniformly chosen distinct spare port labels are both compatible with probability at least $1-2/56$. Fix the two terminal directions deterministically. Among the remaining 54 leaves choose the two for the special ear and put the other 52 in different gaps. This requires 108 fresh random directions in addition to the two forced terminal contacts. Averaging over the embedding, port choices and orientations proves the claim. As in the earlier routing work, none of these extensions constructs the unknown Moore core.

Run the [finite control](host_ears_check.py) with Python 3. It exhausts the labelled path lifts of small specified controls, traces the marked cycle-cover bijection, and checks the packing construction with actual host edges.
