# When two paths in the same class must encode the same Moore graph

**PROVED.** In a size-3,251 tournament, suppose two Hamiltonian paths each decode a degree-57 Moore graph. If their lists of consecutive directed arcs have a common subsequence of length at least **3,147**, the two decoded graphs are isomorphic. The isomorphism extends the given identification on those arcs. Hence different possible Moore graphs inside one tournament class must differ by **at least 104 arc deletions from each list** before a common subsequence is obtained. This is a restriction on collisions between graph types. Paths encoding the same graph may be arbitrarily far apart as far as this test is concerned.

A path $p_0,\ldots,p_n$ marks its $n$ consecutive arcs as the sites of the decoded graph. Between its $i$th and $j$th arcs ($i<j$) the graph bit is one exactly when $p_{j+1}\to p_i$. Thus an ordered subsequence of the actual marked arcs determines its entire induced graph board. The same physical subsequence in two paths gives the same labelled survivor graph. The order condition matters: reversing which arc is read first queries a different pair of tournament sites. [Two-tiling convention](../moore_diagonal_tiling_atlas_20261203/README.md)

The common subsequence is sufficient but discards some usable information. Take *all* $m$ physically shared path arcs. For two whose relative order is reversed, compare the two decoder bits. For shared arcs $(a,b)$ and $(c,d)$ these bits test $d\to a$ and $b\to c$ respectively. Connect that pair only if the two bits differ. If a minimum vertex cover of this conflict graph has size $t$, deleting its $t$ arcs gives an identical labelled induced board on $m-t$ sites, even if their relative orders disagree. Thus distinct degree-57 graph types in one class require $3250-m+t\ge104$. This is computable from two markings before one tries to exhibit a graph isomorphism.

## Reconstructing a graph from its surviving adjacency matrix

Let a diameter-two Moore graph have degree $d\ge3$ and order $d^2+1$. If $k\le d$, a private contact recovers one erased vertex at a time as in the [paired-deletion proof](../moore3307_paired_ears_20261203/CORE.md). Here is a larger sufficient range:
$$
           b=2d-k\ge4,\qquad b^2>2d.
$$
Given the **labelled induced graph** on the survivors, the entire original graph is uniquely reconstructible up to permuting the erased sites. This gives 10 erasures for Hoffman–Singleton and 103 for degree 57. We prove the statement for $k>d$, continuing to use the private-contact rule when the number of remaining erasures decreases.

Let $X$ be the unknown erased set and $S$ the survivors. Each $s\in S$ has observable deficiency $f_s=d-\deg_S(s)$. Its unknown erased neighbors make a set $B_s\subseteq X$ of size $f_s$. Two different $B_s,B_t$ intersect exactly when $s,t$ are nonadjacent and have no common neighbor in $S$. This follows from girth five and diameter two. Thus all pairwise intersections are observable as yes/no bits. If $f_s=1$, the missing vertex's entire footprint consists of $s$ and all its intersecting partners. Restore it with precisely those surviving neighbors and repeat.

Suppose no deficiency equals one. The vertices of deficiency two now name edges of a hidden simple graph on $X$. It is simple since two erased sites share at most one neighbor. The observable intersection graph of those edges is its line graph. Any four pairwise intersecting distinct two-element sets share a site: a triangle of edges without a common endpoint admits no fourth edge intersecting all three. Consequently any maximal clique of size at least four in this line graph consists of all deficiency-two contacts of a single erased site $r$. If its size $L_r$ is **greater than every deficiency**, we can reconstruct the complete footprint of $r$. A surviving vertex outside the clique that touches $r$ intersects all its members. Without touching $r$, it would have to touch all $L_r$ distinct opposite endpoints, more than its deficiency permits.

## Why an identifiable footprint always exists in the stated range

Write $e=k-d-1$, $h_r=|N(r)\cap X|$ and $F=\max_{s\in S} f_s$. For each erased $r$, count each other erased vertex by its edge to $r$ or its unique common neighbor with $r$. Subtract the number of surviving neighbors of $r$ to get
$$
 \sum_{s\in S\cap N(r)}(f_s-2)=e-\sum_{t\in X\cap N(r)}(h_t-1).
$$
All left summands are nonnegative. Each surviving neighbor outside the deficiency-two footprint costs at least one. Take an erased vertex of minimum internal degree $h$. Its footprint therefore satisfies
$$
 L_r\ge d-h-e+h(h-1)=b+1+h(h-2)\ge b.
$$
If $F<b$, this already gives the needed clique of size at least four.

If $F\ge b$, choose a surviving $x$ with $f_x=F$. Its $F$ erased neighbors are pairwise nonadjacent and their internal neighbor sets are disjoint, since any two already share $x$. Some $r\in B_x$ thus satisfies $h_r\le\lfloor k/F\rfloor-1\le b-3$. The last inequality uses $k=2d-b<b(b-1)$. The one large contact $x$ consumes $F-2$ units on the left side of the identity, though it costs only one contact in counting $L_r$. Hence
$$
                  L_r\ge d-h_r-e+(F-3)=F+b-2-h_r>F.
$$
This constructs the required clique in both cases. Adjoin the vertex with its recovered footprint. Repeating this operation is legitimate because $k$ decreases, $b$ increases, and the observed graph after each operation is again the full induced survivor graph. This proves the reconstruction and the common-arc theorem.

**A sharp small boundary.** In Petersen, erase the four two-subsets containing a fixed symbol from its Kneser presentation. The six survivors induce three disjoint edges. Their automorphism group has order 48, whereas the stabilizer of the erased set acts as the order-24 permutations of the four other symbols. There are exactly two possible extensions of this specific labelled survivor graph up to renaming the lost sites: the four erased sites form an independent set because their six survivors all have deficiency two, and therefore all twelve degrees on the erased side lead to the survivors. Also, every erased independent four-set is such a symbol star, and every 10-vertex Moore graph of degree three is Petersen. The two extensions are isomorphic when survivor labels are forgotten. This obstructs a universal four-erasure recovery fixing the survivors. The prior private-contact rule guarantees three. [Hoffman–Singleton and Petersen controls](overlap_check.py)

For degrees seven and 57 there is also a labelled obstruction after $2(d-1)$ erasures. Take nonadjacent $u,v$ and erase the symmetric difference of their neighborhoods. The two survivors become indistinguishable in the surviving adjacency graph, with the same single remaining neighbor. Swapping their labels there cannot extend to an automorphism of the original Moore graph. Each erased neighbor of $u$ has just one neighbor in the opposite private neighborhood (the degree-three route matching), none on its own shore, and at least $d-2$ neighbors fixed by such an extension. Two fixed neighbors already fix their unique common neighbor. The erased sites would therefore be fixed individually, contradicting the swap at $u,v$. Thus the universal thresholds for reconstruction **fixing the survivor labels** lie in $[10,11]$ and $[103,111]$ at degrees seven and 57 respectively, conditional at 57. This obstruction uses two labellings of the same graph and supplies no pair of nonisomorphic Moore graphs.

The finite control reconstructs Petersen after all 175 nonempty erasure sets of sizes through three, and Hoffman–Singleton in 500 specified trials through ten. An additional eight-erasure Hoffman–Singleton configuration has no private contacts at all; its first star is recovered by the line-graph rule, and private contacts then restore the other seven.

## If only the cyclic triples of a damaged ordered completion are observed

This corollary uses the **unshifted** tournament on the original graph sites, with Moore edges backward in a given order. In this observer one can erase **any 99 sites** and recover the underlying graph from just the order of the survivors and their labelled cyclic triples. It uses a different input from the common-arc result on the shifted two-tiling lift.

The [propagation theorem](../moore57_oriented_supergraphs_20261202/RECONSTRUCTION.md) leaves components of at most three sites for $k\le107$. Mark the set $W$ of survivors with at most 32 known Moore neighbors. Each has at least 23 erased neighbors, because at most two incident adjacencies are unresolved. Five marked sites would have at least $5\cdot23-10=105$ erased neighbors in their union. Hence $|W|\le4$. An unmarked site has at most 24 erased neighbors. For an undecided nonedge $u,v$ outside $W$, its 56 internally disjoint three-edge graph paths lose at most 48 to erasures, four to $W$, and one to a third site in their unresolved component. A remaining path with both internal vertices outside the component is detectable by the [three-edge cyclic-triple test](../moore3307_paired_ears_20261203/CORE.md); a true edge admits no such path. This recovers the induced graph outside $W$.

Treat $W$ temporarily as erased. There are at most $99+4=103$ unknowns, so the preceding theorem applies. To reattach the names in $W$, a marked site with at least two known neighbors outside $W$ has a unique candidate by square-freeness. With at most one such known neighbor, a candidate has at most three actual neighbors outside the unknown set, hence at least 54 inside it. Two candidates would have at least $2\cdot54-103=5$ common neighbors. Thus the reconstructed graph keeps the survivor names; only the genuinely erased sites may be renamed.
