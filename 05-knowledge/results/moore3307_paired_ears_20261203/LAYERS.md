# Two ways to pair a shell of the 3,307-site host

**PROVED.** The [spare-branch hosts](../moore57_oriented_supergraphs_20261202/HOSTS.md) form an induced chain. Going from $U_{d-1}$ to $U_d$ adds $d$ disjoint pairs. One way to pair them gives an open odd-ear decomposition and many near-perfect matchings. A different pairing lets one add or remove a source and a sink simultaneously, preserving the exact Hamiltonian-path count at each intermediate step. The distinction can already be proved on one shell.

Write $r$ for the root, $A$ for the anchor head and $a_j$ for its leaves. Write $h_i$ for an ordinary head and $x_{ij}$ for the ordinary leaf in branch $i$ at label $j$. There are $d$ ordinary branches and $d-1$ labels. A pair of ordinary leaves is adjacent exactly when both indices differ. The other incidences are the rooted stars and $a_jx_{ij}$. Thus $|U_d|=d^2+d+1$.

## An odd-ear decomposition in parallel layers

Delete ordinary branch $d$ and label $m=d-1$ from every remaining branch. The untouched vertices induce $U_{d-1}$. The $2d$ erased vertices are the head $H=h_d$, the exceptional leaf $z=x_{dm}$, and the complete bipartite graph with classes
$$
 R=\{a_m\}\cup\{x_{dj}:1\le j<m\},\qquad
 T=\{x_{im}:1\le i<d\}.
$$
The remaining shell edges are $Hz$, $za_m$, and $Hx_{dj}$ for $j<m$. All $(d-1)!$ perfect matchings pair $H$ to $z$ and match $R$ bijectively to $T$. Indeed $T$ must use all of $R$.

For $d\ge3$ every such matching gives $d$ vertex-disjoint **three-edge open ears**. Each ear has two endpoints in $U_{d-1}$ and two new internal vertices. Extend $Hz$ to $r,H,z,x_{11}$. Extend a matched pair $a_m,x_{im}$ to $A,a_m,x_{im},h_i$. Extend $x_{dj},x_{im}$ to $a_j,x_{dj},x_{im},h_i$. All of the old attachment sites in these ears are distinct. In $U_2$ the three paths from $r$ to the sole anchor leaf have lengths 2, 3 and 3 and have disjoint interiors. This starts the construction with a pentagon and one three-edge ear.

Consequently a spanning subgraph of $U_{57}$ consists of a pentagon and **1,651 three-edge ears**, using 4,958 edges. Adding the other edges as one-edge ears gives the entire host. Every $U_d$, $d\ge2$, is factor-critical, meaning that deleting any one site leaves a perfect matching. On an odd cycle this is immediate. When the exposed site belongs to the old graph, match each new ear internally. If the exposed site is internal to an ear, take an old matching exposing the attachment next to its mate and match that attachment to the mate. At degree 57 any chosen site can be relabelled into the base $U_2$. Independent choices of the shell matchings then give at least $\prod_{j=2}^{56}j!>10^{1816}$ matchings leaving that site exposed.

## Why the ear interiors cannot be the successive terminal pairs

If $(s_1,t_1),\ldots,(s_k,t_k)$ are successively a source and a sink in the residual digraph, every spanning directed path has the order
$$
  s_1,s_2,\ldots,s_k,\quad P,\quad t_k,\ldots,t_2,t_1.
$$
In particular two consecutive pairs must have disjoint links connecting their source sides and sink sides. In any shell perfect matching, $H,z$ form one pair. Both of their possible neighbors in another pair lie on its $R$ side. There is no way to link $H,z$ to the two distinct sites of another pair. Thus **any** scheme that successively exposes the two vertices of each matched ear as a source and a sink has zero Hamiltonian paths across the full shell. One may still realize that sequence of source and sink designations by placing them in the displayed order and orienting edges accordingly.

## An equal-length pair of paths that does preserve the count

Let $d\ge4$. Suppose an orientation of $U_{d-1}$ has designated source $s$ and sink $t$, both ordinary leaves. Orientations with zero Hamiltonian paths are allowed. The orientation extends to $U_d$ on the same old arcs, with new ordinary-leaf terminals, so that every one of the $d$ successive source-and-sink deletions preserves its Hamiltonian-path count.

Choose a shell word
$$
 z,H,R_1,T_1,R_2,T_2,\ldots,R_m,T_m
$$
where the two lists permute $R,T$ and $R_1\ne a_m$. Split the word after position $d$. The cut separates an $R$ site and a $T$ site. Make the $R$ site at the cut a new-branch leaf whose label differs from the old ordinary endpoint it must touch. Make the $T$ site at the cut belong to a branch different from the other old endpoint's branch. There are $d-2\ge2$ choices of new-branch leaf labels and $d-1$ choices of rows. The cut's $R$ site is separate from $R_1$ for $d\ge4$, and $R_1$ can still be a new-branch leaf. The two halves are paths and the cut is now compatible with insertion of the whole old graph.

Place the first half before the old graph and the second half after it. Keep the given old directions. Orient all other edges forward in this arrangement. Every Hamiltonian path visits the blocks in order and uses the unique increasing word in each nonempty half. In the middle it starts at $s$ and ends at $t$. Conversely every old directed Hamiltonian path extends in exactly this way. Deleting the outer two sites preserves the bijection, down to the last pair. The new source $z$ and new sink $T_m$ are again ordinary leaves. Iteration realizes **1,647 successive paired deletions** from $U_{57}$ to $U_3$, preserving the same chosen count at every step.

**FINITE-EXACT.** For $U_3$, fix one ordinary leaf as source. The attainable totals for a sink in the same row, or a different row in the same column, are $0,1,2,3,4,6$. A sink in another row and column gives $0,1,2,3,4$. The calculation fixes the terminal directions, enumerates all marked undirected spanning words and adds each word to every compatible orientation. The six totals of the first two types therefore persist throughout the entire chain. The missing 5 is specific to those 13-site terminal choices. [Constructor, orientation census and full chain replay](layers.py)
