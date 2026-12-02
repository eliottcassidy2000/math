# Prescribed path counts in binary matrices and their tournament resolutions

**PROVED.** Every positive integer $h$ is the number of directed Hamiltonian paths of a strongly connected semicomplete digraph on $1+\lceil\log_2 h\rceil$ vertices. This order is the least possible among all digraphs for which deleting one vertex leaves a directed acyclic graph. At each order $n$, that class realizes every integer between 1 and $2^{n-1}$. The binary inverse itself is [THM-5071, weighted cycle formula for digraph path totals, part 4(a)](../../../01-canon/theorems/THM-5071-weighted-cycle-formula-for-digraph-path-totals-and-one-reciprocal-pair-exclusions.md). The sharp order, optimal tournament resolutions and degree-bounded alternative are developed below.

For a square binary matrix $A$, an ordered permutation $v_1,\dots,v_n$ contributes one when every $A_{v_i,v_{i+1}}=1$. Its reversal is counted when it too is valid. Diagonal entries never contribute. Semicompleteness permits a reciprocal pair and requires at least one arc at each pair. An orientation permits missing pairs and forbids reciprocal pairs. A tournament requires exactly one direction. The [ordinary tournament odd-cycle formula](https://arxiv.org/abs/2307.05569) forces an odd path count. Counts 7 and 21 are globally absent from tournaments. The remaining odd-height coverage question stays open.

The shortest unrestricted proof uses the $h$-vertex directed cycle. For $h\ge2$ its $h$ starting vertices give all $h$ spanning paths, with both opposite arcs used for the two-vertex cycle. A singleton gives one.

## The sharp one-vertex inverse

Put a transitive spine $1\to2\to\cdots\to m$ with all forward arcs. Add a vertex $a$ with every $j\to a$, and put $a\to j$ just for $j\in Q$. A spanning path consists of increasing runs before and after $a$. An empty last run gives one path. If its first vertex is $j$, then $j\in Q$, every smaller index is in the first run, and every larger index is free to choose its run. Hence

$$H=1+\sum_{j\in Q}2^{m-j}.$$

These $2^m$ choices of $Q$ give every height from 1 to $2^m$ exactly once. At $h\ge2$ choose $m=\lceil\log_2 h\rceil$ and encode $h-1$ by $Q$. Now $1\in Q$, so $a,1,\ldots,m,a$ is a spanning directed cycle. It is unique because every path through the entire spine must be increasing. At $h=2$ this is the reciprocal pair. For $h=1$ use a singleton. If zero is requested as an ordinary matrix count, two isolated vertices suffice.

To prove optimality, suppose deleting a specified vertex $a$ leaves any DAG on $m$ vertices. Choosing the subset before $a$ fixes at most one Hamiltonian path. Each induced run lies in a DAG, and a spanning directed path there forces a unique topological order. There are at most $2^m$ subsets. This argument extends to deletion of $k$ specified vertices, giving $H\le k!(k+1)^{n-k}$ by ordering the deleted vertices and assigning each remaining vertex to one gap. The bound is sharp. Take a mutually bidirected $k$-clique with bidirectional connections to every vertex of a transitive spine.

The logarithmic optimum here concerns the stated deletion property. For unrestricted binary digraphs the minimum orders at 7 and 21 are four and five. For 7, three sites allow only six permutations. For 21, four sites allow 24 paths only when fully bidirected, while one absent directed arc excludes six permutations. Matching four- and five-vertex witnesses are catalogued in [Session 234, DG2](../session234_digraphs_20261109/PROOFS.md).

## Best possible tournament resolution of the same board

Keep the existing singly directed pairs fixed, replacing each reciprocal pair by one of its two directions. Let $O\subseteq Q$ be the indices still beaten by $a$. Every cycle visits $a$, so the tournament odd-cycle formula gives

$$H(O)=1+\sum_{i<j,\ i\in O,\ j\notin O}w(j-i),
\qquad w(1)=2,\quad w(t)=2^{t-1}\quad(t\ge2).$$

For a fixed first and last spine site $i,j$ of a cycle, choose an even subset of the interior for an odd cycle. Multiply its count by two. This gives the weights including the adjacent-pair case.

**The maximum is attained at a prefix of the sorted set $Q$.** Suppose $i<j$ belong to $Q$, with $j$ retained in $O$ and $i$ omitted. Exchange their memberships. Each earlier retained vertex and later omitted vertex contributes at least as much as before by monotonicity of $w$. Each intervening vertex gains one nonnegative term, and the pair $i,j$ gains $w(j-i)>0$. The exchange strictly increases the count. Thus only $|Q|+1$ resolutions need evaluation. The minimum is always one, by resolving all pairs into $a$.

**The original count survives some tournament resolution exactly at $h=1$ or $h=1+2^k$ with $k\ge1$.** Remove any initial spine indices preceding $\min Q$. They are successive universal sources. In the remaining coordinates $1\in Q$. For each $j\in Q$, the path with suffix $j$ alone uses $a\to j$. If $j>1$, the path starting $j,a,1$ and then following the remaining spine in order uses $j\to a$ as well. Deleting either arc therefore loses an existing path and a resolution can only delete paths. If $Q=\{1\}$ and $m\ge2$, the arc $1\to a$ is unused. An increasing prefix ending at 1 contains only 1, so some spine site remains, and the only allowed successor of $a$ has already been used. Its deletion gives a tournament of unchanged height. A single reciprocal pair at $m=1$ loses one of its two paths. The empty $Q$ is already transitive.

For $Q=[m]$ and $m\ge2$, the height is $2^m$. A nonempty proper prefix of length $t$ contributes

$$H(O)=2+(2^t-1)(2^{m-t}-1).$$

This follows by summing $2^{j-i-1}$ across the cut and adding the extra unit for its adjacent pair. Balancing the two exponents yields the maximum
$2^m-2^{\lfloor m/2\rfloor}-2^{\lceil m/2\rceil}+3$.
The same optimal prefix is available for $Q=[m-1]$, of odd height $2^m-1$. Its best resolution loses exactly $2^{\lfloor m/2\rfloor}+2^{\lceil m/2\rceil}-4$ paths. These losses apply to resolutions of these particular matrices.

## No reciprocal pairs, with a single Hamiltonian cycle

The [missing-pair inverse](../binary_matrix_hamilton_inverse_36_20261130/README.md) gives a stronger connectivity conclusion by choosing its leading bit. For $h\ge3$, let $m=\lceil\log_2(h-1)\rceil$. Use a transitive spine $1,\ldots,m,t$ and add $t\to a$. The only other arcs meeting $a$ point from $a$ to $Q\subseteq[m]$, where $Q$ gives the $m$-bit expansion of $h-2$. Its leading bit is one. A spanning path avoiding $t\to a$ starts $a,1$, and there is exactly one. A path using $t\to a$ has either an empty suffix or one whose minimum is $j\in Q$, giving $1+\sum_{j\in Q}2^{m-j}$ more. The total is $h$. The unique spanning cycle is $a,1,\ldots,m,t,a$.

At $h=2$ the strongly connected oriented example $0\to2,1\to2,2\to3,3\to0,3\to1$ has exactly the two paths $0,2,3,1$ and $1,2,3,0$. This is the least possible strong oriented order at two, since the only strong orientation on three sites is a directed triangle. A spanning cycle on at least three sites always gives at least three paths by cutting its edges.

## A sparse inverse using triangular components

For an independent bounded-degree construction, read the $\ell$ binary digits of $h$ from most to least significant. Use a source, one directed triangle per digit, and a sink. Join successive blocks only in the forward direction. A spanning path must traverse every block as one consecutive run. A triangle $a\to b\to c\to a$ has one internal spanning order for each starting site. Group starts $a,b$ into state $A$ (respective ends $c,a$) and start $c$ into state $B$ (end $b$).

Each $A$ end of the previous block may enter either $A$ start of the next. The $B$ end may enter its $B$ start and, for digit one, its first $A$ start. Initially the source is a single $B$ end. Finally only $A$ ends lead to the sink. Thus the numbers of partial spanning paths ending in the two states change by

$$(x,1)\longmapsto(2x+\mathrm{digit},1).$$

Starting at $(0,1)$ gives exactly $h$ paths to the sink. This oriented graph has $3\ell+2$ vertices, at most $9\ell-2$ arcs, maximum outdegree three and maximum indegree four. This arc order is asymptotically optimal among arbitrary directed graphs. For at least two vertices the arc set of a spanning path determines its entire ordered vertex sequence, so a graph with $e$ arcs has $H\le2^e$. Completing every forward interface in the construction erases its selective transitions and gives $3^\ell$ paths, one independent choice of start per triangle.

**FINITE-EXACT controls.** The [standard-library replay](digraph_check.py) compares the ordinary subset path count against the inverse, cut formula, maximizers and equality case on all 510 positive-size apex boards through eight spine sites. It checks both oriented constructions through height 257.

```sh
python3 -B 05-knowledge/results/chanpak_marked_product_switch_20261202/digraph_check.py
```
