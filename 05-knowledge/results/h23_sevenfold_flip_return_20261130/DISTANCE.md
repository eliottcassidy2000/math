# From 23 to 161, and which 161 boards can descend

**PROVED with FINITE-EXACT classifications.** The named six-vertex tournament reaches 161 in two moves, and every shortest route from this seed consists of two vertex additions. Across all choices of a 23-path starting tournament the minimum is one addition. Every individual 23-path tournament has distance one or two to the set of 161-path tournaments. In the opposite direction, a specific strong 161-path tournament admits no route to 23 along which the Hamiltonian count never increases, even when arbitrarily many height-preserving moves and arbitrary temporary vertices are allowed.

## Shortest routes from the named tournament

Use labels $0,\ldots,5$ in increasing dominance order except $4\to0$ and $5\to0$. Its outgoing row masks are $(14,60,56,48,33,1)$. Appending 6 with wins against just $\{5\}$ gives 39 paths. Appending 7 with wins against $\{3,4,5\}$ then gives 161. The eight outgoing rows are $(206,252,248,112,97,1,160,56)$. Reverse the additions for a strictly decreasing return.

The smallest intermediate height on a shortest route is **37**. Add 6 beating every old vertex except 1, then add 7 beating exactly $2,3$. This gives $23\to37\to161$. The maximum height through order six is 45. No seven-vertex tournament has 161 paths, by the full 456-class census. Thus two moves and two new vertices are both necessary from this named six-vertex board. Enumerating $2^6\,2^7$ ordered pairs of attachment masks gives exactly **14** two-add histories, with intermediate heights $37,39,47,59,79,83,93,95$. Exchanging the two added vertex labels can give the same final board. [All 14 labelled histories](distance.py) · [Previous three-move calculus and the 23-path seed](../h23_three_tournament_moves_20261130/README.md)

## When one move suffices

Append sinks 6 and 7 in that order to the named seed, so $6\to7$. The old height stays 23. Now add vertex 8 beating exactly $4,6$. This **one addition** raises the count to $7\cdot23$. At least eight old vertices are necessary for a one-move witness. The preparation by two sink additions counts if one starts at the original six-vertex seed.

Every tournament's height is the product over its strongly connected components in their unique dominance order. Each nonsingleton strong component has at least three paths. Since 7 is absent from the tournament spectrum, both 23 and 161 force a single nonsingleton component, of the entire designated height. The remaining components are singletons before and after it. The exact strong minimum reaches 25 at order seven and 225 at order eleven. The four possible 23-cores all have order six. The largest possible strong 161-core has order ten. [THM-1370, exclusion of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)

A deletion cannot increase the height. The all-order single-flip list from 23 excludes 161: the finite exceptional list omits it and $161-23=2\cdot69$ has only one candidate positive-gap coefficient, 69, which is absent. In a successful addition the appended vertex and the old 23-core belong to one new strong component. Otherwise the old 23-core remains intact, requiring a separate factor 7. Remove every exterior old singleton to obtain the active interface. There are at most three singleton vertices left outside the old six-core on the old side, by the order-ten bound on the new core. For each such padding $j$, the complete test has four cores, $j+1$ splits of the padding before and after the core, and $2^{6+j}$ orientations of the new vertex. [All-order flip formula and coefficients](../h23_three_tournament_moves_20261130/EXTENSIONS.md)

| Old singleton padding $j$ | Searched assignments | Hits of height 161 | Hits whose new board is strong |
|---:|---:|---:|---:|
| 0 | 256 | 0 | 0 |
| 1 | 1,024 | 0 | 0 |
| 2 | 3,072 | 2 | 2 |
| 3 | 8,192 | 4 | 0 |

There are precisely two marked active interfaces in the four-core convention, interchanged by converse and relabelling. The convention lists smaller-to-larger comparison bits lexicographically, lowest bit first, with one indicating the forward orientation. With old core mask 28 use two final singletons and new outmask 68; with mask 24 use two initial singletons and outmask 189, placing those sources at labels 0,1. Further singletons may flank either entire interface. Thus the old board has distance one exactly if it contains the required 23-core with at least two exterior singletons on its indicated side. Every other 23-board has distance two. Indeed the bare masks $24,28,81,147$ admit respectively $14,14,16,16$ ordered two-add assignments; place the two new vertices so that every old exterior singleton stays exterior. [Exact classification](distance.py)

## A rooted condition for a sevenfold addition

Let $C$ be any tournament with a distinguished vertex $r$ and height $h$. Weight a nonempty directed simple path $P$ starting at $r$ by $H(C-V(P))$, with $H(\varnothing)=1$. Let $E_r,O_r$ be the weight sums for paths on even and odd numbers of vertices. Append two terminal singletons $y\to z$ to $C$. Adjoin $x$ beating just $r,y$. Then
$$
 H_{\rm new}=3h+4E_r+2O_r,\qquad H_{\rm new}=7h\quad\Longleftrightarrow\quad 2E_r+O_r=2h .
$$
The odd-cycle packing identity gives the gain as twice the total complementary height over odd cycles through $x$. The triangle $x,y,z$ has weight $h$. Cycles entering $C$ via $r$ and returning directly to $x$ give $E_r$. A remaining cycle follows an arbitrary path $P$ in $C$ starting at $r$, ends via $z\to x$, and has a unique choice whether to insert $y$ immediately before $z$ to make its length odd. These cycles contribute $E_r+O_r$. Every actual cycle occurs once. The complementary padding is transitive and does not change its height. [Grinberg–Stanley's odd-cycle expansion](https://arxiv.org/abs/2307.05569)

At vertex 4 in the named seed the two weights are $E_4=13$ and $O_4=20$, hence $2E_4+O_4=46$. The equality also holds after replacing $C$ by $Q\to C$ for any tournament $Q$, since all three counts $h,E_r,O_r$ multiply by $H(Q)$. This gives an infinite family of coupled pairs, including $(23H(Q),161H(Q))$. To lift a specified flip with the same gate, the rooted equality must hold on both sides. For the old 105 and 109 boards, direct evaluation at all seven choices of $r$ gives no balanced vertex on either. Ordinal scaling by a separate board cannot supply an unrestricted factor seven because no tournament has height seven. [Root checks](distance.py) · [Marked sevenfold constructions and unresolved coverage](../gauss_zeckendorf_sevenfold_20261129/README.md)

## Returning from a specified 161 board can require an increase

The strong 161 cores admit the following complete classification by whether deleting vertices can reach 23. That condition is precisely the presence of one of the six-vertex 23-cores as an induced subtournament. Retain those six vertices and delete the rest in any order; each deletion weakly decreases the height.

| Strong-core order | Number of isomorphism classes at 161 | Classes containing an induced 23 |
|---:|---:|---:|
| At most 7 | 0 | 0 |
| 8 | 12 | 12 |
| 9 | 6 | 6 |
| 10 | 1 | 0 |
| At least 11 | 0 | 0 |

The exceptional height-161 board has outgoing row masks
$$
 (510,508,504,368,992,448,384,8,128,495).
$$
Its one-deletion heights are $89,89,89,9,9,89,89,17,89,17$. None of its induced subtournaments has 23 paths. Even allowing neutral flips and vertex additions fails under the restriction that the height never increases. The exact breadth-first search from this board using deletions and flips subject to $23\le H_{\rm child}\le H_{\rm parent}$ visits **317 isomorphism classes**, with minimum height 25.

To justify the size cutoff for this last search, any equal-height addition introduces a singleton component. If the new vertex belongs to a nonsingleton strong component then it lies on a directed triangle, making a new odd-cycle packing and strictly increasing $H$. Between two components in dominance order, reversing $u\to v$ preserves all old odd-cycle packs. Unless the endpoints are consecutive singleton components, there is also a new triangle. Use a vertex in an intermediate component, an out-neighbor of $u$ inside its component, or an in-neighbor of $v$ inside its component. For consecutive singletons the move simply swaps their positions. Thus along any nonincreasing route an inserted singleton stays a singleton for its entire lifetime. Restricting each state to its surviving original vertices drops only singleton factors. Inessential moves project to identity steps and the remaining moves project to admissible original-vertex deletions or flips. This proves the finite closure excludes an unrestricted nonincreasing route at every temporary order. The same projection shows any exterior singleton padding around the exceptional core also fails.

An increase *does* suffice on the exceptional board. Delete original vertex 9 to go from 161 to 17, then reverse the $3,8$ comparison to reach 23. Its distance to the 23-fiber is exactly two, since it has no induced 23, the reverse flip $23\to161$ is excluded, and additions cannot lower 161. There is also a three-move route staying entirely in $[23,161]$. Delete original vertex 0, reverse the original pair $2,5$, then delete original vertex 7. The successive heights are $161,89,147,23$. This shows why a bound by the *starting* height and a bound by the *previous* height answer different return questions.

**Census and replay.** The row checker counts paths independently by endpoint subsets and directed simple paths, tests the rooted formula, exhausts the attachment masks, and computes the nonincreasing closure up to exact isomorphism. It refines colors from outdegrees and enumerates all permutations within the stable color cells. The C++ replay reads all nauty representatives at orders seven through nine. At order ten every deletion of a candidate has height at most 161. Extend *all* 2,746 eligible order-nine parent classes by every one of their 512 attachment masks. The apex cut counts the children and direct endpoint recursion double-checks every hit. Exactly ten flagged extensions produce a strong ten-vertex child. A score-compatible permutation search maps every one to the displayed exception. Strong classes at smaller orders are checked individually for an induced 23. [Python replay](distance.py) · [Core census](return_census.cpp) · [nauty](https://pallini.di.uniroma1.it/)

```sh
python3 -B distance.py
c++ -std=c++17 -O2 return_census.cpp -o /tmp/h23-return161
for n in 7 8 9; do gentourng -q "$n" | /tmp/h23-return161 "$n" || exit 1; done
```
