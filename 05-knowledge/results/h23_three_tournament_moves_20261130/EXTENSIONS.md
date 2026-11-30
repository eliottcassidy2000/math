# One-flip neighbors of a fixed path count across all tournament orders

**PROVED.** Fix an attained Hamiltonian-path count $h$. Allow every tournament of every order having $h$ paths, and reverse one arc. The possible resulting counts form a finite set together with finitely many progressions
$$
                     h+c\,2^k,\qquad k=1,2,\ldots ,
$$
with positive integer coefficients $c$. If $r_h$ counts the distinct odd parts of those coefficients, the number of distinct neighbors up to $X$ is $r_h\log_2 X+O_h(1)$. Even with arbitrary exterior source or sink padding, one flip reaches a set of zero density among the odd targets. The local decision for a specified pair and the behavior of a unit step were studied earlier. [Bounded physical-edge decision](../chanpak_profinite_automata_20261122/BOUNDED-DECISION.md) · [Physical flips with marked endpoints](../chanpak_arc_fiber_grammar_20261122/README.md) · [Incompatible unit steps from 23](../seven_path_fifteen_choices_20261130/GEOMETRY.md)

## Why the doubling is exact

The strong components of a tournament are ordered, and its Hamiltonian-path count is the product of theirs. Every vertex of a nonsingleton strong component lies on a directed triangle. Otherwise the in-neighbors at that vertex dominate all its out-neighbors, preventing a return from the out-neighbors. The odd-cycle packing formula therefore gives $H\ge 1+2n/3$ on a strong component of order $n\ge3$. At fixed $h$ there are finitely many ordered sequences of nonsingleton strong components. Each factor is at least three and each order is bounded. The intervening runs of singletons can have arbitrary lengths. [THM-4876, odd-cycle deletion and flip increments](../../../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md)

A flip inside one component gives a result independent of those singleton runs. For an arc $u\to v$ between components, reverse it to $v\to u$. Every old directed cycle survives, since none could use the old arc. Every new odd directed cycle consists of $v\to u$ and an old directed path $P$ from $u$ to $v$ on an odd number of vertices, hence at least three. Pair this new cycle with any packing on its complement. The new cycles all share the reversed arc. The path-count increment is consequently
$$
          2\sum_{P:\, |V(P)|\text{ odd}} H(T-V(P)).
$$

Keep the two endpoints, the nonsingleton components and the positions of the endpoint components. Let $k$ count intermediate singleton components strictly between the endpoint components. Exterior singletons have no effect. Remove the $k$ intermediate singletons to get $B$. Every directed $u$-to-$v$ path in $B$, including the two-vertex path, extends uniquely for each subset of these $k$ singletons. They enter at their prescribed component positions. Conversely every full path is obtained once. Its complement weight is $H(B-V(P))$ regardless of the subset, since the remaining singleton factors have weight one.

For $k\ge1$ exactly $2^{k-1}$ subsets yield an odd total length. Thus $c=\sum_P H(B-V(P))$ over **all** $u$-to-$v$ paths in $B$. At $k=0$ only its odd-length paths contribute. There are finitely many reduced choices. Each coefficient realizes every displayed power by placing more singleton components between the endpoints. The two cases and internal flips exhaust the moves. Two progressions have a common tail exactly when their coefficients have the same odd part. At least one progression always exists. Append an ordered chain and reverse its first-to-last arc to obtain $h+h2^k$ for every $k\ge1$.

## The 23-path fiber

Since 23 is prime, its tournaments have exactly one nonsingleton strong component. The Moon–Busch minimum is 25 at order seven and is nondecreasing. Exhaustive enumeration through order six gives four possible strong cores, all on six vertices. Pair bits are in lexicographic order from bit zero, with one meaning the smaller vertex beats the larger. In the script's least-mask convention the cores are $24,28,81,147$. Any numbers of singletons can precede and follow them. [THM-1370, Moon–Busch floor for the path spectrum](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [THM-4744, attained floors and the strong census](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)

**FINITE-EXACT constants, with all-order consequence by the preceding proof.** The finite part from internal flips and $k=0$ is
$$
\begin{split}
 F={}&\{5,9,11,13,15,17,19,23,25,27,29,31,33,37,39,41,45,47,49,51,\\
 &53,59,69,71,73,79,81,89,97,99,109,295,319\}.
\end{split}
$$
The positive-gap coefficients are
$$
 D=\{23,24,25,27,29,30,31,33,36,40,48,50,53,58,60,68,75,78,87,272,296\}.
$$
Thus $F\cup\{23+c2^k:c\in D,\ k\ge1\}$ is the exact global one-flip spectrum from 23 and $r_{23}=16$. In $[90,140]$ the answer is precisely
$$
            95,\ 97,\ 99,\ 103,\ 109,\ 115,\ 119,\ 123,\ 129,\ 131,\ 139.
$$
The deletion spectrum across all 23-path tournaments is $\{1,3,5,9,11,13,23\}$, obtained by deleting one core vertex or an exterior singleton.

To compute a coefficient, write $C$ for one of the four cores. If it lies outside the flipped interval then $c=23$. If it lies strictly inside, enumerate paths $Q$ in $C$, including the empty path, and add $H(C-V(Q))$ for each. If an endpoint lies in $C$, enumerate only the paths starting or ending at that marked vertex. The finite part uses the same lists with the parity restriction and the internal reversals.

## A flip from 23 to 109 cannot be followed by a single move to 105

Up to relabelling and exterior singletons, exactly two marked flips give 109. Starting from core 28 on $0,\ldots,5$, append a sink 6 and flip $\{5,6\}$. Starting from core 24, precede it with a source 0, label the core $1,\ldots,6$, and flip $\{0,2\}$. In both cases the seven vertices become strong. Exhaustiveness follows because $86=109-23$ has no representation $c2^k$ in the positive-gap list, and the finite calculation enumerates every zero-gap position and internal flip.

Both outputs admit a further flip to 123. Neither admits any of the three moves directly to 105. Addition is monotone by the odd-cycle packing formula. Deleting an exterior singleton preserves 109. Deleting inside the core produces fewer than 105 paths by direct enumeration on the remaining six vertices. A flip between strong components can only increase or preserve the count by the increment formula above. Direct enumeration of the 21 internal flips gives no 105. This obstruction applies specifically to histories arriving at 109 by a flip from 23.

## Which of the seven targets can be reached by actually adding a vertex?

The following table minimizes the number of old singleton vertices outside the six-vertex core. At minimum the examples shown put all such singletons after the core. The new vertex beats precisely the old vertices whose bits are set in its out-neighbor mask.

| Target $H$ | Minimum padding | Old core | Out-neighbor mask |
|---:|---:|---:|---:|
| 105 | 0 | 24 | 33 |
| 109 | 0 | 24 | 36 |
| 121 | 0 | 24 | 25 |
| 123 | 0 | 24 | 53 |
| 125 | 1 | 81 | 12 |
| 127 | Impossible at every order | | |
| 131 | 0 | 24 | 40 |

**Completeness.** Each of these targets $t$ is coprime to 23. On adjoining a vertex $x$, the old six-vertex core $C$ remains strongly connected. If $x$ lies outside its new strong component, all components containing only old vertices are unchanged, and 23 divides the new count. Indeed a new cycle meeting $C$ and any exterior vertex must pass through $x$. Therefore $C$ and $x$ belong to one strong component for these targets. All other vertices are old singletons and remain so. Deleting the exterior runs preserves both heights and leaves an actual extension of $C$ padded on either side. Its target strong component has order at most ten since the strong floor is nondecreasing and $f(11)=225>131$. There are at most three old singleton vertices in addition to $C$.

The replay evaluates every placement and orientation for the four cores, giving $4\sum_{j=0}^3 (j+1)2^{6+j}=12{,}544$ extension cases. It checks every count by two identities: the weighted cut for odd cycles through $x$, and the independent split into the prefix and suffix of each Hamiltonian path at $x$. It separately tests the displayed positive witnesses by subset recursion. In particular no single add, delete or flip goes from 23 to 127 at any order. [THM-5272, weighted cut for one adjoined vertex](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md)

The distance to 127 under the three moves is exactly two. From the six-vertex seed of the main note (the converse of mask 24), add vertex 6 winning against $\{0,2,3,4,5\}$ to reach 37. Add vertex 7 winning against $\{0,2,3,5\}$ to reach 127. Subset recursion verifies both heights.

## Interpreting 121 + 3 and 121 + 5 as two completion counts

The same computation for 3 and 5 gives the entire one-flip spectrum in each case.

| Input | Internal and zero-gap outcomes | Positive-gap coefficients | Neighbors in $[90,140]$ |
|---:|---|---|---|
| 3 | $1,3,5,15$ | $3,12$ | $99$ |
| 5 | $1,3,5,9,11,13,37$ | $5,6,7,9,32$ | $101,117,133$ |

An unresolved comparison cannot have completions with path counts 121 and 3, or 121 and 5, at **any** order. Allowing both directions and counting the union of paths has a different formula. Paths avoiding the comparison occur in both completions, so the combined count subtracts their intersection.

Run **python3 -B extensions.py** from this directory. It generates all labelled masks through order six up to permutation, filters strong cores by all cuts, enumerates paths for the coefficient tables, and checks actual flips and deletions of padded representatives by an independent endpoint-subset recursion. It also enumerates both marked 109 cores. The all-order conclusions use the component proof and the cited order bound. [Exact replay](extensions.py)
