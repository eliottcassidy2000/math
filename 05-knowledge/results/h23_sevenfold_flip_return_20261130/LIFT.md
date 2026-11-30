# How many of the marked pentagons can survive a sevenfold flip?

**PROVED using finite-exact certificates.** There is a single arc reversal taking 735 Hamiltonian paths to 763 on nine vertices, the smallest possible order. It can preserve eight of the ten specified pentagons that change in the earlier $105\to109$ flip. Nine cannot survive, at any order. More generally, **no** $735\to763$ flip has an induced vertex subset on which that same marked comparison takes $105\to109$, even with a different choice of the smaller tournaments. The result distinguishes attaining both sevenfold path counts from extending an existing certificate for both smaller counts. [Original marked flip and cycle inventory](../h23_three_tournament_moves_20261130/README.md) · [Earlier sevenfold target witnesses](../gauss_zeckendorf_sevenfold_20261129/MARKED-TARGETS.md)

## A smallest construction retaining eight specified pentagons

Use the old seven-vertex 105-path board, whose outgoing binary row masks are $(78,60,56,48,33,65,30)$. Bit $j$ in row $i$ means $i\to j$. The marked move reverses $6\to2$. On both sides of the mark, reverse the old comparisons $\{0,3\}$ and $\{1,6\}$. Then add vertex 7 beating exactly $\{0,2,3,4\}$ and vertex 8 beating only 5. The final left board has rows
$$
 (326,508,312,305,289,193,412,285,32).
$$

| Board | With $6\to2$ | With $2\to6$ |
|---|---:|---:|
| Original | 105 | 109 |
| After the two old comparisons are reversed | 101 | 81 |
| After adjoining 7 | 351 | 365 |
| After adjoining 8 | 735 | 763 |

The original flip destroys four labelled directed pentagons and creates six. More precisely each is the marked arc followed by one of the following four-step returns, shown by its three interior vertices.

| Marked arc | Three interior vertices of its return |
|---|---|
| $6\to2$ | $345,340,350,450$ |
| $2\to6$ | $140,150,340,350,401,450$ |

In the final construction all four old pentagons of the first row and the last four of the second row survive in their original orientations. The missing two use $6\to1$. The change at $\{0,3\}$ leaves all ten old returns intact by itself.

For a rooted arc reversal, an odd simple cycle using the marked arc contributes $2H(T-V(C))$ to the path count. Its complement carries the compatible disjoint odd-cycle packings, and every affected packing uses exactly one such marked cycle. Summing gained minus lost complement weights by cycle length gives the following half-increments. [Grinberg–Stanley](https://arxiv.org/abs/2307.05569) · [THM-4876, deletion and flip increments](../../../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md)

| Left to right | Triangles | Pentagons | Length 7 | Length 9 | Length 11 |
|---|---:|---:|---:|---:|---:|
| Original $105\to109$ | 0 | 2 | 0 | 0 | 0 |
| Nine-vertex $735\to763$ | 6 | −1 | 7 | 2 | 0 |
| Eleven-vertex one-repair example below | 0 | −7 | 10 | 10 | 1 |

For instance the nine-vertex flip destroys 11 pentagons of total complement weight 31 and creates 12 of weight 30. Counting pentagons alone even gives the opposite sign for this part. The sum across lengths is 14, which gives the required ordinary path gain of 28.

There is a different optimum if the cost is how many **old comparisons** change while adding arbitrarily many vertices. Exactly one old comparison suffices and it must be $\{0,4\}$. Make that repair on both sides of the original mark. Add four new largest labels in turn, with wins encoded by the masks $32,253,255,255$. The successive left/right pairs are $(47,59),(95,119),(239,257),(415,441),(735,763)$. The marked comparison is always $\{2,6\}$. This construction uses eleven vertices. The exhaustive check below finds no other successful one-comparison repair and no smaller order with just that repair.

## Why this is an all-order search

The path count factors along the ordered strongly connected components. Reversing an arc between distinct components cannot decrease $H$. Every original odd simple cycle survives, and every packing of such cycles survives. Since $763=7\cdot109$ and no tournament has seven Hamiltonian paths, a 763-path board has one nonsingleton strong component. A flip reducing 763 to 735 acts inside it. All exterior singleton components can be removed without affecting either count. If a specified smaller marked board is strongly connected on the 763 side, it lies entirely in the retained component. [THM-1370, exclusion of 7](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

Fix such a strong marked root $R$, and suppose a larger right-hand target is strongly connected. If an outside vertex has both an in-neighbour and an out-neighbour in $R$, adjoining it keeps the root strong. If no such vertex exists, all outside vertices individually dominate or lose to the entire root. Strong connectivity forces an arc from a vertex losing to $R$ to one dominating $R$. The root and these two vertices induce $R\to l\to h\to R$. Its height is
$$
 H(R)+Q(R),\qquad Q(R)=\sum_{A\subseteq V(R)}H(R[A])H(R[V(R)\setminus A]),\quad H(\varnothing)=1.
$$
A path with $l,h$ consecutive gives an ordered split of $R$, and a path with the two separated must run $h,R,l$. For all roots in the search this two-vertex enlargement already exceeds 763 on the right. The same two outside vertices at any later stage would still induce that forbidden enlargement on the original root. Thus one may exhaust all possibilities by adjoining only mixed vertices. At every stage discard a state exceeding either cap. Restriction cannot increase $H$ by the odd-cycle packing formula.

The program computes all one-vertex heights on a base $T$ at once. If $x$ beats $i$ and loses to $j$, choose a directed $i$-to-$j$ path $P$ on an even number of vertices. This gives an odd cycle through $x$. Put $W_{ij}=\sum_P H(T-V(P))$. For the win set $S$ the exact extension height is $H(T)+2\sum_{i\in S,j\notin S}W_{ij}$. Apply it on the two sides with the *same* win set. All heights for the original one-vertex extensions and both explicit successful witnesses are independently checked by literal spanning-path traversal. The verifier fails if the search ever reaches its array-size guard. All certified trees terminate because their next generation is empty. [THM-5272, one-head weighted cut](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md)

For the original seven labels the right-hand two-vertex enlargement has height 1,533. The numbers of surviving mixed-growth histories at orders $7,8,9,10,11$ are $1,126,394,43,0$. None hits the two target heights together. To test retention of specific pentagons, vary all 20 other arc orientations on the old labels. The ten returns in the table fix 17 of these 20 comparisons between them. Keeping all ten leaves only $\{0,3\},\{1,3\},\{2,5\}$ free; keeping at least nine leaves 64 orientations, including the eight that keep all ten. Every right root is strong, and all 64 mixed-growth trees terminate without a hit. Combined with the explicit nine-vertex example, eight is the sharp maximum. Running the same test on the 20 single old flips gives 24 successful labelled attachment histories, all for repair $\{0,4\}$ at order eleven. These are histories with ordered additions, which can count equivalent final tournaments more than once.

## Arbitrary smaller 105 and 109 boards

Suppose the large flip has an induced subset carrying $105\to109$. In the smaller 109 board the marked edge must lie inside its unique nontrivial component, since the reverse flip decreases the height. Removing all exterior singleton components on that subset preserves both small counts. Consequently we need only enumerate strong 109-path roots and marks lowering their height to 105. Busch's lower bound on a strong tournament reaches 125 at order ten and increases thereafter, so all such roots have at most nine vertices. The strong census covers all orders from three through nine. [Busch, minimum number of Hamiltonian paths](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [nauty tournament generator](https://pallini.di.uniroma1.it/)

| Small strong right-hand root order | Choices of a representative and a marked arc taking 109 to 105 | Right-hand two-vertex enlargement | Largest viable mixed-growth order |
|---|---:|---:|---:|
| 7 | 4 | 1,533 | 10 |
| 8 | 4 | 2,717 | 11 |
| 9 | 2 | 4,689 | 12 |

Each tree gives zero lifts with both requested heights. At the large end, the same generator finds no strong 763-path board through order eight, and finds 113 strong classes at order nine. Fourteen marks on those labelled representatives take 763 down to 735. These checks distinguish an unrestricted successful flip from an induced simultaneous sevenfold certificate.

From this directory run the following. The first run checks the concrete tournaments and complement weights, the second checks persistence of individual pentagons and one-comparison repairs, and the last independently generates every strong small root.

```sh
c++ -O3 -std=c++17 lift.cpp -o /tmp/h23-lift
/tmp/h23-lift
/tmp/h23-lift --repairs
for n in 3 4 5 6 7 8 9; do gentourng -qc "$n"; done | /tmp/h23-lift --catalog
```

[Exact verifier](lift.cpp)
