# The signed-six stencil and the four readings \(5,6,1,14\)

The prior [signed Collatz atlas](../micro_macro_descent_atlas_20261205/THE-RIGHT-ANGLE-CORNER-AND-THE-GHOST-CYCLE-PLANE.md) distinguishes a branch parameter from a state on a cycle. The earlier [constant-offset work](../../../01-canon/theorems/THM-4476-thin-divergent-orbits-reciprocal-sums-finite.md) uses \(-1,5,-7\) as three of its offset controls. The new connection uses them as **offsets first**, then as *folded* state labels only after an exact reindexing. This is not an identification of the maps with each other on all integers.

## 1. A fixed input, three offsets, one fixed map

Sort the signed offsets:
\[
(-7,-1,5)=(-1-6,-1,-1+6).
\]
For any odd \(x\), shifting the offset by \(6j\) gives the same single numerator as shifting the input by \(2j\):
\[
3x+(-1+6j)=3(x+2j)-1.
\]
At the marked input \(x=5\) the two presentations are exact:

| offset, with input 5 | input, with offset \(-1\) | raw numerator | power of two removed | odd destination |
|---:|---:|---:|---:|---:|
| \(-7\) | 3 | 8 | \(2^3\) | 1 |
| \(-1\) | 5 | 14 | \(2^1\) | 7 |
| \(5\) | 7 | 20 | \(2^2\) | 5 |

So the four marked readings \((5,6,1,14)\) have distinct jobs: input, raw spacing, left odd landing, central raw landing. From \(5,6,14\), the raw stencil is \(14-6,14,14+6\) and the signed offsets are obtained by subtracting 15. The fourth mark \(1\) is redundant if the valuation rule is available, but it is the actual returned anchor, not merely a parity bit. The analogous construction at a different source need not put the landings on cycles.

With \(U_-(u)=\operatorname{oddpart}(3u-1)\) this recovers the local four-state picture on the consecutive odds \(1,3,5,7\): the unit is fixed, 3 drains to it, and 5 and 7 exchange. It is a functional digraph, not a tournament on those four labels. The standard shortcut map \(x/2\) on even \(x\), \((3x+1)/2\) on odd \(x\), reflects its central two-cycle to \(-5,-7,-10\) on the negative side; see [Lagarias](https://web.williams.edu/Mathematics/sjmiller/public_html/1/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=11). In the raw, unshortened positive-minus picture the full central cycle is \(5\to14\to7\to20\to10\to5\). The two odd denominators multiply to \(2\cdot4=8\); the two odd slopes multiply to \(3^2=9\). The \(9-8=1\) exchange was already isolated in the [clone-clock work](../clone_clocks_negative_collatz_20261113/COLLATZ.md). The signed-six stencil explains exactly which neighboring branch hits the fixed unit in the same view.

There is a short rigidity test. For a positive odd two-cycle \(a,b\) on the minus sheet write \(3a-1=2^u b,\ 3b-1=2^v a\), with \(u,v\ge1\). Then
\[
(9-2^{u+v})a=3+2^u.
\]
Positivity forces \(u+v\le3\). The case \((1,1)\) is the fixed point 1, and the other two cases yield \((a,b)=(5,7)\) or its exchange. So this nontrivial odd two-cycle is unique; that says nothing about longer cycles. The stencil can exchange a source shift and an offset change **for one odd numerator**. It does not commute through the subsequent divisions: the three valuations in the table differ.

## 2. The same 5 and 6 reproduce the preceding 15/16 and 120 construction

Read \(5,6\) now as a consecutive edge in the [summand/multiplicand chart](THIRTY-ONE.md), not as two consecutive Collatz states. Its coordinates are \(S=11,\ P=30\), with discriminant \(S^2-4P=1\). The two norm readings of that edge are \(2P+1=61\) and \(P+1=31\). The right triangle is \((11,60,61)\).

The second reading is a repeatable carry. For a consecutive lower endpoint \(n\), put \(S=2n+1\), and let \(T_n=n(n+1)/2\). Then
\[
\frac{S^2+3}{4}=n(n+1)+1=2T_n+1.
\]
The Eisenstein norm on the sum label is therefore the sum label of the **next** consecutive pair, whose lower endpoint is \(T_n\). Here,
\[
5\ \longrightarrow\ 15\ \longrightarrow\ 120
\quad\text{and, on sum labels,}\quad
11\ \longrightarrow\ 31\ \longrightarrow\ 241.
\]
This recovers both the midpoint \(15+\tfrac12\) and the exact hidden fourth vertex of the old \(1,3,8,120\) tetrahedron. In that separate chart \(\sqrt{8\cdot120+1}=31\), so the same integer returns as a marked edge reading. The quadratic map on positive odd sum labels has fixed points exactly **1 and 3**, since its displacement is \((S-1)(S-3)/4\). On \(S>3\) it strictly grows. This second recursion is not the Collatz exchange wearing a different name: its monotonicity already rules out a nontrivial cycle on the positive odds.

The organizing distinction is between a **three-view stencil with a boundary anchor** (choose \(-6,0,+6\), then restore the two-adic landing) and a **repeatable consecutive-edge carry** (choose the norm reading, then recover a new pair of endpoints). They meet at the marked 5 and 6; they do not have the same dynamics. The proof is read alongside the [finite replay](signed-six-replay.js).
