# Balanced palette deletion: two boundary repair and an all-width integral gluing rule

2026-12-12. The [up/down perspective metric](https://github.com/eliottcassidy2000/math/commit/b1d1b9f0a9d7361899616a6fdc11b609d9842507) averages over all incident stars. This note instead asks when the *same marked star* is recoverable after cutting off a small block. It gives exact positive integral repairs, not just an averaged return.

Let \(C\) be a finite palette with involution \(c\mapsto c^*\). A complete palette graph has directed colors with \(c(y,x)=c(x,y)^*\). Call it balanced if every vertex has the same outgoing histogram \(h=(h_c)\). Necessarily \(h_c=h_{c^*}\).

## What two cuffs retain

Write \(A,B\) for complementary marked vertex blocks of sizes \(n-k,k\). Write \(O_c,I_c\) for their respective numbers of internal ordered pairs of color \(c\). If there is a balanced filling of the cross edges, necessarily
\[
 (n-2k)h_c=O_c-I_c.
\]
Indeed, if \(X_c\) counts \(c\)-edges directed from \(A\) to \(B\), then \((n-k)h_c=O_c+X_c\) and \(kh_c=I_c+X_{c^*}\). Ordered-pair counts in either block are invariant under \(c\mapsto c^*\), and the first equality implies \(X_c=X_{c^*}\). Thus unequal-sized cuffs determine the only possible histogram. In the half-sized case they can fail: for two two-vertex blocks with internal neutral pairs, take every cross pair neutral, or orient just the cross pairs as a directed four-cycle in a nonfixed color pair. Both full graphs are balanced, with different histograms.

For \(k=1\) and \(n>2\), \(h_c=O_c/(n-2)\). Every old row's unique missing color follows by subtraction. Therefore every balanced graph, including every translation-invariant skew palette board on a finite group, has a canonical unique balanced parent from one erased vertex. This is recognition within the balanced class, not general reconstruction from a deck.

## Exactly two missing vertices

Fix the internal color \(c(u,w)\) of the erased pair. Each retained row has a size-two residual multiset \(D_x\) after subtracting observed colors from \(h\); reject a negative entry. The residual target counts for colors directed **into** \(u\) are \(b_c=h_{c^*}-{\bf1}_{c(u,w)=c^*}\), and there is a corresponding target for \(w\). Reject negative targets and require the two target histograms to sum to the union of all \(D_x\).

If \(D_x=\{c,c\}\), force the two equal entries and subtract one from each target at \(c\). For every other row make one edge with endpoints its two distinct colors, obtaining a multigraph \(L\) on the palette. Choosing the color directed into \(u\) means orienting that row-edge toward its chosen endpoint. Let \(b'_c\) be the remaining target. The exact integral criterion is
\[
 b'_c\ge0,\qquad \sum_c b'_c=|E(L)|,\qquad
 |E(L[S])|\le\sum_{c\in S}b'_c\quad(S\subseteq C).
\]
For sufficiency, match row-edges to copies of their endpoints, with \(b'_c\) copies of \(c\). Every subset of rows with neighbor set \(S\) is contained in \(E(L[S])\), so the displayed inequalities imply Hall's condition. Conversely, the row-edges internal to \(S\) can only be matched there. This is also a direct max-flow decoder. The number of labeled completions is
\[
  [\prod_c z_c^{b'_c}]\prod_{xy\in E(L)}(z_x+z_y).
\]
Two solutions differ by a balanced directed multigraph of changed edges, hence by directed cycle flips (including parallel-edge digons). For a ternary palette there are only digons and triangles in such a decomposition. A separate per-color count detects neither all subset obstructions nor these cycle freedoms.

## Erase any balanced block

If the erased block itself has constant internal histogram \(j\), every erased row asks for the same boundary profile \(b_c=h_{c^*}-j_{c^*}\) of colors directed into it. In this case there is a filling **if and only if**:

- Every retained row has a nonnegative deficit multiset of size \(k\).
- The numbers \(b_c\) are nonnegative and the sum of retained deficits at each color is \(k b_c\).

For the proof, make a bipartite multigraph with one left vertex per retained row, and one right vertex per color. Use one edge per residual occurrence. Split color \(c\) into \(b_c\) clones with \(k\) occurrences each. Every left vertex and every right clone now has degree \(k\); the row count equals the clone count. Hall's theorem removes a perfect matching, repeatedly, until all edges have been assigned to \(k\) disjoint matching layers. Stand layer \(i\) for missing vertex \(i\). Each retained vertex uses exactly one residual color per missing vertex, and each missing vertex gets exactly \(b_c\) incoming occurrences of \(c\). The same degree proof applies to the degenerate empty bipartite graph. This produces a finite balanced gluing at arbitrary width with no rational relaxation or hidden denominator.

In particular a cyclic odd block can be used as the erased block. The earlier [Fermat multiplier test](https://github.com/eliottcassidy2000/math/commit/a2ee3b571f4037f15fc9ee7276edf64f2ecf9136) concerns which symmetries such an internal block can carry; this gluing criterion concerns feasibility of its exterior. Identifying the exterior matching layers with a *specified* cyclic action is a stronger equivariant lift problem. No height bound for a fixed algebraic target or universal Collatz certificate follows from this finite decoder.

## Equivariant cuff: the exact gcd phase budget

Let the two ordered blocks have lengths \(r,s\), and insist the cross filling be invariant under simultaneous rotation by one site. Set \(g=\gcd(r,s)\). Cross pairs have exactly \(g\) orbits, classified by the difference of endpoint indices modulo \(g\): two pairs lie in the same orbit precisely when the two required shift congruences are compatible. One orbit contributes \(s/g\) occurrences at each row of the first block and \(r/g\) at each row of the second. Thus the two constant outgoing cross profiles \(f_c,b_c\) lift exactly when
\[
 f_c=(s/g)m_c,\qquad b_{c^*}=(r/g)m_c,\qquad
 m_c\in\mathbb Z_{\ge0},\qquad \sum_c m_c=g.
\]
In fact the exact aggregate equations \(r f_c=s b_{c^*}\) for integral profiles already force the divisibilities, since \(r/g\) and \(s/g\) are coprime. The lift count in fixed coordinates is \(g!/\prod_c m_c!\). With pinned cross pairs, first require a consistent color on each pinned orbit and subtract one from \(m_c\) per such orbit. The remaining nonnegative quotas give the same multinomial formula for free orbits.

Two distinct Fermat-prime clocks therefore force a single cross color under simultaneous rotation, even when their internal colors differ. For equal lengths one has one color slot per displacement, so folded profiles alone forget genuine phase assignments. With three or more cuffs, this orbit-by-orbit condition still applies when a separate cross histogram is specified for each pair. If only each cuff's *total* histogram is given, the remaining gluing problem is the joint allocation of integral pair quotas, not a choice of representatives inside a completed pair.
