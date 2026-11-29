# Removing squares by reciprocal matchings on 3,250 marked cycles

**FINITE-EXACT.** Two independent triangle-free 57-regular constructions have the same 92,625 disjoint pairs at every accepted trade. The first starts at the preceding interval example and passes below the universal bipartite square floor. The second preserves a whole Moore neighborhood tree and the complete system of reciprocal matchings between branches, and reaches **785,680** squares. A separate snapshot of the second track is strictly frozen at all 1,596 single matchings, including arbitrary nonlinear replacement permutations. Two synchronized matching trades escape that snapshot. None of these graphs is a Moore graph. [Marked cycles and disjointness graphs](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) · [Reproducible descent and independent square/triangle checks](square_descent.cpp) · [Compound trade and trap checks](translation_cut.hpp)

## From the bipartite interval to a genuinely nonbipartite graph

Start with two parts of size 1,625 and use the translates of the offsets \(0,\ldots,56\) as the 57 matchings between them. The initial graph has 47,547,500 squares. Replacing a cyclic offset simultaneously in its forward and inverse matching maintains simplicity, both degrees, and bipartiteness. If \(c_t\) is the nonzero difference multiplicity of the chosen offsets, the number of squares is \((1625/2)\sum_{t\ne0}\binom{c_t}{2}\). The 122 strictly improving offset replacements in the replay give 1,795,625 squares.

Next take an induced pair of edges \(uv,xy\) and replace it by \(ux,vy\) only when each new edge has zero common neighbors at its ends and the square count strictly decreases. Write \(C=A^2\), and let \(P=A^3\). The number of destroyed squares is \(P_{uv}+P_{xy}-2(2d-1)\); the number of created squares is \(P_{ux}+P_{vy}-2(C_{vx}+C_{uy})\). The subtraction for the new edges removes the three-step routes using one of the old edges. The other two cross edges are absent, so no destroyed or created square is counted at both traded edges. Degrees stay fixed, and the two disjoint new edges cannot create a triangle together.

After 320 million deterministic proposals, 64,244 strict trades leave **885,226 squares**. Any bipartite 57-regular graph on 3,250 sites has sides of size 1,625. Its two-step routes through the opposite part force at least
\[
 1625\binom{57}{2}-\binom{1625}{2}=1,274,000
\]
squares, by \(\binom c2\ge c-1\) on each same-side endpoint pair. The resulting graph is therefore nonbipartite under every possible repartition. This count already falls below the bipartite floor after three million proposals.

## All matchings kept reciprocal on the rooted chart

Take the full root, 57 heads, and 56 sheets at each head. For each pair of branches \(i,j\), choose a matching \(x\mapsto x+a_{ij}\) modulo 56, with \(a_{ji}=-a_{ij}\). Initially \(a_{ij}=1\) for \(i<j\). No triangle or square can use the root or a head. In a nonbacktracking cycle on three or four leaves the underlying branches are distinct, by bijectivity of the interbranch matchings. Thus there are 56 lifted triangles or squares for each zero-voltage base triangle or square. The initial chart has no triangle and 44,241,120 squares.

For each branch pair \(ij\) let \(h_{ij}(s)\) count two-edge base paths from \(i\) to \(j\) with phase \(s\), and \(p_{ij}(s)\) count three-edge base paths on distinct branches with that phase. Replacing a reciprocal translation by phase \(s\) is legal precisely if \(h_{ij}(s)=0\); it changes the square count by \(56[p_{ij}(s)-p_{ij}(a_{ij})]\). After 150 sweeps the checker records 2,365 strict and 599 neutral translations, ending at **787,584 squares**.

**PROVED local test, with a finite-exact trap.** Holding all other matchings cyclic, replace any one matching by an arbitrary permutation \(f\). Its triangle constraint is \(h_{ij}(f(x)-x)=0\) for each sheet. Its square contribution is \(\sum_x p_{ij}(f(x)-x)\), since each affected square has a unique contact in this matching. At the certified snapshot \(a_{ij}\) is the *unique* least-cost permitted phase at every pair. Therefore every nonidentity change of a single matching raises the square count if it preserves triangle-freeness.

**PROVED star rule.** More generally change matchings at a single common branch \(w\). Write \(t_i(x)=f_{wi}(x)-x\) for their outgoing displacements, also including the fixed outgoing displacements. At source sheet \(x\), a triangle is created precisely if \(t_j(x)-t_i(x)=a_{ij}\) for some exterior pair. The cost at \(x\) is the sum, over exterior pairs \(i<j\), of the number of two-step routes *avoiding* \(w\) with phase \(t_j(x)-t_i(x)\). Every affected square visits \(w\) once, so the total cost is the sum of these costs over sheets. In particular, some strictly improving legal star change with arbitrary permutations exists if and only if some constant outgoing displacement word improves: take one improving sheet from a winning assignment and apply its displacement word to all sheets. This equivalence is for a single edit from a cyclic starting chart.

For an improving word, let \(g\) be the gcd of 56 and all its increments relative to the current outgoing displacements. Applying the word only on a single residue class modulo \(g\) preserves every bijection, since old and new map that class to the same class of images. It makes exactly \(1/g\) of the full change. The operation can therefore leave the translation model while retaining its certified triangle and square properties.

Among **all** pairs of incident matchings and all their legal two-displacement words at the frozen snapshot, exactly two words strictly improve, each by one base square. Using center 46, branches 15,11 and new phases 52,32 on the seven sheets that are zero modulo 8 gives **787,577** physical squares. On this modified chart a second edit at center 38 on branches 33,19 with phases 45,0 on the even sheets gives **787,556**. Its combined change is measured anew since the chart has changed. One deterministic full sweep of exact minimum-weight permutation assignments reaches **787,528**. Only installed states are counted. Triangle constraints and square totals are checked again by direct neighborhood enumeration.

On a separate trajectory, optimizing the full 56-letter outgoing word at a center and installing only improvements, interleaved with single-matching sweeps, gives **785,680**. Temporary word search proposals are internal calculations. The cyclic graph itself stays triangle-free and its square count never rises. A constant shift on a subset of a center's matchings has a concise test: whenever shifting only \(i\) would make a triangle with \(j\), inclusion of \(i\) implies inclusion of \(j\). Feasible subsets are exactly the closed sets of this implication digraph. The cost is the sum of the directed weights across the cut, as implemented in the companion header.

## An unavoidable floor for the entire translation model

**PROVED.** Every triangle-free reciprocal translation chart on these 57 branches has at least **36,288 disjointness squares**. This applies after any number of translation changes, even if they affect all branch pairs.

Put \(s_i=\sum_k a_{ik}\) and \(b_{ij}=a_{ij}-s_i+s_j\) modulo 56. This relabels sheets without changing collisions; the row sums of \(b\) vanish since there are 57 branches and \(\sum_i s_i=0\). Let \(\rho_{ij}\) count the coinciding pairs among the 55 two-step phases from \(i\) to \(j\). Call a pair good when \(\rho_{ij}=0\). On a good pair the 55 phases and the direct one are all distinct, using triangle-freeness. Their sum is 28 modulo 56, but summing the two rows in the new coordinates shows it is \(-b_{ij}\). Hence every good edge has phase 28.

Let \(F\) be the graph of the \(m\) good edges, and \(c_{ij}\) the number of common neighbors in \(F\). All these neighbors supply the same two-step phase zero. On a good pair \(c_{ij}\le1\) and \(\rho_{ij}\ge2c_{ij}-2\). On other pairs \(\rho_{ij}\ge\max(1,\binom{c_{ij}}2)\ge2c_{ij}-3\). Thus, for \(B=1596\) and \(S=\sum_v\binom{\deg_F(v)}2\),
\[
 \sum_{i<j}\rho_{ij}\ \ge\ \max(B-m,\;2S-3B+m).
\]
If \(m\le301\) the first bound gives at least 1,295. If \(m\ge302\), convexity at the most even possible degree list for 604 degree incidences gives \(S\ge2905\), and the second bound gives at least 1,324. The sum of the \(\rho_{ij}\) counts every zero-voltage base square twice and is even, so it is at least 1,296. Multiplying by 28 gives the claimed physical floor. Noncyclic repairs are indispensable even if many local phase choices are optimized simultaneously. [Prior fixed-triangle winding obstruction](../moore57_quadratic_tensors_20261125/CYCLIC-FOUR.md)

## Reproduction

From this directory run the following commands. Each graph starts at the stated initial seed and uses deterministic integer proposals. The optional last argument exports the 89,376 lower-level matching images (one unsigned byte per image in lexicographic branch-pair order). The direct replay checks every degree, triangle and square at the reported checkpoints.

```sh
c++ -O3 -std=c++17 square_descent.cpp -o /tmp/moore-square-descent
/tmp/moore-square-descent interval 320
/tmp/moore-square-descent assignment 1 /tmp/moore29_agent.board
/tmp/moore-square-descent star 20 /tmp/moore29star.board
```

### Extension to all regular groups of order 56

**PROVED.** The 36,288 bound holds for an arbitrary abelian group of order 56, improving to **36,680** when its group sum is zero. Every group of order 56, including nonabelian groups, forces at least **22,008** squares when matchings are left translations in that common group. Thus even a far-reaching repair of this kind cannot remove all the squares. The qualitative regular-group obstruction was previously known. [Smith–Montemanni, *A Moore Graph of Diameter 2 and Degree 57 Cannot Be Constructed Using a Group of Derangements*](https://doi.org/10.3390/math14234318)

For an abelian label group use its sum \(N\) in place of 28. It satisfies \(2N=0\) by inversion. Every good edge has gauged displacement \(-N\); a two-step good path has displacement zero. When \(N=0\), triangle-freeness forces \(c_{ij}=0\) on a good pair. The second bound above improves to \(2S-3B+3m\). If \(m\le287\), \(B-m\ge1309\); at \(m\ge288\) the improved bound is already at least 1,310 by balancing the degree list. Evenness gives 1,310 times 28.

For a general group, project the phases to the abelianization with kernel size \(s\). A good pair traverses all 56 actual group elements once and therefore hits every quotient element exactly \(s\) times. The row-sum gauge in that quotient now gives one fixed projected label, the negative of \(s\) times the quotient group sum, on every good edge. A two-step good path thus lands in the kernel coset labeled zero. For \(s\) even, the direct label of a good pair is also zero in the quotient, consuming one of its \(s\) possible actual labels. The proof only gauges the projected label system; at each endpoint pair the true group counts are partitioned into the translated quotient cosets with unchanged multiplicities.

Here \(s\le14\). If there is one Sylow 7-subgroup, quotienting by it gives a group of order eight whose derived group has order at most two. If there are eight Sylow 7-subgroups, they supply 48 distinct nonidentity elements, leaving only eight elements available for a Sylow 2-subgroup. That subgroup is unique and its quotient cyclic of order seven. Consequently a good pair has \(c_{ij}\le13\): this holds directly for \(s\le13\), and at \(s=14\) the direct label occupies one of the fourteen slots. For a bad pair \(\rho_{ij}\ge c_{ij}-14\) by pigeonhole. Therefore
\[
 \sum_{i<j}\rho_{ij}\ge\max(B-m,\,S-14B+m).
\]
For \(m\le811\) the first bound gives 785; for \(m\ge812\) the second is at least 798, since the minimal \(S\) at 1,624 degree incidences is 22,330. Again the sum is even. A zero-voltage base square in a regular action lifts on all 56 sheets and any other base square on none, so at least \(786\cdot28=22,008\) squares remain.
