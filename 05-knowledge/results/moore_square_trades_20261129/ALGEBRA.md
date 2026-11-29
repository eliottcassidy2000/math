# Removing squares by reciprocal matchings on 3,250 marked cycles

**FINITE-EXACT.** Two independent triangle-free 57-regular constructions have the same 92,625 disjoint pairs at every accepted trade. The first starts at the preceding interval example and passes below the universal bipartite square floor. The second preserves a whole Moore neighborhood tree and the complete system of reciprocal matchings between branches, and reaches **778,680** squares. A separate snapshot of the second track is strictly frozen at all 1,596 single matchings, including arbitrary nonlinear replacement permutations. Two synchronized matching trades escape that snapshot. None of these graphs is a Moore graph. [Marked cycles and disjointness graphs](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) · [Reproducible descent and independent square/triangle checks](square_descent.cpp) · [Compound trade and trap checks](translation_cut.hpp)

## From the bipartite interval to a genuinely nonbipartite graph

Start with two parts of size 1,625 and use the translates of the offsets \(0,\ldots,56\) as the 57 matchings between them. The initial graph has 47,547,500 squares. Replacing a cyclic offset simultaneously in its forward and inverse matching maintains simplicity, both degrees, and bipartiteness. If \(c_t\) is the nonzero difference multiplicity of the chosen offsets, the number of squares is \((1625/2)\sum_{t\ne0}\binom{c_t}{2}\). The 122 strictly improving offset replacements in the replay give 1,795,625 squares.

Next take an induced pair of edges \(uv,xy\) and replace it by \(ux,vy\) only when each new edge has zero common neighbors at its ends and the square count strictly decreases. Write \(C=A^2\), and let \(P=A^3\). The number of destroyed squares is \(P_{uv}+P_{xy}-2(2d-1)\); the number of created squares is \(P_{ux}+P_{vy}-2(C_{vx}+C_{uy})\). The subtraction for the new edges removes the three-step routes using one of the old edges. The other two cross edges are absent, so no destroyed or created square is counted at both traded edges. Degrees stay fixed, and the two disjoint new edges cannot create a triangle together.

After 320 million deterministic proposals, 64,244 strict trades leave **885,226 squares**. Any bipartite 57-regular graph on 3,250 sites has sides of size 1,625. Its two-step routes through the opposite part force at least
\[
 1625\binom{57}{2}-\binom{1625}{2}=1,274,000
\]
squares, by \(\binom c2\ge c-1\) on each same-side endpoint pair. The resulting graph is therefore nonbipartite under every possible repartition. This count already falls below the bipartite floor after three million proposals. A second replay starts at the original interval graph and uses individual two-edge trades throughout. After one million proposals, 78,323 strict trades leave 1,111,462 squares, already crossing the bipartite floor. After 40 million proposals, 115,427 strict trades leave **936,020 squares**.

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
/tmp/moore-square-descent rawinterval 40
/tmp/moore-square-descent assignment 1 /tmp/moore29_agent.board
/tmp/moore-square-descent star 20 /tmp/moore29star.board
```

The [order-56 quotient theorem](GROUP-BOUND.md) extends the cyclic obstruction to arbitrary groups and includes a separate bound for arbitrary permutations within two blocks. The regular-group exclusion at zero was previously known. [Smith and Montemanni](https://doi.org/10.3390/math14234318)

## How many old contacts must a complete repair destroy?

**FINITE-EXACT lower bound.** Starting from the one-matching minimum at 787,584 squares, *any* square-free graph on the same leaf labels must delete at least **30,167 original leaf edges**, in at least **539 distinct interbranch matchings**. It may add arbitrary edges or break the group action completely. In particular, a sequence confined to a small permanent list of exceptional branch pairs cannot finish this chart.

For each pair of branches and each phase, collect the \(r\) old two-step routes having exactly this phase. The 89,376 pair-phase bins have sizes 0,1,2,3,4,5 with respective frequencies 26,360, 41,436, 18,572, 2,836, 168, 4. Any two of the \(r\) routes together give a square for every starting sheet. Consequently at least \(r-1\) routes must be broken; their intermediate branches are different, so their required edge deletions cannot coincide inside this one bin. This holds for old branch matchings touched and, for each starting sheet, for actual old leaf edges deleted.

Give the bins with \(r\ge2\) the nonnegative integer weights in [the certificate](route_weights.txt), zero outside its listed support. The sum of weight times \(r-1\) is 538,694,420, while the largest sum of weights on any old base edge is 999,999. Therefore the number of matched branch pairs changed is at least the ceiling of their ratio, namely 539. For physical edges repeat the inequality on each of the 56 sheets. An individual old leaf edge appears once over the 56 lifts of each incident bin, so the denominator stays unchanged while the numerator gains the factor 56. This gives 30,167. The certificate came from a linear program on route deletion, rounded down and checked in integers.

To replay the certificate, export the original frozen chart without applying the subsequent edits and run the standard-library verifier.

```sh
/tmp/moore-square-descent cut 0 /tmp/moore-frozen.board
python3 -B route_cover.py /tmp/moore-frozen.board
```
