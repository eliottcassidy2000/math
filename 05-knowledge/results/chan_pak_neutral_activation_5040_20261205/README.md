# Chan–Pak neutral activation: the 5040 / 10080 test

## Principle and result

The 19-resurrection phenomenon suggests that "do nothing to the current objective" is not the same as "do nothing to the next move." For tournaments this is now a theorem with no hypothetical prime or conjectural continuation.

For each \(k\ge1\), let \(T_k\) replace vertex 0 of the six-vertex labeled tournament of mask 1336 by a directed transitive chain of \(k\) vertices. The outside labels 1 through 5 are retained. In the mask, the lexicographic pair \(i<j\) gets bit 1 when \(i\to j\). Write \(a=\{2,3\}, b=\{4,5\}\) for two outside arcs. Then with
\[
h_k=12\cdot3^k+9\cdot2^k-11
\]
the four orientations have the values
\[
\begin{array}{c|cc}
 &b\text{ unchanged}&b\text{ reversed}\\\hline
 a\text{ unchanged}&h_k&h_k-(2^k-2)\\
 a\text{ reversed}&h_k&h_k+2 .
\end{array}
\]
For **every** \(k\ge4\), no single arc reversal of \(T_k\), including inside the chain or incident to it, has height \(h_k+2\). So the zero-height first move is indispensable for a two-flip repair confined to the interval from \(h_k\) to \(h_k+2\) from these boards. For \(k=4,5,6,7\), no arbitrary single vertex addition has height \(h_k+2\) either (all comparison rows checked; the only gains \(\le20\) are the source and sink, both zero). A deletion never increases Hamilton path count by the insertion lemma below. In those four cases two moves are therefore optimal even among the full three-move alphabet. This is a family of verified neutral activations, not a claim of coverage of all heights.

The first heights are \(43,133=7\cdot19,385,1105,3193,9313,27385,\ldots\). At \(k=4\), the jump is \(1105=5\cdot13\cdot17\to1107=27\cdot41\), from a Carmichael number to the next odd height. The \(h_k+2\) board stays in the same growth family (add a vertex to its chain for the next k, or delete a chain endpoint to retreat). That gives two genuine rails, not two numerical lists assembled independently.

## Proof of the marked square and the no-single-flip claim

For a chain of length k, choose an ordered outside permutation and specify its occupied insertion gaps for the chain runs. With j nonempty gaps, their chain allocations are arbitrary surjections onto j labeled boxes; inside any box the chain order is forced. Write \(J_j(k)=j!\,{k\brace j}\). Thus the path total is \(\sum c_j J_j(k)\) where \(c_j\) is the count of legal skeletons with j occupied gaps. Direct enumeration of outside orders and gap choices gives the vectors, omitting zeros:
\[
(43,45,12),\quad (43,45,12),\quad(43,44,12),\quad(45,45,12)
\]
in order \(T_k,T_k^a,T_k^b,T_k^{a,b}\). Use \(J_1(k)=1\), \(J_2(k)=2^k-2\), \(J_3(k)=3^k-3\cdot2^k+3\).

**Outside flips.** The only change vectors on the original board having any positive coefficient are \((-6,9,6)\) and \((-10,4,4)\); each yields strictly more than 2 for \(k\ge4\). Every other vector is coordinatewise nonpositive. The replay lists all ten.

**Inside flips.** Reversing a consecutive arc in the chain just gives another total order. A reversal of a longer span makes a directed triangle, and any of its three paths extends by deterministic insertion to the whole substituted block. Thus the one-run contribution alone goes up by at least \(43(3-1)=86\); no other run-count contribution drops. The last fact follows by fixing any partition of the block into j labeled nonempty subsets: each induced tournament has at least one directed Hamilton path, whereas the transitive block had exactly one per subset. More generally this proves that any vertex addition with the same outside signature, even with arbitrary comparisons to the existing chain, has height at least \(h_{k+1}\).

**Mixed flips.** Single out the clone endpoint w. There are L chain vertices before w and R after it. For each of the five possible external endpoints, enumerate the ordered outside vertices together with w. At any gap insert none, an L-run, an R-run, or an L-run followed by an R-run. There is no other legal local form. This gives a signed coefficient table \(D_{i,j}\) for the difference before and after the mixed flip, with actual gain
\[
\sum_{i,j}D_{i,j}J_i(L)J_j(R).
\]
The replay generates these integers without constructing large boards. For \(\bmod 5040\) the vector of \(J_i(t)\), \(0\le i\le7\), has preperiod 4 and period 12. For \(\bmod 10080\) it has preperiod 5 and period 24. This can be checked by the exact recurrence \(J_i(t+1)=i(J_i(t)+J_{i-1}(t))\), starting from \((1,0,\ldots,0)\). At large L+R a finite representative band suffices: if one argument is below the preperiod keep it exactly; otherwise retain each residue and use a representative long enough to realize them both. With modulus **5040** only the endpoint w at the start of the chain, external label 1, and \(k\equiv3\bmod12\) survive as possible +2 gains. With modulus **10080** not a single type survives. Small k from 4 through 34 are checked directly. Here the old superabundant successor really does retain enough information to settle a test that 5040 almost settles. This is a new use of their factorizations in the certificate, not a claim that record status causes the result.

**Deletion and finite additions.** Given a path on the old vertex set and a new vertex, scan for its first out-neighbor on the directed path and insert immediately before it; if it never wins append it. The previous vertex (if any) points to the new one. Insertion is injective since deletion recovers the path, so an induced deletion cannot increase the total. The independent attachment checker uses exact subset/last-vertex counts for every comparison row at k=4,5,6,7.

## The larger arithmetic heights, by real vertex additions

A separate eight-vertex mask 129171576 has prefixes on six, seven, and eight vertices of heights \(23\to37\to63\). An ordered join forces a Hamilton path to traverse the blocks consecutively and multiplies their counts. A four-vertex mask 4 has 5 paths, so append it a vertex at a time to reach \(315=5040/2^4=63\cdot5\) from 63. For mask witnesses for the further factors, use \((n,\text{mask})=(3,2),(4,4),(5,12),(5,41),(6,16),(6,24)\) for \(3,5,11,13,17,23\). The factor 19 has witness \((6,20)\). Append these factors by ordered joins, keeping all intermediate vertex additions legal, to reach
\[
160626866400/32=5019589575
=315\cdot3\cdot5\cdot11\cdot13\cdot17\cdot19\cdot23 .
\]
Or start at the neutral-switch family's \(h_2=133=7\cdot19\), then use the remaining factors. The large divisor rival is therefore a prescribed height reached from above 21 along literal moves. But multiplying every count also multiplies the gain of every copied flip: a +2 in one block becomes +2 times the other blocks' product. Direct ordered joins do not give the \(+2\) repair at this target.

## What an induction must keep

Earlier [25-to-27 work](https://github.com/eliottcassidy2000/math/tree/873aec966c4ee8d67409d70ea9a58f826e340f05/05-knowledge/results/square_sum25_chanpak23_renewal_20261202) already showed that a board hitting the correct height can have the wrong next move. Here the loss survives even if you keep the *entire chain-growth sequence* \(h_k\), not just its first count. The missing state is a neutral orbit and its response table. Prior [prime-19 suspension](https://github.com/eliottcassidy2000/math/tree/4bc10154e380258dcca8eb4bf66b2fc7b29382ef/05-knowledge/results/prime19_record_phase_20261205) suggested this deliberately: collapse a coordinate only after checking that all later edits commute with the collapse. A viable covering strategy would need a way to prescribe the center height while retaining such a neutral activation. This construction isolates that selector problem; its exponential rails alone are too sparse. [Chan–Pak's conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains the global target.
