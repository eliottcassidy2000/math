# Exact colored geodesics and inversion of tournament cut histories

There are two archived graphs, distinguished in [the corrected explainer](https://github.com/eliottcassidy2000/math/blob/main/03-artifacts/explainers/09-metagraph.md). In the physical metagraph a blue or black line joins bitwise complementary tilings over a fixed spine, and is blue iff the tilings are fixed by reflection. In the older single-arc graph there is a different SC-preserving versus SC-changing edge coloring. Call the latter a rib crossing to avoid confusing the two. We compute exact rib counts on shortest local walks and give a separate inversion theorem for physical lines.

## The topology and its cuts

Fix the marked directed Hamilton path $1\to2\to\cdots\to n$. Start from the transitive orientation and reverse any set `S` of nonconsecutive pairs `(i,j)`, `i<j`. For each reversed pair record the interval of cuts $\{i,\ldots,j-1\}$. A cut `c` remains a strong-component boundary exactly when no interval covers it. In fact the path ensures forward reachability. A backward arc straddling a cut creates a directed cycle containing both vertices adjacent to that cut. Conversely, an uncovered cut has all crossing arcs forward.

Give the vertices the upper-set topology for the reachability preorder; see [May's notes on finite spaces](https://math.uchicago.edu/~may/FINITE/REUNotes2010/FiniteSpaces.pdf#page=4) for the general correspondence. Its open sets are the final unions of ordered strong components. Thus a component partition with `k` blocks gives exactly `k+1` open sets, and a reversed arc can only delete open sets in this chart. The transitive tournament yields a chain topology, not the discrete topology. The full anchor comparison is empty digraph (discrete), transitive tournament (chain), strong tournament (indiscrete), for $n\ge2$ with the strong endpoint available for $n\ge3$. A finite sample cut from the standard order topology on the real line is discrete; the finite-chain topology here is a different intermediate topology.

The reachable levels are precisely the interval partitions with each block of length one or at least three. For a nontrivial block $I=[a,b]$, flipping `(a,b)` alone covers exactly its cuts. Length two is impossible, as two tournament vertices do not form a strong component. A partition with `b` nontrivial blocks costs exactly `b` flips from the transitive tournament: no reversed edge crosses a target boundary, and every nontrivial block needs one. Moreover each shortest marked walk uses *only* the endpoint arc of each nontrivial block, in some order. The proof is that one interval alone can cover its whole block only by having its endpoints.

This minimum `b` also holds without marks for the target component profile: lift a length-`d` local graph walk back to a sequence of flips on one named transitive tournament. Each final strong block contains a reversed arc relative to that initial total order, hence $d\ge b$. At equality every block has exactly one such reversed arc and is already strongly connected in its induced order, so that arc is its endpoint pair in the induced order. The blocks need not have been consecutive a priori, but no reversed edge is available for an inter-block pair: all these directions agree with the initial total order, so each block must indeed be consecutive. Projecting the marked walks introduces no repeated consecutive vertices because their component count strictly drops. The same argument works for the converse quotient of the local graph, where the target order is allowed to be read backwards.

## All possible rib counts on shortest local walks

Reflect intervals through $i\mapsto n+1-i$. Let `p` count pairs of distinct reflected nontrivial target blocks, and `u` count the nontrivial target blocks whose reflections are absent. A centered block, if present, does not enter either count.

On a shortest walk, an intermediate tournament is self-converse exactly when its selected nontrivial blocks form a reflection-invariant subset. Necessity: a converse isomorphism reverses the totally ordered strong components, so their ordered sizes must be palindromic. For interval blocks, that is equivalent to reflection invariance. Sufficiency: in a reflection-invariant selected subset, the reversal of the original vertex order is itself an anti-automorphism, because it preserves the set of endpoint pairs. Consequently:

- If (u=0,p=0), all flips preserve SC.
- If (u=0,p>0), the possible rib counts are exactly (2,4,\ldots,2p).
- If `u>0`, the possible rib counts are exactly (1,3,\ldots,2p+1).

Proof: an SC-to-NS departure uses the first half of a reflected pair, or the first unmatched block. A return closes the last open pair, and cannot happen after an unmatched block is selected. In the palindromic case with some pair, at least one departure and return is inevitable, and at most `p` excursions are possible. Every number of excursions is realized by batching the `p` pairs into the desired number of nonempty batches, selecting all first halves of a batch then all their partners. In the nonpalindromic case, make the desired number of completed excursions with pairs, select an unmatched block, and finish with everything else. A centered flip can be placed anywhere and never changes the color count. This classifies the possible parity and cost of changing viewpoint without assigning SC a false monotone direction.

## Triangle weight tracks a different quantity

Globally, suppose a flip reverses (a\to b) with (a\in A), (b\in B), where (A,B) are different strong components in their forward order. It destroys no directed triangles and creates exactly
$$
 d_A^+(a)+\sum_{A<C<B}|C|+d_B^-(b).
$$
Indeed a new triangle is (b\to a\to v\to b), with `v` in `A`, `B`, or an intervening component. If the sum is positive, every component in that interval merges, and no others do: one such triangle connects the endpoints, all intervening vertices, and by strong connectivity the two entire endpoint components. If the sum is zero, the only possibility is swapping two adjacent singleton components. Hence every single flip that genuinely merges components strictly increases the cyclic-triangle count. Every flip that splits a component strictly decreases it, by reversal of the same argument. A flat flip can do either, or neither.

These local color/status examples are genuine isomorphism-class edges. Write `ij` for reversing arc (i\to j) from the transitive orientation.

| n | selected arcs | add | color | reachability | triangles |
|---|---|---|---|---|---|
| 3 | none | 13 | preserves SC | coarsens | 0 to 1 |
| 4 | none | 13 | crosses rib | coarsens | 0 to 1 |
| 5 | 15 | 14 | preserves SC | flat | 3 to 4 |
| 6 | 16 | 13 | crosses rib | flat | 4 to 4 |

The first two follow from the reflection criterion. For the third, both tournaments are strong, and the anti-isomorphisms in one-line notation are `(5,4,3,2,1)` and `(1,5,4,3,2)`. For the fourth, the endpoint-only board is self-converse by reflection. After both reversals, the two highest-outdegree vertices (2,3) would have to map to the two lowest-outdegree vertices (5,6), with $2\mapsto6,3\mapsto5$ to reverse the arc. Vertex (1) would have to map to (4) by outdegree. But $1\to2$ and $4\to6$, so this is impossible. The same degree argument works with `(1,n),(1,3)` for every $n\ge6$, using `(n-1,n)` as the lowest pair and `n-2` in place of (4).

## Exact lift to a prescribed finer or coarser level

From an arbitrary marked reversal set `S`, prescribe a realizable interval partition $\mathcal B$. Let `r` count arcs in `S` crossing a boundary of $\mathcal B$, and `s` count nontrivial target blocks whose currently internal arcs do not cover all their interior cuts. Then distance to this entire level is exactly `r+s`. The `r` external reversals must be undone. After that, every deficient block needs at least one internal change and its endpoint reversal repairs all its deficits at once. Already complete blocks need no change. This is a point-to-level formula, not just a count of cyclic triangles, and it retains exactly the internal versus external information needed to lift a topology edit.

## Physical lines: invert the entire two-endpoint topological history

For a physical line, write $S$ for the backward chords at endpoint A, and $S^c$ for those at endpoint B. Start with the same forward spine at both ends and activate backward chords by increasing span $d=j-i$, $2\le d\le n-1$. Let $b_A(c)$ and $b_B(c)$ record the first span at which cut $c$ disappears. Write infinity if it survives. [Gauss's first-shell theorem](https://github.com/eliottcassidy2000/math/blob/2643c765a9a801323cfa57617ff0bea9350826ed/research/metagraph_cut_birth_first_shell_20261213/README.md) reconstructs the span-two bits; the following inverts all shells, including what cannot be reconstructed.

At span $d$, index bits $x_i=1[(i,i+d)\in S]$, $1\le i\le n-d$. At cut $c$, the eligible indices are the interval
$$
 W_{d,c}=[\max(1,c-d+1),\min(c,n-d)].
$$
For endpoint A impose no condition if $d>b_A(c)$, require a $1$ somewhere in $W_{d,c}$ if $d=b_A(c)$, and require every bit of $W_{d,c}$ to be $0$ if $d<b_A(c)$. For B use the same conditions with $0,1$ interchanged. These are necessary and sufficient simultaneously: before the prescribed birth all candidate chords on that side must miss the cut, and at birth at least one must cover it. Nothing afterwards matters. Thus the inverse image is a Cartesian product of independent shell solution sets.

**Exact count without enumerating orientations.** Consolidate the universal clauses into forced bits. For each existential clause on $[l,r]$ demanding symbol $\epsilon$, fold its demand into $L_\epsilon(r)$, the maximum such $l$ at right endpoint $r$; use zero if there is no demand. Scan the bits left to right. The state is the last position of the opposite symbol and the current bit (equivalently, the last position of each symbol, one of which equals the current scan index), with zero denoting no prior occurrence. At step $r$ choose an allowed bit, update its last occurrence, and keep the transition iff both last occurrences are at least $L_0(r),L_1(r)$. There are $O(n-d)$ live states at each position. Count the ways by integer addition. The unrestricted count is the product across shells.

For the **blue** count, impose $x_i=x_{n-d+1-i}$ in each shell. Fold each interval of bit indices by $i\mapsto\min(i,n-d+1-i)$. The image is again an interval, because successive indices map to positions differing by one. Universal and existential conditions of a given sign transfer exactly. The same scan on the shorter word counts blue tilings. Subtract from the unrestricted count to obtain black tilings. Total time is $O(n^3)$ arithmetic operations on the integer counts (distinct from bit complexity). For a physical unoriented line, order the two distinct histories canonically and count with that labelling. If they coincide, divide each tiling count by two, since no chord tiling with at least one free bit equals its full bit complement.

This gives an exact finite test using only topological events, from the first shell through the late chords whose orientations either remain free or become coupled by reflection. It does not confuse the resulting intervals with single-arc edges or assign a total order to the original physical line multigraph.

### Finite replay
For every tiling at orders 3 through 7, group by the ordered pair of birth histories and compare the total and reflection-fixed multiplicities against the scan above. The counts of history pairs were 2, 8, 56, 394, 2684, with maximal fiber sizes 1, 1, 2, 16, 256. Every grouped multiplicity agreed on both reads.

## Mean query cost of the forward read

Euler's buffered rule queries a chord of span \(s\) if, at the start of that shell, any cut it crosses is still missing a color. For uniform complementary lines its expected query count is \(C n+O(1)\), where \(C=2.093453046186275\ldots\). This is the cost of this specific query rule, not a claim of optimality over all algorithms.

For an interior chord, translate its cuts to \(1,\ldots,s\) on the infinite marked spine. Let \(W_c\) be the set of chords of spans \(2,\ldots,s-1\) which cross cut \(c\). The queried event is the union of events that \(W_c\) is monochromatic. At \(s=2\), the probability \(p_2=1\). Otherwise inclusion–exclusion gives
$$
p_s=\sum_{\emptyset\ne J\subseteq [s]}(-1)^{|J|+1}2^{\,k(J)-|\bigcup_{c\in J}W_c|},
$$
where \(k(J)\) counts components of the hypergraph of the selected sets on their union. All bits in each component must share a color, with independent choices on different components. At span three, four successive span-two bits must alternate to avoid a query, hence \(p_3=7/8\). The next probabilities are \(p_4=205/1024\), \(p_5\approx0.01755046844482422\), \(p_6\approx0.00069415359757841\).

For each shell, only \(O(s)\) chord positions are affected by the ends. Every cut has at least one available chord of each smaller permitted span, so the probability that any given boundary chord is queried is at most \(\min(1,s2^{3-s})\). The same bound applies in the bulk. Consequently the total endpoint discrepancy is bounded by the convergent sum of \(O(s)\min(1,s2^{3-s})\). Changing the number of span-\(s\) chords from \(n-s\) to \(n\) also costs a bounded total error. This proves \(C=\sum_{s\ge2}p_s\); using labelled tilings instead of unoriented lines does not change the average because the query rule is invariant under bit complement. In the infinite-spine formula \(|W_c|=\binom{s}{2}-1\), giving the much faster tail bound \(p_s\le s\,2^{2-\binom{s}{2}}\). Evaluating the hypergraph terms through span 10 leaves a tail less than \(1.3\cdot10^{-15}\).


### Online rather than buffered within each span

Instead, inspect a given span from left to right and reassess before *each* chord. The exact leading cost falls to \(1.766744487316088\ldots n+O(1)\), with the same endpoint and tail estimates. In the hypergraph formula, for the chord starting at 1, enlarge each \(W_c\) by earlier span-\(s\) chords (those with starts at most zero) that cover \(c\). An earlier covering chord was either queried, or was skipped because the cut was already settled, in which case revealing that bit cannot change its settled state. Thus a cut's exact unresolved test remains monochromaticity of the enlarged window. The first three online probabilities are \(1,21/32,845/8192\) at spans 2, 3 and 4, respectively. Inclusion–exclusion through span 10 yields the constant quoted above. This proves the rate of the left-to-right rule, not its optimality.
