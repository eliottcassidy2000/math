# A routed tournament observer: pay for the missing perspective only when asked

This combines the [64-state clock and its two quotients](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), the [two missing rows and fixed apex](tournament_two_missing_rows_second_moment_compaction_20261209.md), the [six-bit Rule 30 optimal readout](rule30_six_bit_optimal_context_compression_20261209.md), and the [pointed fate-table distinction](pointed_fate_tables_and_directional_tournament_probes_20261209.md). The result is an executable **routed observer**, not a proposal to carry every sidecar for every query. The [independent finite replay](../../04-computation/tournament_routed_observer_replay_20261209.js) checks the exact values below.

## 1. Keep the cheapest view and add a conditional question

Use the fixed Hamilton path and write \(x\) for its chord mask, \(c(x)\) for the converse-merged node, \(a(x)\) for the all-chord complement, and \(r(x)\) for path reflection. The fixed chords under \(r\) can be read individually without choosing between reflected tilings. The complement partner \(c(a(x))\) is another observation, not a function forced by \(c(x)\).

For an **order-five** complete observer:

1. Read the node \(c(x)\). Three nodes already determine the reflection orbit and need no repair.
2. For the other nodes read the partner label \(c(a(x))\). Of all resulting ordered pairs, 36 determine the reflection orbit immediately.
3. Only for the two loop pairs \((72,72)\) and \((81,81)\) read the fixed chord \(15\). The remaining representatives are \(6,43\) and \(14,35\), respectively, in the lexicographic six-bit chart. Bit 2 in zero-based indexing, or chord \(15\), differs in both. This completes the 40-state predictor.

The numeric labels use the minimum upper-triangle binary signature over relabelings and converse, as in the preceding note. The repair has a precise shape: a node, a direction on its complement line if needed, then a single comparison at the source–sink apex if the line has collapsed to one label. The two bits for loops are **not** queried on the rest of the board.

When the user asks for one target, one needn't restore the whole predictor. For example, to get the probability that the next uniform tile flip reaches the transitive node at order five:

- If the current node is \(8\), ask the single binary question \(c(a(x))=81\).
- If it is \(64\), ask \(c(a(x))=72\).
- In every other node return zero immediately. In the two branches, return \(1/6\) for yes and zero for no.

The transitive chart is mask 63, so one-flip hits are precisely the masks with one missing bit. The exceptional node fibers above contain 19 of the 64 possible masks. Thus 45 inputs require no extra question, the other 19 require one, and none needs the apex. For the chance of a blue endpoint after one flip the exact analogue needs at most one further bit, and for transitivity at the *second* step at most two. This is output-specific, rather than reconstructing 40 states to answer a yes/no or scalar query.

## 2. Glue the short future to the opposite view at larger orders

Let \(F_1(x)\) denote the one-step histogram of successor node labels, retaining the current label. Let \(m\) be the number of chord flips. Use \(F_1\) as the cheap baseline at orders 6 and 7. A second full future histogram is not needed: if \(F_1\) is ambiguous, ask for bits of the complement-partner label, and use individual fixed chords to resolve residual ambiguities.

| order | reflection states | distinct \(F_1\) values | ambiguous \(F_1\) classes | unresolved pairs after complement label | after one selected fixed chord on each pair |
|---|---:|---:|---:|---:|---:|
| 6 | 544 | 512 | 29 | 6 | complete |
| 7 | 16640 | 16154 | 450 | 17 | complete |

At order 6 the same fixed chord \(25\) (position 5 **zero-based** in the six-vertex free-chord list) separates all six pairs. At order 7 choose a chord per pair from the fixed chord list \(17,26,35\). All remaining classes have size two, so one selected fixed comparison is sufficient; selection is known from the preceding label, not transmitted separately. These routes make the second read independent in precisely the places where its information is needed. If a display cares only about one first transition probability and has the histogram, the second read is bypassed altogether.

A more economical implementation permits each of these **binary questions**: (i) read one reflection-fixed chord, (ii) test membership of the complement-partner node in any specified subset. The subset and chord may depend on prior answers. For each current candidate set \(S\), enumerate those splits, and for remaining depth \(d\) minimize
\[
 C(S,d)=w(S)+\min_q\{C(S\cap q,d-1)+C(S\setminus q,d-1)\}
\]
over nontrivial questions; use zero at a resolved set and infinity for an unresolved set at depth zero. Weight \(w\) by the number of actual tilings in each orbit (one or two). The smallest possible maximum depth on \(S\) is at least \(\lceil\log_2|S|\rceil\). Testing this depth first attains that information lower bound on **every seed class** examined at orders 5, 6, 7. Among trees at this depth on each class, the same recurrence gives the minimum mean extra cost. This charges questions beyond the named baseline, not the computation cost of that baseline or the cost of a complement-membership oracle.

| order | baseline | max extra bits | exact mean extra bits, uniform labelled tiling | tilings paying zero extra |
|---|---|---:|---:|---:|
| 5 | node | 3 | \(151/64\) | \(4/64\) |
| 6 | node and first histogram | 2 | \(123/1024\) | \(909/1024\) |
| 7 | node and first histogram | 3 | \(1942/32768\) | \(30941/32768\) |

Both the baseline views and the two follow-up probes are reflection invariant. Once a reflection orbit is decoded, the next-transition distribution and all longer node-sequence probabilities are exact.

## 3. A second implementation using nothing but future reports

Some settings expose outcomes but do not expose the complement switch. Here there is a different working conditional merge. Write \(K\) for normalized single-flip adjacency, \(D_b\) for multiplication by the indicator of node label \(b\), and \(v_c\) for the indicator of label \(c\). The second read is the *joint* two-step observation
\[
   J_{bc}(x)=(K D_b K v_c)(x).
\]
Record it only if the first histogram cannot yet answer the desired forecast. Summing over \(b\) would produce just the two-step marginal; that is not the read used here. Direct enumeration sums the successor histograms over first moves with a given \(b\). The labelled array \(J\) resolves every first-step ambiguity at orders six and seven. This computation never observes the full refined first-step state of the intervening random neighbor, only its visible node label and the following visible label. It is therefore a way to realize the earlier minimum 544/16640-state refinement from **observable finite traces**. At order five one step already suffices.

Thus there are two exchanges between techniques: a rare anchored comparison can replace an entire next depth of time observations, or a mixed two-time moment can replace all physical relabeling probes. Route according to which action is cheap in the experiment instead of assuming every observer can measure everything.

## 4. A completion rule at any size or for any observable

For the fixed-path chart at arbitrary order, an unconditional fallback uses the geometry of reflection itself. Enumerate the reflection-fixed positions and the reflected pairs, once in a public order. For each pair \((p_j,q_j)\), first read the invariant difference \(e_j=x_{p_j}\oplus x_{q_j}\). Where \(e_j=0\), the common bit is an invariant conditional read; where \(e_j=1\), a lone bit is not invariant. If there is any unequal pair, use the first one as a shared frame and set its first bit to zero by choosing the representative. For every other unequal pair retain only the relative bit \(x_{p_j}\oplus x_{p_*}\), invariant because reflection flips both when both pairs are unequal. Along with the fixed-position bits this recovers the whole orbit. If there are \(k\) pairs, the residual cost after the equality pattern and fixed bits is exactly \(k\) bits when all pairs are equal, and exactly \(k-1\) otherwise: the indicated fibers have \(2^k\) and \(2^{k-1}\) orbits, respectively. No side signal carries an unnecessary absolute phase.

In any finite implementation including the small cases, given a specific invariant target, use the *target value* as the stopping rule: if all candidates already agree, return that common value. The decision-tree recurrence is the same, but its base case is equality of the requested output, rather than a singleton state. Use the conditional reflection codec as a guaranteed completion when the cheap observational panel lacks a separating test. The question becomes which probe to buy for this target rather than which full encoding to insist on for every target.
