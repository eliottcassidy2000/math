# Weighted erasure budgets for graphic Pascal charts

Start with the [three-state graphic restriction enumerator](https://github.com/eliottcassidy2000/math/commit/9909440bc55932ff856cf0d105ab5b16de3b7aec) and Euler's [noiseless/one-erasure refinement](https://github.com/eliottcassidy2000/abstract-structures/commit/fa39fe1d9da88f55ce206dfeccc10ed2112f73e9) and [uniform distance classification](https://github.com/eliottcassidy2000/abstract-structures/commit/dda1d940ac352fffbf2d774fadf164acbe59ded2). The clean point is worth making explicitly: a maximum graphic bank spans, since an independent additional read could otherwise be added as a bridge, so every omitted value is an exact linear combination of retained values.

Here the reads can have unequal positive integer erasure costs w_i, separate nonuniform acquisition weights, and forced inclusions or exclusions. For every integer D≥1, there is an exact radix dynamic program to count or optimize full-rank graphic restrictions from which **every erasure set of total cost <D** can be recovered. For unit costs this also gives the usual minimum-distance test for corrupt values of unknown locations. For general weights we assert the exact *erasure* criterion, not a converse for unknown corruptions in a weighted metric. Scope is the prime-field model, not the integer Gilbreath recurrence.

## Why the budget glues

For a graph cut code, the smallest nonzero support cost is the least weight of an edge cut that splits some component. A potential with at least two distinct values in a component has support containing a nonempty such cut (use the vertex subset of one value), and every cut occurs using a two-valued potential. For a given graphic restriction of rank H, full-word recovery after an erasure is equivalent to deleting a set that contains no nonzero support: otherwise two codewords coincide on all remaining reads. Multiplying a coordinate by a nonzero scalar has no effect on cost. A tree edge alone, a cut in a separate component, and a cut of the glued graph must all be paid in this same metric.

A parallel bank acts as one edge with weight equal to the sum of its copies. A subdivided path has two types of cuts: those leaving its old endpoints on different sides can be minimized inside the path with one crossing, at the weight of its cheapest edge; with endpoints on the same side a nonempty cut of that path has at least two crossings and can attain the sum of its two cheapest edges. The latter is realized by assigning a different value just to the contiguous internal segment between those edges, with every old vertex fixed. An isolated cycle similarly pays exactly the sum of its two cheapest edges. These statements remain valid when several paths attach to the same old vertex: with old vertex values fixed, their interiors are independent. Over F_2, the same-side case merely says a nonempty even number of crossings, so the argument does not require an odd characteristic.

Equivalently, in the signed linear relation for one thin block, a nonzero through-input can be realized with a single supported read, at the cheapest weight. Zero through-input with nonzero interior needs a pair, and any pair is possible since both coefficients are units. This proves the interface formula independently of choosing an endpoint orientation.

## Exact radix states and transitions

Use the same P=pM, H=tM+J chart. Each read port carries three allowed states with weights in a commutative semiring: deleted (D₀), present as a bridge with no cut below D (C), or present on a cycle with an effective through-weight w∈{1,…,D} (N[w]). Effective weights are capped at D. The C state needs no separate effective weight because an isolated bridge can only pass if its weight is already at least D. Initially D₀ is the deletion option, C is the retained option if w_i≥D, and N[min(w_i,D)] is the retained option. A mandatory read has D₀=0, and a forbidden read has both retained options zero. Semiring weights can count all banks, or carry scores and counts of ties. Capital D is the threshold, not the deletion state D₀.

The local graphic classification supplies all possibilities:

| digit | base state | allowed local retained reads, and output |
|---|---|---|
| t=0 | D₀ | none |
| t=0 | N | at least one, all in N states; output the capped sum |
| t=0 | C | one in state C, or at least two in N states with sum ≥D |
| t≥1 | D₀ | exactly t in C states |
| t≥1 | N | exactly t+1 in N states, the two smallest weights sum to ≥D; output the capped smallest |
| t≥1 | C | exactly t+1 in C states, or exactly t+2 in N states with the two-smallest sum ≥D |

Unavailable counts are zero. In the last row the second option is an isolated cycle, not a pass-through port. All unselected reads are in D₀. At the single-column base the full-rank answer is its C state only.

For the rank condition, every nonzero-digit block contributes its t private ranks if and only if it keeps at least t entries, and then contributes one base column exactly when active. This follows by eliminating the Vandermonde private slots; with fewer than t entries they project to smaller rank. Thus the full-rank recursion is exactly minimum t locally plus full rank in the selected base. The arithmetic through-weights propagated by the table give the exact minimum cut condition by the previous section. Construction proceeds in reverse, and the states for a fixed final bank are uniquely determined by which blocks are active, its bridge/cycle labels, and its minimum or sum port weights. Accordingly no multiplicity is added for isomorphic graph pictures.

To implement the block aggregation, scan its p children and keep counts of selected entries, their two smallest N-weights, and their capped sum when needed. This is polynomial in P and D (pseudo-polynomial if the threshold and costs are written in binary; for unit cost D≤P suffices). The count lives in the chosen semiring; forbidden outcomes need no search. The unpriced uniform maximal cardinality reduces to Euler's distance thresholds, but this scheme also handles protected or unavailable positions that block simple repetition.

## A concrete weighted separation

Over F3 at period 9, give last-digit values 0,1,2 in *every* block the respective erasure costs 1,3,4. For H=4 or H=5, any target above 4 forces each block active, since no raw read alone can safely supply a bridge. The base is respectively three parallel edges or a triangle; all are noncoloops, so every retained block is thin. The unique maximizing bank in each case keeps costs 3 and 4 in each block (it is also the unique bank attaining the stated maximal distance).

- At H=4 the graph consists of three two-edge paths in parallel. The local pair cost is 7, and the base cut costs 3+3+3=9. The weighted distance is 7.
- At H=5 the paths subdivide a triangle. The local pair cost is again 7, but the base cut can choose two edges and costs 3+3=6. The weighted distance is 6.

No alternative bank exceeds these values: a thin path has minimum capacity at most 3 and local pair cost at most 7. Equality at H=4 requires each local pair to have cost 7, while equality at H=5 requires all three path minima to be 3. Independent checked enumeration over all 27 thin banks and all nonzero messages gives exactly (7,6), each with one maximizer. Thus matching block inventories and matching local fault budgets do not determine the weighted global guarantee.

## Three archive connections

- [Event-preserving weighted Vitali deletion for Erdős #50](https://github.com/eliottcassidy2000/math/commit/c66bda22c3427d0c611000ecedd31657037e7df8): deletion there keeps the marked prefix event; here puncturing keeps the rank and named read constraints, rather than changing the object being certified.
- [Finite tournament metagraph reliability census](https://github.com/eliottcassidy2000/math/commit/89888c7170fcc0dbc5d03395e3272f1340bed475): a connectivity calculation on the quotient is a distinct observable from the underlying state count. Here the exact graphic observable is cost of a least disconnecting erasure; it is not the same as counting retained reads.
- [Schur-positive sparse moment stability near zero](https://github.com/eliottcassidy2000/math/commit/1ecff48d6398638ec4079f8516a8ac551fa51cc9): exact identifiability and stability are separate. A clean spanning bank witnesses the former; the cut-cost interface is the extra invariant for the latter in the erasure metric.
