# Named triangle and Hamilton decks have identical fibers

For every labeled finite tournament T let C_3(T) be the set of named cyclic triples, and let the named Hamilton deck consist of H(T[S]) for every S. These two maps have exactly the same fibers, not merely the same single-arc preserving moves. In fact C_3 determines the full named simple directed cycle count deck, with both even and odd lengths.

The reverse implication follows because a three-card has 3 Hamilton paths if cyclic and 1 if transitive. For the forward implication use Theorem 2 of [Boussaïri, Ille, Lopez and Thomassé, The C3-structure of the tournaments](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf): equal C_3 is equivalent to connection by successive reversals of intervals (modules). An interval meets any induced subtournament in an interval. In a directed Hamilton path, reverse each maximal run inside the interval. This gives an involutive bijection onto the Hamilton paths after reversing all internal arcs. The contacts to outside vertices stay valid because every outside vertex sees the whole interval uniformly. The same bijection on cyclic runs works for any spanning directed cycle with an exterior vertex; if the whole cycle lies inside, reverse its entire cyclic order. Apply this on every named support S and along the reversal sequence. The source theorem supplies interval connectivity, while the run bijection supplies the deck invariants.

## An exact count of labeled boards and single-arc components

Use the canonical Gallai tree, recursively partitioning into maximal proper strong modules. Each internal quotient is either transitive or indecomposable with at least three children; call the second kind prime. The tree of named vertex sets is determined by C_3: Corollary 2 of the same paper fixes the maximal strong partition, recursively, with the SCC partition at a transitive node. The prime quotient itself is determined up to converse by Corollary 1, applying it to any cross-section. The children of a transitive quotient have no cyclic triple across the quotient, so every total order on those children is allowed.

Conversely all choices are independent: a triple either stays in one child, meets exactly two children (and is transitive), or projects onto three distinct children; a prime reversal and any total order in the transitive case preserve its bit. Thus if p is the number of prime nodes and k_v the number of children at a transitive node v, the common deck fiber has size
```
2^p × Π_v k_v!.
```

A single arc flip preserves the deck exactly if its endpoints are twins: for each third vertex they have identical orientations toward it. To see necessity, any distinguishing outsider makes exactly one of the two orientations cyclic on that triple. Sufficiency follows because the flip exchanges the two identically attached labels and preserves every cyclic triple.

At the least common ancestor of two twins, a prime quotient cannot contain such a pair of children, since then the two children form a two-element interval in the quotient. At a transitive quotient every nonsingleton child is a strongly connected component. Any endpoint in it has both an internal in-neighbor and out-neighbor, while an outsider sees that child uniformly. Hence twins in different children of that quotient must be singleton children, consecutive in its total order. Such pairs always are twins. These moves swap adjacent singleton children; they never reorder nonsingleton children and they never move a singleton between gaps separated by nonsingletons. Conversely adjacent swaps generate every permutation within each gap.

For a transitive node v let r_v be its number of nonsingleton children and s_v the number of singleton children. Its component choices are the order of the r_v nonsingletons and the gap (among r_v+1) assigned to each named singleton. Internal choices within the children still vary independently. The common deck fiber therefore has exactly
```
2^p × Π_v [ r_v! (r_v+1)^(s_v) ]
```
single-edge components. In a chosen component the size is the product of g! over all blocks of g singletons in the node gaps, and the graph is the product of their adjacent-transposition graphs.

Checks: an empty triangle deck is the whole labeled transitive class and is connected via one permutohedron. A deck with one named cyclic triple and all other triples transitive has p=1 and root (r,s)=(1,n−3) when n>3. It gives 2·2^(n−3) components for that fixed triple, reproducing the order-three-path fiber count after summing over the choice of triple. An indecomposable whole tournament has exactly two deck realizations, itself and its converse, isolated under single flips.

## Exhaustive finite check

Enumerate every labeled orientation on orders 3 to 6, grouping by the bit word of named cyclic triples. For each group count its vertices and run breadth-first search under twin flips. For one representative of each group compute the Gallai tree directly: enumerate all intervals, discard intervals that overlap any interval without containment, take the maximal proper remaining intervals as children, and recurse. Test the two formulas for every group.

| Order | Labeled boards | Deck fibers | Single-edge components |
|---:|---:|---:|---:|
| 3 | 8 | 2 | 3 |
| 4 | 64 | 11 | 29 |
| 5 | 1,024 | 208 | 555 |
| 6 | 32,768 | 8,563 | 20,909 |

Both counts matched in every fiber. The finite check concerns the component formulas; the identified-deck theorem is the all-order interval-reversal argument above.
