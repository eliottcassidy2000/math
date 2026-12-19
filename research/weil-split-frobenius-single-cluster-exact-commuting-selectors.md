# A complete commuting-selector test for single-cluster Frobenius orders

In the [split congruence-order model](https://github.com/eliottcassidy2000/math/blob/052be3eb96121886b9d70e56c9839a8bfd7be683/research/erdos-split-frobenius-congruence-orders-choice-obstruction.md), restrict each nondiscrete prime partition to one nonsingleton set S (all other coordinates are singletons). A lift is a constant selector on S, with chosen representative r_S∈S, and fixes the outside. Even in this class, local existence need not give commuting lifts. Four coordinates and **four** nondiscrete primes are both sharp. More generally the commuting test is an intersection-and-pruning recursion on a laminar forest.

## The commuting test

Two sets cross if they intersect and neither contains the other. An S-selector preserves a T-partition exactly when r_S∈T for each T crossing S: if one set contains the other, preservation is automatic. For crossing S,T, preservation then implies that the two selectors commute iff r_S=r_T, by evaluating the compositions on the intersection. For nested T⊂S, they commute iff r_S lies outside T or r_T=r_S. Disjoint selectors always commute.

Build the crossing graph on the distinct nonsingleton sets. For each connected component C let U_C be the union of its sets, and I_C their intersection. The union domains are laminar, with equality ties possible only when one component is the singleton containing the entire common domain as its sole set. Put such a singleton above the other component. In this containment forest define, starting at the leaves,
```
Good_C = I_C minus ⋃_{D a child of C} (U_D minus Good_D).
```
There are commuting lifts iff every Good_C is nonempty. Choose any good representative at a root. If it lies in a child domain, give that child the inherited representative; otherwise choose any good representative in the child. Continue recursively. Give all sets of a crossing component its one representative, and use identical selectors at repeated prime partitions.

For the laminar assertion, an external set T (not in C) crosses no member of C. If it contains one such member, it contains all of them by propagation across crossings: a neighbor intersecting and not contained in T would either cross T or contain T, the latter incompatible with crossing the member already inside T. Otherwise every member of C that T meets contains T. For another component D, if one of its sets contains U_C, each crossing neighbor either contains U_C too or is disjoint from it (a proper subset of U_C cannot cross the larger set). This dichotomy propagates, since a subset of U_C cannot cross a set disjoint from U_C. Thus U_C⊆U_D and each D-member either contains U_C or misses it. If no D-member contains U_C, any D-member intersecting U_C is itself inside U_C, and this propagates to all of D. If equal domains occur in the containment case, the D-member containing U_C is all of U_D, so it cannot have any crossing neighbor. This proves the forest assertion. Now any representative in a descendant domain must be shared by that component, by the nested two-selector rule. The bottom-up pruning is exactly that condition, and the top-down construction proves sufficiency.

## Smallest obstruction when each partition has only one cluster

On coordinates x,y,b,c use four clusters
```
A={x,c},  B={x,y,b},  C={x,y,c},  D={y,b}.
```
The crossing graph is A—B—C—D. Preservation alone forces r_A=r_B=x and r_C=r_D=y; all four lifts exist individually, but the B and C lifts cannot commute. Assign the four clusters to distinct primes and use the identity at all other primes.

For at most three distinct clusters the obstruction is impossible. If all three lie in one crossing component, a vertex is adjacent to the other two, so its allowable representative belongs to the full component intersection and can be shared. If just two cross, the third is either outside their union, contains their union, or lies inside some members and misses the others. In all three cases it can be paired with a shared representative for the crossing pair using the nested rule: if the chosen shared representative lies in the third set, inherit it; if the third set contains the crossing pair, choose their common point for it too. A laminar family has commuting selectors obtained by taking minima in a fixed linear order. On at most three coordinates, the all-partitions minimality in the cited split-order note already rules out a counterexample. Thus four primes, rather than the three possible in the full split-order class, are necessary for single-cluster partitions.

This is exact for the coordinate congruence model. It uses the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) to separate representatives from congruences, [shared lifting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) to intersect all crossing constraints, and [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) to distinguish a class from its chosen image. It does not produce an arithmetic shtuka.
