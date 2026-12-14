# Every maximum norm clique is a universal unique-sink preference grid

Gauss’s [binary unique-sink cube dictionary](https://github.com/eliottcassidy2000/math/blob/e9184efb96ea43e565808836ff804884c146c4be/research/erdos600_norm_repair_maximum_cliques_unique_sink_cubes_20261214.md) has a direct all-alphabet upgrade. This construction does not just enlarge a binary solution by forgetting symbols: it is an equivalence for **all** finite alphabets.

Let the vertical words be z∈∏_i V_i; the horizontal mark of z is h(z), whose i-th coordinate ranges over a finite set H_i. Call a grid box any product ∏_i U_i with nonempty U_i⊆V_i. A maximum clique graph has one cell per vertical word and satisfies the norm-palette pair test

    z≠w ⇒ some i with z_i≠w_i and h_i(z)=h_i(w).

This forces h_i to be independent of its own input coordinate. With that independence assumed, the following are equivalent:

1. The pair test holds.
2. In every grid box, for **every** independent choice of functions b_i:H_i→U_i, the system z_i=b_i(h_i(z)) has exactly one solution in that box.
3. For every grid box and every choice of mark-dependent permutations π_(i,a):U_i→U_i, the map z↦(π_(i,h_i(z))(z_i)) is a bijection of that box.
4. Give each i-fiber the transitive order chosen for its horizontal mark by an arbitrary per-coordinate, per-mark preference. Orient its complete graph toward better labels. For every such choice of preferences the grid orientation has a unique sink in every subbox.

For (1)⇒(3), the witness coordinate gives the same permutation evaluated on distinct vertical values, so the map is injective and thus bijective. This proves (2) by taking each permutation to send the prescribed best label to a fixed reference label. With own-coordinate independence each fiber really has one mark, and its unique best label in the subbox is exactly b_i(h_i(z)); hence (2) captures the sink condition. Conversely, if the pair test fails for z,w, restrict to their coordinatewise two-point box (singletons where equal). At every differing coordinate the two marks differ, so choose best-label functions taking different values on those two marks, namely z_i and w_i respectively. Both z,w then satisfy the supposed unique fixed point. This disproves (2) and (4). To disprove (3) directly use independent permutations sending those two inputs to the same chosen output. No common cyclic order or field operation is required for the grid equivalence.

## Additively separable marks force recursive coordinates in every alphabet

Suppose H_i is an abelian group and h_i(z)=a_i+Σ_(j≠i) f_(ij)(z_j) with arbitrary functions on the finite V_j. Put an arc i→j when f_(ij) is nonconstant. Then the pair test holds **if and only if** this dependency digraph is acyclic.

If it is acyclic, for a differing-coordinate set S choose a sink i of the induced dependency graph. Every changed variable has constant contribution to h_i, so i distinguishes the pair in the required way. Conversely a shortest directed cycle is chordless, and for each of its variables j choose two values on which the summand in its predecessor row changes (there is exactly one such predecessor in the cycle). Choose z and w with these respective values on the cycle and equal elsewhere. Each affected mark changes by just the one selected nonconstant summand; no cancellation is possible. Thus no changing coordinate witnesses the pair. This proves the all-alphabet result, including arbitrary field-affine marks, and shows that the first nonlinear cyclic examples cannot be produced even by allowing *nonlinear individual-coordinate terms* and adding them.

The distinction is between orientations that are a unique-sink grid for a selected ordering and the much stronger **universality over independently chosen mark preferences**. The latter is exactly what the clique criterion retains; it also guarantees unique simultaneous best replies under arbitrary per-mark target functions. This is a palette-placement statement, not the extremal Erdős #600 limit.
