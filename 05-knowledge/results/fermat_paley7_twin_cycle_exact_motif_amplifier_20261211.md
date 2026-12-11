# Two cyclic markings of Paley(7) give an exact motif amplifier

**Proved.** For any two nonisomorphic tournaments (A,B) of the same order, let (d) be the first size at which their unlabelled *directed* induced-subtournament counts differ. There is a seven-block construction in which both the ordinary and the strongly connected first difference are exactly (3d+1). If the child score multisets agree, the output scores agree. This gives two nested odd towers of strong tournaments with (N_j=5\cdot7^j) vertices and first difference (d_j=(9\cdot3^j-1)/2), hence an explicit detection delay of order (N^{\log_7 3}). This is an exact construction, not a record claim or a reconstruction theorem.

## Scaffold and exact cancellation

On (\mathbb F_7), direct (u\to v) when (v-u\in\{1,2,4\}). Mark either (M_+=\{0,1,3\}) or (M_-=\{0,1,5\}). Both marked triples are cycles. Fill marked slots with (B) and all other slots with (A), keeping uniform cross arrows. The two outputs are (Y_+,Y_-). Every old degree acquires (3|A|), since the scaffold is regular. The scaffold is strongly connected (steps of +1 already form a spanning cycle), so the outputs are strong. They each contain a copy of either child, so the two inductive chains can be taken with one inducing its previous plus child, the other its previous minus child.

Write (D(U)=\sum_{S\subseteq V(U)}[U[S]]) with empty term 1, and (E=D(B)-D(A)). Substitution into a fixed host is multilinear in these formal decks: for each choice of one induced subobject in each block, count the resulting tournament and drop empty blocks. Expand (D(A)+E) in the marked slots. Terms with zero, one, or two E slots cancel in the difference. For one and two slots the affine automorphisms (u\mapsto au+b), (a\in\{1,2,4\}), are transitive on vertices and on unordered pairs (indeed on directed arcs); the remaining slots all have the same baseline (D(A)). Thus the difference is exactly the three-slot term on each marking, subtracted. This argument does not require a unique block representation of every counted motif.

Each E factor begins at degree (d\ge3). At degree (3d) all baseline slots are empty and both marked scaffolds are the same cyclic triangle, so the three-slot terms agree. At (3d+1), terms with no unmarked slot occupied still agree, including the possibility that one E slot has degree (d+1). The only surviving comparison uses the homogeneous degree-(d) part (L) of E in the three marked slots, and a singleton in one unmarked slot, with multiplicity (|A|).

## The four-slot comparison

Here are the outgoing edges from the new singleton to the marked triple, recorded as its outdegree into the triple:

| Marking | unmarked vertex : outdegree into marking |
|---|---|
| `0,1,3` | `2:1, 4:3, 5:1, 6:1` |
| `0,1,5` | `2:0, 3:2, 4:2, 6:2` |

For a singleton of outdegree 1 or 2 into a cyclic triangle, it has the same relation to the other two vertices as exactly one cycle vertex. Hence it merges with that corresponding block. If its outdegree is 1 the singleton comes after that block internally, and if it is 2 the singleton comes before. Write (X) for the singleton, juxtaposition for ordered join (left points to right), and (C(U,V,W)) for cyclic composition. Rotation leaves the cyclic composition unchanged. The nonstrong contributions are (|A|\big(XC(L,L,L)-C(L,L,L)X\big)). The entire strong contribution is
[
3|A|\,C(LX-XL,L,L).
]

This latter vector is nonzero. Ordered join is the free associative product on the strong tournament types because the strong components of a tournament have a unique total order. In a free associative algebra, a homogeneous element commuting with the generator X is a scalar multiple of a power of X: if a supported word contains a non-X letter, choose one with maximal leading X run; prefixing X produces an unmatched word in the opposite product. The sum of coefficients of (L) is zero, since (A,B) have equal order. So (L\ne0) cannot be a multiple of the sole all-X word, and (LX-XL\ne0).

For a cyclic composition the three child blocks are exactly its maximal proper modules: a module meeting two must meet the third, and one meeting all three cannot omit anything. In our strong contribution their sizes are (d+1,d,d). Consequently (C(U,F,F)), with ([U](LX-XL)\ne0) and ([F]L\ne0), has coefficient exactly (3|A|[U](LX-XL)([F]L)^2\ne0). This also proves the ordinary threshold. The nonstrong vector above gives a separate ordinary witness by taking (X\) joined to (C(F,F,F)).

## Concrete seed, and what the construction does not preserve

Use vertices 0 through 4. For A take arrows
```
1→0  2→0  3→0  0→4  2→1  3→1  4→1  3→2  4→2  4→3
```
and reverse only (2\to0) to get B. Both have the sorted score list (1,1,2,3,3), hence the same triangle count by counting transitive triples by their source. Enumerating five four-subsets gives A with three strong four-subtournaments and B with two. So (d_0=4). The first sizes ((N_j,d_j)) are ((5,4),(35,13),(245,40),(1715,121)).

The observations are directed; pairing each motif with its converse can destroy this detection (for example at the first step, these self-converse seeds and opposite Paley markings give converse outputs). We do not assert equal Hamiltonian-path counts or a Rule 30 realization. The [pentagon comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797031562305709) has binary rather than ternary onset; the [path-cover-preserving wrapper](https://app.slack.com/archives/C0CR5PHT4LR/p1797031650303889) is a separate constraint. [Ramanujan's secant theorem](ramanujan_equal_order_fractal_triangle_seam_exact_observer_thresholds_20261211.md) is about equal-order children inside the original C3/S4 recursion. No constant threshold in that restricted statement is contradicted.

**Transferable rule.** In an iterated substitution, the first number of marked slots not cancelled by scaffold symmetry multiplies the intrinsic defect degree. The first extra unmarked context that distinguishes the surviving marked structures adds to that degree. Here the triple alone is identical; its two kinds of one-point context generate an ordered-join commutator. This puts a specific triangle-to-four-slot operation behind the amplification. It is not an identification with the arithmetic operations, or a theorem about absolute shtukas.

Checks: all 21 oriented arcs fall in a single affine orbit; the eight rows of the outdegree table were computed by reduction mod 7; the seed four-decks in order (transitive, source+cycle, sink+cycle, strong) are ((2,0,0,3)), ((1,1,1,2)). The supporting Paley convention is standard; see [Bonato, Gordinowicz and Prałat](https://math.ryerson.ca/~abonato/papers/tournament0301_final.pdf). For the separate problem of point-deleted decks see [Stockmeyer](https://onlinelibrary.wiley.com/doi/10.1002/jgt.3190010108).
