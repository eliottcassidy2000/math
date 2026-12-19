# The unmarked shortcut Collatz graph is rigid

Inspired by the [truth-table rigidity proof](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md), the move is to recover apparently external marks from the structure itself before testing automorphisms. Here the recovered marks are the ternary residues of the **positive shortcut Collatz graph**. This is a graph statement, independent of convergence.

Use T(n)=n/2 for n even and T(n)=(3n+1)/2 for n odd. Retain only directed adjacency, with no displayed integer, parity, residue, or edge labels. **Every automorphism of this graph is the identity.** More precisely, for a vertex not divisible by 3 its residue mod 3^k is determined by the unlabelled rooted incoming tree of walks of depth at most 4k−2. The graph is not being assumed connected, and infinite predecessor walks through the usual cycle may be unfolded into a tree.

## Recovering residues from incoming edges

Each vertex y has the even predecessor 2y, and it has an odd predecessor z=(2y−1)/3 exactly when y≡2 mod 3. Call y live if 3 does not divide y. A vertex with indegree 2 is 2 mod 3. Among vertices with indegree 1, those whose sole predecessor has indegree 2 are 1 mod 3; those whose sole predecessor also has indegree 1 are 0 mod 3. This decodes live status and the first ternary digit using depth two.

Call a branching vertex *good* if both of its predecessors are live. At any good branching vertex y we can recover y mod 3^(k+1) given the depth-k residue decoder for live vertices. Read the residue of y mod 3^k and the unordered multiset of the two predecessor residues mod 3^k. Delete one copy of 2y mod 3^k. The remaining residue must be that of the odd predecessor z, even if the two residues happen to coincide. Now the equality 2y=3z+1 determines y mod 3^(k+1). Only after obtaining this extra digit do we use it to distinguish vertices. The process never has to choose a predecessor when their old observations agree.

Every live vertex reaches a good branching vertex in at most three **structurally determined even-predecessor steps**:
1. At residue 1 mod 3, take the unique predecessor 2y, now at residue 2.
2. At a branching vertex that is not good, the even predecessor is the unique live predecessor, and it is 1 mod 3. Then take its unique predecessor. These two steps send y to 4y. A branching vertex has a nonlive odd predecessor exactly when 2y≡1 mod 9, i.e. y≡5 mod 9. Hence 4y≡2 mod 9 and its odd predecessor is live. The new branching vertex is good.

If the good vertex found is 2^j y, invert 2^j modulo 3^(k+1) to read y. From depth d at the old precision, locating the marked good vertex costs at most three edges, and reading its two children at old precision costs at most one more. The base costs two, giving d_k≤4k−2. The good-status check itself uses at most depth three at the candidate; if the candidate was reached after three edges the construction already knows it is good. Equivalently one can always allow 4k at the base without any depth bookkeeping. This is a uniform finite decoder, not compactness over possible orbits.

Distinct positive integers cannot agree modulo every power of three. Every live vertex is therefore fixed by each graph automorphism.

## The nonlive vertices

A positive multiple of 3 is uniquely 2^j m with m odd and a multiple of 3. Its next odd step from m goes to y=(3m+1)/2, a live vertex already fixed. At y, the named m is the unique nonlive predecessor, so m is fixed. Its backward unary ray consists exactly of m,2m,4m,…, and every point of this ray is fixed by its distance from m. Thus all vertices are fixed. (The positive domain matters for this last argument; the statement here is not an assertion about arbitrary negative or profinite rails.)

## Why this does not give certified descent

The linked TT argument uses independent masks and a row perturbation to force recoverability of an arbitrary order symmetry. Here the closest concrete analogue is multiset cancellation: an externally given even mark is unnecessary if the one known incoming residue is subtracted before reading the other. This proves rigidity of the directed graph itself. It does not prohibit cycles inside a rigid directed graph, does not show that every orbit reaches 1, and does not identify iterated automorphism groups of finite groups with Collatz dynamics.

Three archive comparisons: [the across-fold Rule 30 seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) makes a hidden relation visible by accessing the other wing; [the fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps a named local fiber rather than just its count; [the guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) explicitly restores a carry erased by coarse endpoint parity. These are analogies to the decoder, not implications about stopping time.
