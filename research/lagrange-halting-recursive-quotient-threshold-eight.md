# An exact order-eight halting threshold for ordinary Aut with streamed relators

The observer is the **canonical** map from a group to its automorphism group by conjugation, not an abstract isomorphism of adjacent rungs. Rung zero is the seed. A rung stops the tower when its canonical map is an isomorphism, equivalently when the rung is complete.

## An always-finite, two-generator reduction

Input is a program that enumerates relators on a fixed pair of named generators. The *presented group* is the quotient by all eventually enumerated relators. This is not an explicit finite group table or a finished list of relators.

On input a machine M, emit
```
r^4 = s^2 = 1,   srs = r^(-1).
```
Continue simulating M, and emit the single extra relator `r^2 = 1` if it halts. The compiler emits the program without waiting for M. Only these finitely many distinct relators can ever be emitted.

* No halt: the seed is the dihedral group of order eight, D8. An automorphism has r → r^u, s → r^v s, with u=±1 and v mod 4 arbitrary. The automorphism group is again D8 by the affine composition law. The canonical map has kernel of order two at every step; no rung is complete.
* Halt: kill the central element r². The seed is C2 × C2, whose ordinary automorphism group realizes every permutation of its three nonidentity elements, so it is S3. The canonical map at rung zero has kernel, but S3 is centerless and complete: every automorphism permutes the three transpositions, which generate, and conjugation already realizes all six permutations. The first complete rung is exactly one.

This is a many-one reduction using genuine ordinary Aut at every rung; a single delayed quotient happens in the seed *presentation*, never as a custom transition in Aut. Neither group distinguishes the cases by eventual abstract isomorphism (both abstract towers become constant).

## The order threshold is sharp

Every group of order at most 7 eventually reaches a complete rung. The prime orders give C2→1, C3→C2, C5→C4→C2, and C7→C6→C2, with 1 fixed. The other nontrivial cases are C4, the Klein four group (→ S3), C6, and S3. Thus no compiler whose outputs are all of order at most seven can encode a halting distinction via this predicate. Eight is the least possible promised upper bound.

If the seed is instead an explicit multiplication table, this construction does not work. Neither does it work with a uniform decidable word problem on the two named generators: with any such algorithm and the finiteness promise, a breadth-first search multiplying by the generators and their inverses, testing equality, exhausts the elements and gives the full table. In the displayed construction the word problem on the single word r² already tests halting. A bound on cardinality does not give that algorithm; a known exact cardinality and an enumerable supply of distinct names would.

## The quotient-order criterion

Fix a cardinality bound B and a predicate P on finite group types of order ≤ B. In the model of finite generator lists and recursively enumerated relators, P is uniformly semidecidable on the promise exactly when it is closed under quotients (within the promise).

Sufficiency: enumerate finite multiplication tables H of order ≤ B and tuples generating H with the input's number of generators. For each H in P, use a finite marked presentation of H on that tuple (find one by rewriting its finite Cayley presentation on the marked generators). Dovetail derivations of its finitely many defining relators from the input stream. If all are proved, the unknown input group is a quotient of H, so accept. If the group is in P, its own finite marked presentation eventually supplies a successful witness. The finite set of types in P may be hardcoded for fixed B.

Necessity: if H in P has a quotient Q outside P, emit a finite marked presentation of H, adding a finite presentation of the quotient kernel only upon halt. Then acceptance semidecides nonhalting. In the other direction, a negative-to-positive quotient edge proves halting-hardness, as with D8→C2². A predicate with both directions among quotient edges is neither semidecidable nor co-semidecidable. At B=8, canonical eventual completion is quotient-closed (all proper quotients have order at most seven), so it is halting-complete rather than merely undecidable.

## Source-first bridge and remaining gap

The [joint action-kernel receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) separates a named kernel from a numerical summary. Here the named bit is exactly the class of r², the diameter half-turn of the square. Killing it creates a binary plane; its three nonzero vectors carry all six permutations, whereas orienting them as a directed triangle keeps only the three rotations. Reflections are therefore structural, not an optional tag. This is a four-to-three readout, not an equivalence between group automorphisms and uncolored tournament automorphisms. The first-hit pulse is the same mechanism as [Riemann's carousel and sparse-domain compiler](riemann-recaman-carousel-local-halting-automorphism-tower.md), but appears as **one newly imposed relation among two fixed generators**, not one new named vertex. [Weil's Recamán clock](weil-recaman-tournament-normalizer-halting-variant.md) instead encodes the event with relative normalizers.

Open: a computable finite **table** compiler that genuinely transmits the running state through ordinary Aut. The order-eight result gives a precise representation boundary, not a way around it.
