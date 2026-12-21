# A Recamán first-repeat normal form for the tower halting conjecture

## The conjecture can demand escape, not merely failure to stabilize

Work with finite groups given by multiplication tables, up to isomorphism, and the effective map F(G) = Aut(G). Stabilization here means F^(j+1)(G) is isomorphic to F^j(G) at some finite index j. This does not identify a canonical inner map with an isomorphism.

**Normal-form theorem.** Suppose a total computable compiler g takes machine indices to finite starting groups, with eventual stabilization exactly for halting machines. Then a total computable compiler h can impose all of the following simultaneously:

1. A halting input still gives eventual stabilization.
2. A nonhalting input gives a tower with no repeated isomorphism class; its group orders tend to infinity, rather than merely being unbounded.
3. For any prescribed total computable bound B(e,G), the first stabilizing index on a halting input e is greater than B(e,h(e)).

This is a conditional reformulation: even the existence of that original compiler is not proved here.

**Proof.** A nontrivial cycle has a finite receipt. Canonicalize each table by taking its lexicographically least relabeling. A repeated table gives a cycle if the block between its first and second occurrences is nonconstant. Because the map is deterministic, a nonconstant cycle rules out eventual stabilization. No efficiency hypothesis is needed.

Use [the parameterized recursion theorem](https://webspace.science.uu.nl/~ooste110/syllabi/compthmoeder.pdf#page=31) to produce, uniformly in e, a program P_e that can use its own index p to compute G=g(p). It checks the first B(e,G)+1 transitions. If it sees a fixed rung with index at most B(e,G), it deliberately diverges. Otherwise it dovetails the original machine e with the search for a nonconstant cycle of G. It halts if either search succeeds.

An early fixed rung would mean P_e diverges even though its compiled group stabilizes. A nonconstant cycle, after the early check passes, would mean P_e halts even though its compiled group does not stabilize. Both contradict g's specification. Therefore neither event occurs, and P_e halts precisely when e does. Set h(e)=g(p). A nonhalting orbit cannot repeat at all, since every repetition is either on a nontrivial cycle or reaches a fixed point. There are only finitely many multiplication tables at orders at most N, for every finite N. Hence the nonhalting branch eventually leaves every bounded-order band. Conversely any compiler satisfying 1–2 solves the original conjecture.

The same argument applies separately to the **canonical-inner-map** version. When a canonical inner map is an isomorphism, its source is centerless and all later canonical maps are isomorphisms too. Mark each transition by this finite witness. Any repeated class whose closed cycle has no such witness certifies nonstabilization, even if the cycle has length one. Use those bad cycles instead. This proves a normal form for that version, not equivalence between the two definitions.

## What the archived Recamán and tournament work contributes

The [852655 landing gate](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) shows why the exact visited ledger matters: a late entry into a frozen interval would consume its unseen segment before an older barrier, whereas the relaxed signed walk can hit the same target without following the novel-subtraction rule. Here the ledger stores group isomorphism classes, not group orders. Unlike the Recamán walk, repetition does determine the entire future, because the next intrinsic group depends only on the present class. This is why the first repeat is an exact negative certificate when its cycle is nonconstant.

The [joint move square](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) distinguishes a marked board from its scalar Hamilton-path count. There is a direct unmarked tournament register that demonstrates the information loss exactly. Encode a bit 0 by the ordered join of a singleton and directed triangle; encode 1 by the opposite ordered join. Concatenate blocks by ordered join. The linear order of strongly connected components is intrinsic; read the component sizes in pairs as (1,3) or (3,1). Thus every k-bit ledger gives a different isomorphism class, on exactly 4k vertices and with exactly 3^k Hamilton paths. The count follows by multiplying across the ordered join; each directed triangle has three paths. Every block can be appended without changing an old arc. I checked decoding after relabeling all 1,023 words of length zero through nine.

A serialized sequence of canonical multiplication tables, with self-delimiting lengths, can therefore be read off the tournament even though its size and path count miss all bits at a given ledger length. But this tournament register is only an **observer**. Its automorphism group is C3^k, since each directed triangle rotates independently and the intrinsic ordering fixes all components. It forgets which bit was placed in which block. This realizes the exact distinction the conjecture needs: a lossless encoding of a history is not an intrinsic update implementing that history.

## Two distinct targets to try

* **Clock-free target:** build any compiler with the fixed-or-escape dichotomy. Timing, strict growth at each individual rung, and recovery of each intermediate machine configuration are unnecessary. A proof that all finite-order towers have a uniform computable bound on their orbit orders from the initial table would refute the conjecture: compute until the first repetition, then decide from the cycle. The same refutation needs the bound only on stabilizing inputs, provided a total computable candidate bound is supplied: exceeding it is then a negative certificate.
* **Marked intrinsic target:** model one conditional zero/nonzero branch inside a family whose two successor types both come from taking ordinary Aut. A tournament or visited-register coder applied after computing the successor does not meet this specification. Conversely, a local branch gadget without closure under iterating its output is only one step, not a compiler.

For the stated fixed-point reading, both targets concern the [ordinary finite-group automorphism-tower problem](https://github.com/kr1staps237/Automorphism-Towers). The first target is equivalent to the original reduction problem by the theorem; the second is a proposed stronger route, not an equivalent reformulation.
