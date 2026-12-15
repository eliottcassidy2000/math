# Sparse Witt return banks need at most two simultaneous height marks

This sharpens the sparse counterexample in the [cofinal prime-ray theorem](https://github.com/eliottcassidy2000/math/blob/60fb863c906734b238bccc63934a7e8a6451fc5c/research/witt_prime_ray_boundary_complete_integer_descent_20261215.md) using the [minimal register and finite interpolation](https://github.com/eliottcassidy2000/math/blob/270789389e050ba8fe3c9bf72bb0e8941f34830e/research/mc3_minimal_height_marks_arbitrary_prime_power_return_banks_20261215.md). We work with the completed signed cycle model, not with positive MC3 division or the released donor ring.

Suppose the return bank contains a pure prime power at infinitely many primes, and the integer return reports have finite integral lifts. Call an index hidden if no return length divides it. For each hidden index n assign a finite bound B_n. Then a global integral lift respecting these bounds exists if and only if the following checks hold for **every** finite subbank:

1. A lift can attain each singleton bound, separately.
2. For every edge n/q → n along a q-ray that **never** reaches a visible index, some lift attains the two endpoint bounds together. The witnessing lift may depend on the edge and subbank.

No triple of bounds ever has to be paid together. Without predefined bounds this gives an exact criterion for existence by quantifying over the B_n. The second family of tests is individually sharp among schemes that check only singletons and designated congruence edges: deleting any one unhit edge can make the criterion false.

## Sufficiency

Fix a hidden n. Infinitely many pure-power anchors q^e imply a constraint on G(n) mod q, by telescoping down from the visible n q^e. Singleton boundedness and compactness of the finite integer interval give a candidate x_n satisfying every boundary condition from every ray through n that reaches a visible index. This candidate is unique by the infinitely many distinct pure-power primes. More explicitly, the subbank consisting of sufficiently many of those primes makes the modulus product exceed 2B_n, so any lift attaining the bound then has the same value x_n.

On an unhit edge, include enough pure-power anchors to force the two endpoint values whenever the two bounds are attained. The edge check then forces their required prime-power congruence. On every hit ray the congruences between candidate values already follow from its first visible boundary value. Visible-visible congruences follow from finite liftability. The full list therefore satisfies the integer ghost criterion by Möbius inversion. Necessity of the stated tests follows by restricting the global lift.

## Sharpness at an arbitrary unhit edge

Fix the unhit q-ray u,uq,uq²,..., and choose the one edge from u q^(v−1) to u q^v with v≥1 to delete. Assign integers x_n to all hidden indices in increasing order. At each hidden n, impose every incoming prime-power congruence against its smaller hidden parent; the hidden set is a divisibility lower ideal, so all those parents are hidden. At the deleted edge, replace just its residue condition by x_n≡x_(n/q)+1 mod q^v. CRT constructs the integers without another violation.

Make a profinite ghost list by taking the x_n at hidden indices in all components, except that on the selected entire unhit ray replace the q-adic component by zero. Each q-ray is closed under its own q-edges, so all invisible-invisible congruences now hold componentwise. At visible indices fill in ordinary integers by incoming CRT in increasing order. The changed q-component cannot affect any visible q-edge: its whole ray is unhit.

The infinitely many pure-power reads force each x_n as the only possible global integer at its index. Thus the chosen broken congruence prevents a global integral lift. But every finite subbank admits a lift pinning any singleton and any one of the other unhit edges to the chosen values. Before finite interpolation, restore the q-component on the changed ray to a constant equal to the pinned value if one affected endpoint is pinned. If both are pinned on a nondeleted edge of this ray, restore a two-plateau sequence: the constant at the lower endpoint through that endpoint, and the constant at the upper endpoint from that endpoint onward. Its only change obeys that edge's congruence. A non-q edge touches this ray in at most one endpoint. No visible values change. The finite interpolation theorem then gives the required integer lift with exact pinned values. Take B_n=|x_n|. This proves indispensability even with all other edge tests and all singleton tests present.

## Transfer and limits

An unhit ray can leave one genuine two-coordinate constraint, not an arbitrarily high-order compatibility condition. The upper bound of two uses the exact edge presentation of the ghost ring and eventual uniqueness inside a finite height interval; neither feature follows from bare finite consistency. Compare the [Witt first-ghost marks](https://github.com/eliottcassidy2000/math/blob/f797a36e6db720826e2ab044e085c941142d0d42/research/witt-marked-necklace-depth-and-torsion-amplification.md) and [one-anchor control before cancellation](https://github.com/eliottcassidy2000/math/commit/3ca78e4e2f189f26106eb2678a7ea07628854714). Those provide different ways to control hidden integer data. This theorem does not establish an edge presentation or height estimate for Project 11.
