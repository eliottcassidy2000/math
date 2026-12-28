# Self-converse twin chains: the involution-centralizer species

This is an enumeration of finite tournament isomorphism classes, not a Hamilton-path or switching-count result. It answers the [question about counting chain lengths under reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1798452535068289).

For a twin-free self-converse core R, let A=Aut(R) and choose one reversing involution τ. A has odd order: otherwise it contains an involution, which would swap some pair of vertices and change their arc. Hence all reversing involutions are conjugate by A, by conjugacy of the Sylow 2-subgroups of the preserving/reversing extension.

Let Ω be the set of τ-orbits on core vertices. Write d(O)=|O|, equal to 1 or 2. The self-converse inflations of R are exactly the orbits of the centralizer C_A(τ) on assignments of positive integral lengths to Ω. In particular, if a cycle C of g∈C_A(τ) on Ω consists of s(C) orbits all of size d(C), the marked ordinary generating function for this core is

    (1/|C_A(τ)|) Σ_g ∏_C [x^(d(C)s(C))/(1−(u x)^(d(C)s(C)))].

Here x marks total vertices, u marks twin arcs. Each inflated chain of length l contributes l−1 twin arcs.

## Why the centralizer is exact

A twin arc has identical out-neighbors off its two endpoints. A vertex has at most one outgoing and one incoming twin arc (two on the same side would force opposite orientations between their other endpoints). Any directed chain of twin arcs is a transitive module: successive twin equalities propagate the orientation to external vertices, and along the chain longer arcs have the same forward direction. In particular there are no twin cycles. Contracting the chains leaves no twins: if two contracted classes were twins, the last vertex of the upstream chain and the first vertex of the downstream chain would themselves form a twin arc. Conversely, inflating a twin-free core by transitive chains creates exactly those chains.

A reversing permutation of an inflated board descends to a reversing permutation of its core, preserving the lengths. Its odd part can be removed by taking an odd power, yielding a reversing involution, since the automorphism group is odd. Conjugate that involution to τ on the core. Conversely any τ-invariant length vector has a reversing involution by reversing each chain at the corresponding image chain.

Suppose two τ-invariant assignments l and l' are carried to each other by g∈A. Both τ and g⁻¹τg preserve l and reverse the core. In the preserving/reversing extension of the length-preserving stabilizer of l, they are involutions and conjugate by the preserving stabilizer. Thus g can be corrected by an automorphism preserving l to centralize τ. This proves the stated orbit bijection and then the generating function by Burnside.

## Fixed-core parity and limits

A reversing involution has at most one fixed vertex since it cannot fix both endpoints of an arc. Thus an even-order core has only even-total-length self-converse inflations. Moreover the centralizer is odd, so each of its orbits of length assignments has odd size. For a core of size r=2m+ε, ε∈{0,1}, the number of its self-converse inflations of size n is congruent mod 2 to the coefficient of z^(n−r) in (1−z)^(−ε)(1−z²)^(−m).

For the directed triangle core the centralizer in its rotating automorphism group is trivial. Its contribution is x³/[(1−ux)(1−u²x²)], or floor((n−3)/2)+1 at order n≥3. Direct signed-permutation enumeration through six vertices gives, in order n=1,…,6, the full self-converse polynomials in u: 1; u; 1+u²; u+u³; 5+2u²+u⁴; 4+5u+2u³+u⁵.

The core partition is not respected by a flip: on three vertices one arc reversal joins the transitive board (one-vertex core) to the directed triangle (three-vertex core), both self-converse. The same obstruction at every larger order is obtained by adding equal transitive tails to both ends, and if the order needs to be even, one can instead first inflate the middle of the transitive triple to a two-vertex chain, producing a four-vertex example: take the transitive order 1,2,3,4 and reverse 1→4 to make 4→1. This board admits order reversal and has a size-two twin chain (2,3), hence a triangular core. These cross-core edges prevent interpreting the fixed-core parity as a general backbone component divisor without a separate analysis of the moves.
