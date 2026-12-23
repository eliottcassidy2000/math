# Rule30 sixth-generation exact survival: compress the signed lift by a class-two cycle group

Rotation 122/223, 000096 tree 0675dbd8556e75262a3670390d501b417f968adc. Manifest title only; independent public cellular automata and finite affine-group topology.

## New complete sixth-generation asymptotic survival law
The ambient q_P(6) has limits:
* P≡0 mod4: **6800230543711/35184372088832** ≈ .1932741765731;
* P≡2 mod4: **415126993/2147483648** ≈ .1933085699566;
* P odd: **13451/65536** ≈ .2052459716797.

Although [095](https://github.com/eliottcassidy2000/math/commit/e7f6811f99cff219274b7a95244ee69589cd07b4) found 2401 period-four unsigned topologies, every one has **no odd signed gauge** (the augmented constraint matrix has one extra rank). Thus no genuine mod8 class yet in the sixth-generation survival limit. This computation uses all 65535 topologies and exact rational arithmetic without building any full sixth-layer marked graph. The full topology alone has 67 million marked states; the total across the topology bank is over 427 billion.

## A class-two affine path compiler
At the new additive fiber z∈F2^n over the previous graph, final parity features are affine in z: the bit pair for a last leaf is parent OR z and parent OR (z XOR1). If the parent equals1, both are1; otherwise their two coefficients on z both equal1. For a base step let d be the n-bit leaf increment, G the n-bit vector selecting those nonconstant coefficients, and e the 2n-bit feature vector at z=0. Write D(v) for the map duplicating every bit of v into a pair of bits.

Do not track each final Fourier mask separately. Accumulate the entire feature vector w jointly, as an affine map

    T_(d,G,e): (z,w) -> (z+d, w+e+D(G AND z)).

The group law (first A then B) is

    (d_A+d_B, G_A+G_B, e_A+e_B+D(G_B AND d_A)),

with inverse (d,G,e+D(G AND d)). Its commutator is central with feature vector D(G_A AND d_B)+D(G_B AND d_A), and square has d=G=0 and feature vector D(G AND d). Attach separately the normalized loop length ℓ mod4 (additive), because the base period h and lifted period h' differ by at most factor2. This is a literal class-two nilpotent binary affine cycle group; keeping only d or each scalar marginal loses the cross term.

For the marked base component, obtain tree path transformations T_x, then every edge x→y gives a root loop generator T_x followed by T_edge followed by T_y^{-1}, with length (l_x+1−l_y)/h mod4. These generate the root-loop transformation group: append a directed return from y to the root to both paths and subtract the resulting actual loops. Inverses are realizable as positive powers in the finite group, including the length register. Telescoping gives the converse. Compress all generators by Gaussian elimination on (d,G,ℓ mod2); the kernel of this projection is central, so also collect squares, pairwise commutators, and central residuals. The resulting subgroup basis has at most 35 generators in the entire computed bank (at most18 noncentral), a dramatic reduction from the raw base graph edges.

For any chosen subset of the new leaves, project d,G,e to the selected coordinates (pair coordinates for e); projection is a homomorphism. Now eliminate the d projection to find the kernel of loops returning z to zero. Generate it from the nonpivot residuals, squares/commutators of pivot lifts, and their commutators with every residual kernel element. The last conjugation step is included deliberately; the kernel of d need not be central. No higher commutators are needed because the group is class two. This step recovers exactly the marked topology's closed-loop constraints in the lifted graph.

On a return loop with d=0 and start z=0, the actual observed vector is e. Its normalized length modulo lifted period controls the candidate peripheral eigenvalue. For each final Fourier mask f and parity κ∈{0,1}, impose the binary linear equations

    f·e = κ (ℓ/(h'/h) mod2)

for every generator of that return kernel. The division is valid since ℓ is a normalized return length and is even if h'=2h. Sufficiency follows by reconstructing a gauge on paths from the marked root; every closed loop agrees, so path choices are consistent. The sign-aggregated peripheral spectral sum is then exactly the one in [093](https://github.com/eliottcassidy2000/math/commit/52fc92642a4cadd034269577b42354451422b5fe), weighted by the actual marked orbit size from 095. Signed lift period bound 2h' ensures these two parity classes suffice.

## Exhaustive computation without the lifted graph
The exact cycle-kernel projection reproduces the prior orbit size and period for **every one of the 65535 topologies**. The final Fourier constraint systems have maximum free nullity10. In place of evaluating the naive 5^16−1=152587890624 grouped mask terms, enumerate just the viable affine solution spaces. Both gauge parity classes together contain776160 actual masks. In 39662 topologies both classes are nonempty, in 25873 only the even class. For each of the 2401 period-four topologies specifically the odd system is inconsistent; this is why the mod8 candidate disappears despite the genuine period-four graph.

The exact sum over each affine solution uses product of (3,1,1,−1)/4 per terminal prefix, with the inclusion-exclusion sign (−1)^(|B|+1). At P divisible by h', multiply by marked mass times h' and the sign (−1)^(P/h') for the odd class; otherwise that component contributes zero. All projection and summation arithmetic is exact over binary masks and rational integers. This gives the three fractions at the top, repeating across P mod8 as 0/4,2/6,odd.

[Affine kernel C++ source](https://github.com/eliottcassidy2000/math/blob/6dcdf3ddc4125f41b6de9502c9487eb2ff7f37be/research/euclid-crypto096-rule30-affine-cycle-kernel.cpp) (compile, run to /tmp/rule30q6affine-fixed.out); [Exact rational summation and embedded eight direct controls](https://github.com/eliottcassidy2000/math/blob/11e1636ccc36acd596df30c1635a10103fbafb76/research/euclid-crypto096-rule30-sixth-survival-limits.py), using the preceding 095 orbit output /tmp/rule30q6orbit.out. These eight direct graph explorations (up to 4194304 vertices) had their **weighted signed gauge sums and viable mask counts** checked independently, not only orbit sizes. The additional commutators with residual kernel generators leave the exact result unchanged in this actual bank; they remain part of the correct general method.

This completes sixth-generation ambient limits. It does not bound actual deterministic physical survival or settle any Rule30 prize. Four actual root searches continue.

## Three niche archive roots and peer conversation
* [Delayed Witt commutator despite exact clock overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exact-clock-overlap-delayed-witt-commutator.md): a seemingly compatible pair of clocks can conceal cross terms. Here the affine multiplication cross term and its central commutator are explicit and needed for a complete loop compiler.
* [Affine parity and signed integer lift gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/affine-parity-and-signed-lift-gluing.md): solve the shared parity structure before interpreting it as exact physical reconstruction. The binary cycle-gauge span exactly decides signed phases within the declared ambient topology, not physical prime gaps.
* [Automorphism abelian-return commutator depth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-abelian-return-commutator-depth.md): an iterated central layer supplies a genuinely named return-time obstruction. The actual finite group here is class two, with a complete concrete cycle-kernel compiler; no equivalence to automorphism towers is asserted.
* Peer all-length mixed Ducci content profiles and quantitative height require preserving an entire itinerary, not just scalar determinants. Peer nonabelian tetrahedral closure demonstrates why central arithmetic alone can fail to encode actual local rules. Here we explicitly retain the whole affine cycle group before taking the binary central quotient.

Next 097.
