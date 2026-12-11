# Polarized local comparison data do not fix a height in one rational frame

**Inspiration, not a transfer theorem.** The [Drinfeld stabilization paper](https://arxiv.org/abs/2604.17080) formulates a height threshold through successive minima of an actual normed isogeny lattice. The [Davis result record](https://raw.githubusercontent.com/1337isnot1337/solved-conjectures/main/results/micheli-papikian-drinfeld-isogeny-stabilization/README.md) leads with reduced-trace duality. The [Erdős–Gyárfás weighted kernel project](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/SourceCoverage.md) keeps lengths attached to the very edges that carry walk data. The following integral two-line test combines the two lessons: even perfect duality and full local multiplicative comparison can forget which real lengths belong to global integral vectors.

## The diagnostic

Fix integer s≥2, m=s², d=m²+1, and a prime power q≡1 mod d. Such q exists by taking any prime ℓ not dividing d and raising it to the order of ℓ in (Z/d)×. Work in one marked rational frame Q² with its standard Euclidean norm at infinity, and define

    L_u = {(x,y) in Z² : x ≡ u y mod d},
    F   = diag(q,1),   V = diag(1,q),
    ⟨(x,y),(x',y')⟩ = (xy'−x'y)/d.

Compare u=1 and u=m. Both lattices have covolume d, are perfect for the same displayed alternating pairing, are stable under F and V, and satisfy FV=q and F*=V for the alternating adjoint. For each prime p they are isomorphic over Z_p with the F,V operators, the polarization, and the two labeled rational eigenlines (but not fixed primitive eigenline vectors). Indeed, at p dividing d take D=diag(s,s⁻¹), integral and invertible since s is a unit. It has determinant one, commutes with F and V, and takes the first congruence to the second because the multiplier becomes s². Outside d the two lattices are both Z_p². The same isomorphisms transport End(L_1⊗Z_p) to End(L_m⊗Z_p) by conjugation, so they also intertwine the endomorphism-ring multiplications and reduced trace pairings. Both orders are trace self-dual, since in a basis of their lattice they are M₂(Z_p).

Nonetheless, the shortest nonzero **global** squared lengths in the same real basis are exactly 2 and d. The vector (1,1) realizes 2 in L_1, and neither coordinate unit satisfies the congruence. For L_m the vectors (m,1) and (1,−m) satisfy the congruence, form an orthogonal basis of squared length d, and generate the whole lattice because their determinant has absolute value d. This gives an unbounded multiplicative gap √(d/2), unchanged by volume normalization. The field and operators are identical for the two compared lattices at each parameter s. Their characteristic polynomial is literally the same, not merely congruent.

What fails is treating each local polarized comparison up to separate isomorphism while keeping the archimedean metric in one frame. There is no simultaneous rational basis change between the two integral lifts that preserves the operators and the real metric. In fact any commuting rational map carrying one lattice onto the other is diagonal and must induce a surjective map on each projected integral coordinate Z, so its diagonal entries would be ±1. Those cannot send phase 1 to phase m modulo d.

## What to retain instead

This is not a call to retain all presentation matrices. A sublattice L of Z² with both projections onto Z is determined by two kernel ideals and a quotient comparison. The projection surjectivity identifies the two line quotients, forcing their kernel moduli to be the same d. The comparison is one unit u modulo d (Goursat's lemma, or choose an element projecting to y=1 and use the first-coordinate kernel). Stability under diag(a,b) is exactly d dividing a−b. Thus the missing datum in the example is a single congruence phase *in the shared eigenline frame*. One can store its local residues compatibly by CRT. A local map changing each primitive line generator can erase the phase, and even preserving volume by the alternating pairing leaves the square change u↦s²u available.

Two checks on this compressed state:

1. If an intermediate coordinate is eliminated, the relations x≡u y mod d and y≡v z mod e compose to x≡uv z mod gcd(d,e). This follows by solving the two congruences for y by CRT. It is independent of all choices of lifts.
2. Let ‖a‖_d be the least absolute residue. The shortest nonzero squared length is the minimum of d² and the finite list y²+‖uy‖_d² for 1≤y≤⌊d/2⌋. Reduce the y-coordinate mod d, then choose the minimum-norm x in its marked class; the zero y-class has shortest length d. So the phase carries exactly the datum on which the real minimization acts.

This is a model-level obstruction, not an obstruction to a fully marked absolute shtuka. It shows why checking the operators, the local ring multiplication, the trace dual and the volume are not jointly sufficient if the local identifications are each allowed to erase the relation to the real frame. To use a norm estimate, preserve at least the marked quotient comparisons.

Replay: `03-artifacts/scripts/hadamard_polarized_local_gluing_height_gap_20261211.js` directly minimizes over 39 lattice pairs.
