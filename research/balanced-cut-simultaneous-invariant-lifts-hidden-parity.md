# A balanced-cut class can lift for every element but not for its group

This extends the [single-permutation fixed-lift formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/88abc4e01c91a3b9084dab90aa3d3e3b3cf32f25/sources/balanced-cut-fixed-class-exact-lift-obstruction.md). The comparison uses the same three two-point Klein-four quotients as the [marked Artin example](https://github.com/eliottcassidy2000/abstract-structures/blob/0776ea9ff75aaed4164fd28718301a0bb681cd48/abstract-concepts/artin-viergruppe-minimal-lattice-maps-and-marked-subset-capacities.md), here with one duplicated orbit. It is not an assertion about actual Frobenius transport.

Let H≤S_N act on an even number N of named slots. Let A be the integer zero-sum lattice, E the even-parity binary subspace, and Q=E/⟨1⟩ the balanced-cut residue quotient, with reduction A→Q. Let n_i be the H-orbit sizes, g=gcd_i n_i, and let X consist of the homomorphisms H→F₂ that vanish on all point stabilizers. Then

`dim_F2 coker(A^H→Q^H) = [all n_i even and N/g even] + [4 divides N] dim_F2 X.`

**Proof.** A class fixed by H has a representative x with h x+x=χ(h)1; the multiplier χ is independent of representative and is a homomorphism. A χ-twisted representative exists on each orbit exactly when χ vanishes on its stabilizer, by transporting one chosen bit. For nonzero χ, its kernel occupies half of each orbit and any twisted representative has total parity N/2 mod 2. Thus the character quotient is X if 4 divides N and zero otherwise. No nontrivial character class has a fixed integral lift.

The ordinary character-zero sector has an H-invariant binary representative, constant with bits b_i on the orbits. Its binary parity is ∑ n_i b_i. A fixed integral lift exists exactly when ∑(n_i/g)b_i is even after possibly complementing every bit: choose integer values z_i=b_i+2y_i and use Bézout to solve ∑ n_i z_i=0. If any orbit size is odd, dividing by the odd g preserves binary parity. If all orbit sizes are even, initial parity is automatic and some n_i/g is odd. Complementing changes the normalized parity iff N/g is odd. This proves the formula.

## What all element-by-element checks miss

Take the intersection, in Q^H, of the images of A^⟨h⟩→Q for all h∈H. Modulo the image of A^H there is at most one bit left: passing each element already forces χ=0. The remaining bit survives precisely when
1. all H-orbits are even and N/g is even, and
2. every h has at least one cycle whose length is not divisible by 2^v, where v=v₂(g).

Indeed let g_h be the gcd of h's cycle lengths. Each H-orbit is a union of h-cycles, so g_h divides g. A lift fixed by h is governed by the normalized parity ∑(n_i/g_h)b_i, with the same possible global complement. If v₂(g_h)<v the test is automatically zero. If v₂(g_h)=v then g/g_h is odd, so it is exactly the group parity condition, and N/g_h is even when N/g is even. This proves the necessary and sufficient criterion, not merely a one-way diagnostic.

## Sharp eight-slot witness

Take H=C₂×C₂ and the four two-point orbits H/K₁,H/K₂,H/K₃,H/K₃, where K_i are the distinct index-two subgroups. Let x be 1 on the first pair and 0 on the other three. Every group element has fixed points because it belongs to at least one K_i. Consequently g_h is odd for each h, and the class has an h-fixed integer lift for every h. But group-invariant values have weights (2,2,2,2). The class has odd normalized parity, unchanged by the global complement; there is no H-fixed integer lift. Also X=0 because the point stabilizers generate H: this example isolates the hidden parity bit from all character obstructions.

No smaller positive even N works. For N=2 and 6 every partition into even orbit sizes has N/g odd, and partitions with an odd orbit give no hidden bit. For N=4 the only eligible partition is 2+2. An element outside both index-two stabilizers exists because two proper subgroups cannot cover a group; it swaps both pairs and detects the group obstruction. Thus eight is sharp. At four slots a generator check can observe a parity defect, but reading every element separately cannot miss it.

For replay on the witness, use generators (3 4)(5 6)(7 8) and (1 2)(5 6)(7 8), with pairs (1 2),(3 4),(5 6),(7 8). On each element, read the gcd and solve the displayed Bézout parity test; for the joint group read the four orbit lengths. This quantifies an obstruction to gluing invariant lifts, not an obstruction for ordinary fixed dimensions, absolute shtuka existence, or an arithmetic comparison theorem.
