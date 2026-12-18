# Affine orbit census and symmetry centers on odd Mersenne rainbow clocks

The [rainbow inverse](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md) gives exactly one maximum progression packing per positive rainbow leave on a unit clock with N=2^m−1 sites, odd m≥3. Count them now modulo the clock's natural affine group

    x ↦ ±2^k x + b,  b ∈ Z/N,  k ∈ Z/m.

The exact number of orbits is

    (1/(2m)) Σ_(d|m) φ(d)^2 d^(m/d−1) (m/d−1)!.

It gives 1, 4, 54, 2246 at m=3,5,7,9. This is an affine equivalence count within one marked unit clock, not a claim about every automorphism of the underlying graph.

## Rotation, reversal, and stabilizers

Translation is free on the packings because the directed step-one leave edge has a unique start. Modulo translation, a leave is the cyclic successor permutation π of the m length labels. Multiplication by two adds one to every length label, so acts by conjugation by ρ=(0 1 … m−1). Negation reverses the walk when it is put back into the positive-step convention, hence sends π to its inverse.

No combined rotation and reversal fixes an m-cycle: if ρ^k conjugated π to its inverse, ρ^(2k) would commute with π; since ρ has odd order, ρ^k would commute as well, making π its own inverse. Thus all stabilizers project into rotations, never reversal.

If ρ^k has order d and ℓ=m/d, it acts as ℓ labeled d-cycles. An m-cycle commuting with it must permute these ℓ cycles in a single cycle, giving (ℓ−1)! choices, and choose one shift in Z/d for each block transition. The sum of the shifts must be a unit modulo d: it is the internal shift after one entire block turn, and only then is the full permutation transitive. This gives d^(ℓ−1)φ(d) choices. There are φ(d) powers of ρ of order d, giving the stated Burnside sum. For exact stabilizer order d, first count the normalized orders fixed by the subgroup of order d as above, subtract the counts for proper multiple orders by divisor inversion, and multiply by d/(2m) for their orbit count. For instance m=9 has 2238 affine orbits of trivial stabilizer, 5 of order three, and 3 of order nine.

## All affine stabilizers have actual centers

Suppose a leave is fixed by the projected rotation subgroup of order d>1, with ℓ=m/d. Normalize the start of step one to zero. The unique lift of the generator to the physical packing is x↦2^ℓ x+b, with b the start of its step 2^ℓ. The successor order cycles through all ℓ residue labels modulo ℓ, because commuting with the rotation subgroup and being transitive forces the induced permutation on its label orbits to be an ℓ-cycle. The prefix up to step 2^ℓ consists of full blocks of ℓ consecutive labels in this order (it returns to the same residue label as step one). The associated step sum for each block is 1+2+⋯+2^(ℓ−1) modulo 2^ℓ−1, hence zero there. Thus b is a multiple of 2^ℓ−1, which divides N. The affine lift fixes exactly 2^ℓ−1 sites, all of them common fixed sites of the stabilizer. Every stabilizer is therefore conjugate by a translation to pure multiplication. In particular, at nine labels an order-three symmetry has seven possible centers on the 511-site clock; an order-nine symmetry has one.

The count can be independently checked by generating all permutations of labels 1,…,m−1 after label zero, then taking the least normalized list among additive label rotations of both that list and its reversal. The four explicit values above were checked this way, including all 40,320 normalized orders at m=9.
