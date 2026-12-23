# COMPLETE cyclicity census of even fixed-converse tournament adjacency

Standalone graph mathematics pass 000086 (manifest Impagliazzo–Rudich quantum party, source methods excluded). Extends the cyclic-shadow resonance theorem to ALL symmetric shadow Jordan types, including noncyclic shadows. This is a complete exact census for cyclic adjacency in the even fixed-converse family, not a criterion for Collatz or all tournaments.

Let a compatible shadow characteristic polynomial have primary partitions λ_P=(e_1,…,e_l) at each binary irreducible P, q=2^deg P. Use N_S,N_A,G from the full invariant-form census. Define the local number T_P of safe nondegenerate symmetric forms as follows:
* l≥3: T_P=0.
* l=2 and P=z: T_P=0.
* l=2 and P≠z: T_P=0 unless at least one part has length1. If m1 is the number of length-one parts (1 or2), set
  T_P=N_S[1−A_(m1)(q)/S_(m1)(q)].
* l=1,e1=1: T_P=N_S.
* l=1,e1≥2: T_P=N_S times the Artin–Schreier safety weight w_P from the previous theorem (1/2 for P=z, 1−2/q for other trace-zero irreducibles, 1 for trace-one irreducibles).

Then the exact count of symmetric shadows of this primary type whose full paired tournament adjacency is cyclic equals
 D_k [∏_P T_P − 1_(every l=1)∏_P N_A]/∏_P G .
If any factor T_P=0 and a primary partition has l≥2, this is zero. In the all-cyclic-shadow case the alternating subtraction is exactly our preceding repeated-factor formula. Multiply these counts by 2^(binom(k,2)+1) to count all fixed-R labeled tournament lifts. Summing over compatible primary partitions completes the entire characteristic-polynomial-refined census of even cyclic self-converse adjacency matrices.

## Proof
For any algebraic-closure eigenvalue λ, putting α=λ²+λ gives
 ker(A−λI) ≅ ker(K+αI+λuu^t), u=ones.
At α not an eigenvalue of K no obstruction exists (rank-one update of invertible matrix). At an α-eigenvalue, the nullity of K+αI is l, the number of Jordan blocks over the closure for that conjugate root. For λ=0 (only α=0), the rank is unchanged, so l≥2 fails. For λ≠0, if u is outside the range then rank increases one; otherwise it is unchanged or decreases one according to the scalar resonance (proved previously). Thus l≥3 cannot lift to a cyclic A. When l=2 and α≠0, both λ endpoints are nonzero and cyclicity is equivalent to u outside the range of K+αI, or equivalently some α-eigenvector having nonzero dot norm.

All eigenvectors at the terminal ends of blocks of length≥2 are isotropic: each is a positive power of the nilpotent primary shift and its self-pairing transfers both powers to one side, where it vanishes. Cross terms cancel in self-pairing in characteristic two. The only potential nonzero norm is therefore among the length-one blocks. Their pairing is exactly the leading m1×m1 symmetric coefficient matrix in the local invariant-form enumeration. It is nonalternating iff some vector in their span has nonzero norm. The condition is Galois invariant and is independent of all higher and off-block coefficients; among the unrestricted nonsingular symmetric leading matrices the fraction passing is exactly 1−A_m1(q)/S_m1(q). This proves the l=2 branch.

For l=1 the cyclic-local-block residue computation from the preceding theorem applies unchanged even when OTHER primary components have l=2: their contribution to the resonance scalar is the trace of their invertible resolvent at α and depends only on their total multiplicity, not form. Hence precisely the safety weight w_P applies. All primary forms are independent before the final global alternating exclusion. If any l=2 is safe, its length-one leading form is nonalternating, so its global form cannot be alternating. When all l=1, every globally alternating form passes all resonance conditions, as shown earlier, and must be subtracted. Counting form-and-isometry pairs and dividing by module automorphisms as in the general census gives the formula. The cyclicity criterion is geometric multiplicity at most one for every root, so all possible obstructions have now been handled.

## Independent full controls
Enumerated all trace-compatible symmetric K at k≤4 (not merely the cyclic ones), constructed a fixed-R adjacency lift, and checked its full Krylov cyclicity against the primary-partition product above. All characteristic polynomial totals and every safe count agree. Examples at k4: f=z⁴ has 80 shadows and12 safe; f=(z+1)⁴ has 80 shadows and60 safe (including noncyclic shadows); f=z²(z+1)² has112 shadows and24 safe. At k3 f=(z+1)³ has ten shadows and nine safe, whereas only six shadows are cyclic. Thus discarding all noncyclic shadows misses genuinely cyclic full adjacencies.

Three archive roots: the exact triangle-versus-pentagon local-to-global switch criterion (here l=2 survives a rank-one rescue, l≥3 does not), the Witt radical norm test of Hardy's opposite diagonal rank coupling, and the cyclic automorphism-tower residue cutoff. It completes a sharp algebraic classification of the even fixed-converse binary spectrum; extending the exact cyclicity census to odd bordered shadows is a separate task.

Previous formulas: https://github.com/eliottcassidy2000/math/commit/52eb2855176966aa4faef809b0c80ff1af04d2e2 and https://github.com/eliottcassidy2000/math/commit/727c138b13cb8eee3480742a72695f6b7d4cedb4 .
