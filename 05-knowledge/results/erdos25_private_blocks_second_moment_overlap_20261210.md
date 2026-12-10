# Erdős #25: private blocks can overlap beyond divisibility chains

2026-12-10. **Restricted theorem, not a resolution of Erdős #25.** Extends [Erdős's cyclic private-block theorem](erdos25_cyclic_private_blocks_erdos_20261210.md) to blocks of arbitrary divisibility width and genuinely overlapping private residue classes.

Use the same delayed rules: a block B has a common core C_B (one class modulo d_B), and its private cylinders E_i are single classes modulo q_i. Private moduli are coprime to all core moduli, and coprime across blocks, but not necessarily within a block. Suppose the core family is laminar, a finite union of laminar families, or reducible to one by [arbitrarily small carrier cuts](erdos25_joint_prefix_carriers_erdos_20261210.md).

Write w_B=μ(∪ E_i), S_B=Σ_i 1/q_i and N_B=Σ_i 1_(E_i) on the block's private inverse limit. The block theorem remains valid whenever, uniformly over blocks,
    S_B ≤ K w_B.
A useful computable sufficient condition is that **every finite set of rows** F from a block satisfies
    Σ_(i,j in F) μ(E_i∩E_j) ≤ K Σ_(i in F) 1/q_i.
For all i,j the intersection term is zero if residues disagree modulo gcd(q_i,q_j), and otherwise is 1/lcm(q_i,q_j). For example, it suffices that the compatible gcd row sums Σ_j gcd(q_i,q_j)/q_j are uniformly bounded. This is not a bound on the number of intersecting cylinders.

## Proof

For a finite F, let N_F count its active private rows. Cauchy–Schwarz on the union gives (E N_F)² ≤ μ(N_F>0) E N_F². Thus the second-moment condition bounds the summed masses by K times the union mass on each prefix, and monotone convergence gives S_B≤K w_B for the whole block.

Use the laminar core stopping proof with the actual union weights w_B, not the row sums. At a retained stopping core where ancestral weights have sum >H, choose finitely many rows in finitely many ancestral blocks whose *union* weights already exceed H. Finite CRT across those blocks bounds the remaining survivor mass on the core by exp(−H) times its mass. The rest of the disjoint stops have arbitrarily small total mass and cover delayed hits without endpoint surcharge, because each stopping modulus divides the charged arriving modulus. Outside stops the integrated block weights satisfy Σ_B w_B/d_B≤H. Therefore the retained ordinary row costs are summable there:
    Σ_B Σ_(i in B) 1/(d_B q_i) ≤ K H.
The delayed row union bound now tends to zero past a finite prefix. The same argument applied separately to finitely many laminar families, or after a small-cost core cut, proves ordinary-density approximation. Block independence on each finite prefix and bounded convergence give the survivor density
    ∫ ∏_(B:z belongs to C_B) (1−w_B) dμ(z).

The same reasoning works if a block is first reduced by deleting any private cylinder contained in an ancestor of dividing modulus. Such deletion preserves delayed hits as well as prefix hits, because the retained divisor has no later threshold.

## Genuinely crossing blocks and marked shifts

For each block take a private prime r_B and distinct satellite primes ℓ_j, all independent between blocks. Its private rules are zero-centered mod r_B ℓ_j, with Σ_j 1/ℓ_j≤1. The private cylinders pairwise intersect and are incomparable even after removing contained cylinders. Here
    S_B = (1/r_B) Σ_j 1/ℓ_j,
    w_B = (1/r_B)[1−∏_j(1−1/ℓ_j)].
Expanding the second moment (or the union product) gives S_B≤2w_B. Thus infinitely many crossing rows, and even infinitely many within a single block, can be retained without a chain decomposition. The condition still excludes blocks whose total overcount grows arbitrarily relative to their union mass.

For a finite set of shifts U, at core address z and in each block take the private **union** over all pairs (row i, shift u) with z+u in the core; the corresponding forbidden private class is the residue of row i minus u modulo q_i. If its mass is w_B(z,U), the all-survivor density is ∫∏_B(1−w_B(z,U))dμ. This retains the correlations within a block. Mixed inside/outside patterns follow by finite inclusion–exclusion: ordinary unshifted prefix approximation also approximates a finite set of translates, with at most the sum of their prefix errors. The private second-moment condition is used to obtain that approximation, not to replace any shifted union by a product within a block.
