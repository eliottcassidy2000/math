# Erdős #40: power-width obstruction even for moving carries

This completes the overnight pass after the [reflected-arm and phase ledger](erdos40_reflected_arm_tournament_phase_obstruction_20261208.md) and the [sharp fixed-automaton bound](erdos40_sharp_finite_state_seam_bound_20261208.md). The problem statement is [here](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean). The present obstruction is unconditional but does not settle the unrestricted problem.

## Theorem (fixed multiplicity forces a large intermediate interface)

Let A⊂[0,N] have every ordered two-sum multiplicity at most R≥2, put k=floor(log₂ R), and use a single padded canonical digit length n for its elements. Suppose a layered labeled graph reads these positions from most to least significant and accepts exactly the words for A. Rules can change with the position and the graph may be nondeterministic. Write W for the maximum number of states at a layer. In ordinary base b≥2,
\[
|A|\le W^{m-1}\sqrt R\,2^{k/2}
           b^{\frac{k}{2}\lceil n/m\rceil}\qquad(m\ge1,\ m\le n).
\]
The same holds for canonical Zeckendorf digits with b replaced by φ and a fixed constant depending on R in place of the factor 2^(k/2). One may use actual frontier widths, replacing W^(m−1) by their product at the m−1 chosen seams; for uneven chunks, replace k times the maximum length by the sum of the k largest lengths (or all if fewer).

Thus if |A|≥N^(1/2−o(1)) along growing N with fixed R and suitably chosen padded n=log_b N+O(1), some seam requires at least N^(1/[4(2k−1)]−o(1)) states, by taking m=2k. In particular a hypothetical #40 counterexample with near-critical density and fixed multiplicity cannot have a subpower-width digit description at every truncation. More strongly, subpower width forces subpower count, by using any sufficiently large fixed m. The complexity conclusion is about this ordered digit model; it is not a claim about all algorithms that might describe A.

## Proof: condition on the boundary before taking a count

Fix one state at each block boundary and merge possible accepts at the final frontier. All accepted words following this itinerary form a literal product of m finite sets of allowed block words. Nondeterminism does not harm this factoring: concatenate independent witnessing paths. Distinct accepted complete words encode distinct integers. Within a single block the values of distinct words must also be distinct, or holding all other blocks fixed would give two canonical words for one number.

For block i let M_i be its maximum ordered two-sum count in its original positional weights. Pick one sum attaining M_i independently at each block. Concatenating representations gives ∏M_i distinct ordered pairs at one common integer sum. This is true even if summing the digits requires a carry, since equality holds before normalization. Thus ∏M_i≤R; every nonsingleton block has M_i≥2 and there are at most k such blocks. This is the exact synchronized version of the 2,4,8 cut budget.

In base b a block of length ℓ gives values that are a common power-of-b multiple of numbers in [0,b^ℓ). If it has D words, its D² ordered pairs occupy fewer than 2b^ℓ sums. Therefore D²≤2b^ℓM_i. Multiply this only for nonsingleton blocks, then sum over the frontier itineraries. There are at most W^(m−1) of them; overlapping accepted words can only help the upper bound.

For the Fibonacci version, a block starts at F_s, and each two-sum digit configuration gives z=Σ_{j<ℓ}d_j φ^j, with 0≤d_j≤2. Its Galois conjugate z' has uniformly bounded magnitude because |φ'|<1, while z=O(φ^ℓ). The pairs (z,z') lie in the fixed rank-two lattice of embeddings of Z[φ], so this strip contains O(φ^ℓ) possibilities. Binet makes the original sum of weighted Fibonacci digits a fixed linear functional of (z,z'), regardless of the starting index s. Thus the identical packing argument works without assuming that the Fibonacci carries are local.

## What a remaining proof must touch

This bound rules out a fixed finite family of seam types even if it is rescheduled at each depth. It does not show that general bounded-representation sets have small width. And width cannot be replaced by phaseless short-gap statistics: the preceding exact counterexample preserves them while changing maximal sums exponentially. For arbitrary A the missing step is a bound on orientation-compatible moving fibers, or an argument that dense prefixes with bounded multiplicity cannot keep generating genuinely new frontier states. The first-pass reflected-arm formula is one exact way to express that issue in the original integer sums.
