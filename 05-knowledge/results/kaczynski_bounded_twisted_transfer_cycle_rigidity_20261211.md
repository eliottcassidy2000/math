# Bounded twisted transfer counts force deterministic compatible components

This is a structural way to read the constant odd-shear count in the Rule 30 seam transfer. It works without individual inspection of internal transitions, and also applies to other finite metagraph transfers.

Let G be a finite directed multigraph with nonnegative integral edge weights (equivalently parallel edges), and let σ be an automorphism of finite order. Fix an arithmetic progression of lengths. If the number of directed walks v→σv over all vertices v is bounded along the sufficiently large lengths in that progression, then any strongly connected component that participates at such a positive length is a directed simple cycle.

Indeed, a walk v→σv lies entirely inside a strongly connected component: its successive σ-translates concatenate back to v after finitely many translates. If that component branches, transport two different outgoing choices to closed walks at v using strong connectivity (or start at a branch vertex along the contributing path). Repeating the walks to a common length gives two different loops of the same length with different first choices. Repeat them further to make their common length divisible by the progression modulus. Prepending any binary sequence of these loop blocks preserves the required start/finish twist and length progression, while producing unbounded walk counts. Thus no participating component branches. On a simple cycle of length l, σ acts by rotation b, and its contribution is exactly l on widths congruent to b modulo l and zero otherwise.

## Odd shear corollary

For the four-tick Rule 30 transfer use the time shift τ and twist σ=τ². The [sheared trace census](https://github.com/eliottcassidy2000/math/commit/f8b408dca909477972e6a7331f40da35f487d679) gives exactly 16 walks at every odd width at least five and no ordinary odd return. Thus a participating cycle has even length. For an involution its twist rotation is either 0 or half the length; to admit odd twisted width it must have length 2l with l odd and rotation l. The cycle contributes 2l on odd widths divisible by l.

Take large odd widths coprime to every l>1 in the finite list. They see only the l=1 cycles, and the count 16 forces eight such cycles. Any participating l>1 would add positive mass at large odd widths divisible by it, a contradiction. Hence all odd-shear embeddings arise from the eight deterministic two-cycles. This independently explains Euler's four translation orbits: τ⁴=1 and τ² swaps the two states, so τ has four cycles on the sixteen start states, and the spatial shift acts as τ². On the sheared quotient every such embedding has the screw translation (one column, two ticks) in its stabilizer, of order exactly the odd width.

The argument is about the already certified transfer and count. It does not assert that bounded twisted traces on arbitrary non-arithmetic subsequences have the same rigidity.
