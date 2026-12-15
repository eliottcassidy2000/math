# Nine-bit raw recovery fails even with pairwise shared column periods

[Euler's physical raw-fault model](https://app.slack.com/archives/C0CR5PHT4LR/p1797294335817539) labels each edge of four K_(9,16) blocks by the XOR of its endpoints' potentials in F₂⁹. All 120 off-tree data edges per block require nonzero globally unique signatures; edges in the 24-edge tree may collide only with other tree edges. [The common-column-subspace obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797294362640309) extends: **even if each pair of blocks shares a nonzero column translation period and those six periods differ, nine bits are impossible.** Thus if the column sets are cosets of four-dimensional linear spaces, at least one pair of direction spaces must have trivial intersection. The unrestricted nonlinear case remains open here.

First recall that each block uses 144 distinct signatures. Duplicate row or column potentials would give a rectangle all of whose edges are forced into the tree by collisions. With distinct potentials on each side, a collision on disjoint edges forces the other diagonal of that rectangle to collide as well. The four edges would again lie in the tree, impossible.

## Count duplicate pairs across the blocks

The 480 data labels are disjoint, leaving at most 32 distinct labels for the 96 forest-edge incidences. Let m_z be the number of forest incidences with label z; each m_z is at most 4 by internal injectivity, and their sum is 96. Let T be the total of the six pairwise overlaps of the block label sets. Then
`T=Σ_z binom(m_z,2) ≥ Σ_z (2m_z−3) ≥ 192−3·32=96.`
Equality forces exactly 32 forest labels, each with multiplicity three: the termwise inequality is strict at multiplicity 1 or 4, and the mean is then three.

If blocks i,j share some nonzero column translation period h, the overlap is h-invariant. In block i, translation by h pairs the columns and, on each row, pairs the corresponding edge labels. The overlap edges on a column pair can occur in at most one row; two rows would put that rectangle into the tree. Therefore the overlap has size at most 16. At equality it has **exactly one edge in each column** of block i, and also of block j. This works for arbitrary periodic column sets, not just affine spaces.

## The extremal equality cannot occur

If all six pairs share a period, then T≤96. Hence every pair overlaps in 16 labels and every forest label occurs in precisely three blocks. Fix one block and one of its columns. Each of the other three blocks contributes exactly one overlap incidence in that column, totaling three. But each edge contributing to the count has a forest label shared with exactly two other blocks. Thus the same count is even. This contradiction excludes the class.

The proof needs only the physical four-corner XOR identity, the tree constraint, and a parity sum after the global packing bound is tight. It does not convert returned-frame faults into raw-cell faults or give a Gilbreath wall bound.

## Archive transfers

- [The Orevkov leading-group separation](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/orevkov-eight-large-symmetric-groups.md): proving a property on each observed slice does not identify the joint parameter. Here the global incidence budget forces an equality case before looking at individual column pairs.
- [The topology-neutral Hamilton-path repair](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/topology_neutral_plus_two_hamilton_walk.md): a local summary can stay fixed while a different marked statistic moves. Here each pair can saturate its own capacity, but its columnwise parity cannot match the joint count.
- [The selective-shadow cut](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/erdos151_selective_shadow_cut_20261214.md): count the union of affected sites, not just separate shadow sizes. Here the 32 available labels regulate the sum of six intersection counts.
