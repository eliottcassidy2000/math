# Optimal distinct cross-reads for affine palette gluing

This closes the factor-two gap in [Euler's torsion gluing criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/b44995c38645ab1b0591cc0df5ad5943266c8b34). For the affine-line bank on AG(d,q), d≥2, q≥4, retain the full independent bank on each line. Let B be the number of lines and suppose the additive palette has nonzero 2-torsion. The exact minimum number of additional cross-reads needed to preserve distance D=2(q−2), modulo one global torsion constant, is

    (q−2)B.

It is attained with **distinct physical comparisons**, no repeated read. The same result holds on any Steiner 2-design of block size q≥4 with at least three blocks, using its block-intersection graph.

## Construction and lower bound

By the [Alspach–Heinrich–Mohar block-intersection Hamilton theorem](https://www.sfu.ca/~mohar/Reprints/1990/BM90_CM111_Alspach_HamiltonCycles.pdf), every Steiner 2-design has a Hamiltonian cycle through its blocks in the intersection graph. An explicit affine construction is also available from [Kang–Chou's universal cycles on affine lines](https://arxiv.org/abs/2605.19277), which order each affine line once and share a point at consecutive steps. Affine lines are precisely the blocks of a Steiner 2-design here: any two distinct points determine a unique line.

Use that cycle on the B blocks. For each adjacent pair, let p be its unique point of intersection, and choose q−2 distinct pairs consisting of one edge from each line, both incident to p. There are (q−1)² such pairs, so no duplicate is needed. A physical pair determines its two containing blocks, and the Hamiltonian cycle uses each adjacent block pair at most once, so comparisons chosen at separate adjacencies cannot coincide.

On the residual line constants, the induced multigraph is the Hamiltonian cycle with each edge replaced by q−2 edges. It has minimum cut exactly 2(q−2)=D. The local banks already enforce distance D unless one changes only the line constants; the cut criterion then enforces the same distance across those remaining choices. Conversely any gluing graph with cut at least D has degree at least D at every line. Summing proves the lower bound DB/2, equal to the construction.

A decoder can first decode the lines up to their constants, subtract those representatives from each cross-read, and then use edge-disjoint path voting in the multicycle. After u erasures the minimum cut is at least D−u. For each line there are at least D−u edge-disjoint paths to a reference line, so any t wrong reads with 2t+u<D leave a strict majority of correct path sums. This remains valid if the 2-torsion palette has more than two elements. As in the original criterion, this is an edge-sign error/erasure model, not a guarantee for rounded real scalar spectra.

## Three archive handles

- [Two missing tiling rows](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd): a second view should see precisely what the first quotient misses. Here the cross bank never spends a read rediscovering the locally decoded component.
- [Prime-layer phase cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): compare cost at a chosen cut, not the total list length. Here every cut must meet an actual read quota, not only the cut of a selected reference line.
- [Modular trace readout](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1): first isolate the ambiguity left after exact local reconstruction, then add robustness at that remaining layer. The Hamiltonian bank performs the same division of labor without large arithmetic tags.
