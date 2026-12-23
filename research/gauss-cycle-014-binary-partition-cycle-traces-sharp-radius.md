# Signed binary-partition Gram reconstruction by cycle traces

Cycle 29/223, 000014 (standards material, no cryptographic implementation). Extend the finite partition Gram model in a new direction.

Let X_i be unbiased binary ±1 variables on a finite probability space. Centered conditional-expectation projections to their two-block partitions are rank one, Q_i=|X_i><X_i| in L². Put c_ij=E X_i X_j, the signed correlations. The pair Gram tr(Q_i Q_j)=c_ij² forgets their signs. Every closed product trace, however, is exactly tr(Q_i1 ... Q_ik)=c_i1i2...c_iki1. Let G have edges where c_ij!=0, including all labels as vertices.

## Exact missing register
Pair magnitudes together with the signs of b=|E|-|V|+#components fundamental cycle traces reconstruct the full signed correlation matrix up to independent sign changes X_i->-X_i. Choose a spanning forest, gauge all its edges positive, and each nonforest edge is then the sign of its fundamental cycle. Conversely the cycle trace signs are invariant under gauge. If all nonzero magnitudes are rho>0 sufficiently small, every one of the 2^b possible sign signatures is realizable by actual binary partitions: for any signs s choose law
 2^(-N) (1+rho sum_(ij in E) s_ij x_i x_j),
positive for rho<1/|E|, with precisely those unbiased marginals and correlations. Hence any adaptive binary cycle-sign test needs b bits in worst case; b chosen cycles suffice. On K_N, b=C(N-1,2), the exact triangular metagraph tiling register. On a chordless k-cycle, all shorter closed products have positive sign (each edge traversed an even number of times mod2); length k is genuinely necessary. In general all cycle lengths <=L suffice iff their cycle vectors span the binary cycle space.

## Sharp universal binary realization radius
The preceding small-rho construction can be improved SHARPLY without restricting the signed graph. For every graph G on N>=2 labels and arbitrary signs on its edges, with zero correlations on nonedges, choose uniformly a perfect matching of K_N if N even; if N odd choose a uniformly near-perfect matching with one singleton. Conditional on matching, assign independent fair signs to pairs, letting the two signs agree/disagree as prescribed on an edge of G; on nonedges use two independent signs. Each vertex unbiased. Each pair is matched with probability 1/(N-1) when N even, 1/N when N odd. Thus any signed graph is realizable with common absolute nonzero correlation rho at those values, and any smaller rho by mixing with all-independent signs.

This radius cannot be larger universally: choose all edges negative on K_N. E(sum_i X_i)²=N-N(N-1)rho is nonnegative for N even and at least 1 for N odd because each sum is odd. Hence rho<=1/(N-1) or 1/N respectively. Uniformity over all graphs and signs is crucial; some patterns allow more. The real-matrix PSD threshold for all-negative K_N is 1/(N-1) for both parities, so the odd binary case has a real additional discrete loss. This radius sharply supports the preceding b-bit lower bound simultaneously on every graph up to the universal threshold.

The pair Gram remains globally positive, but it loses a cycle register. Retaining this independent cycle-sign data is exactly the marked fix, not a claim that these correlations reconstruct the full probability law or an absolute shtuka.

## Archive joins
- [Signed-cycle Gram thresholds and prime dilation](https://github.com/eliottcassidy2000/math/commit/dd30f0410a9a9f4e1725804770a0ac8ed510235f): individual cycle feasibility versus universal signed binary realizability over the entire complete board.
- [Tripled-trace ladder](https://github.com/eliottcassidy2000/math/commit/dcfaa75286a904b2495f157286c0b46033b1e6c0): traces carry a missing orientation sign invisible to pair overlaps.
- [Mac Lane pentagons and marked base change](https://github.com/eliottcassidy2000/math/commit/0a4cce3926a345f2fa176507ebb5610d5fade7d0): closed returned paths, not arbitrary scalar observables, supply actual coherence receipts.
- Peer braid/tetrahedral switching register (Slack 000179 report): its C(N-1,2) dual switching coordinates arise here as independent cycle traces of binary partition projectors. The two models share the dimension but are not claimed categorically equivalent.
