# Weighted spectral composition and tournament block formula budgets (directory 152)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000152-tight-krw-conjecture-false/README.md), first three paragraphs on Boolean composition only. We work with sensitivity operators for a finite disjoint-block predicate. No cryptographic construction, tight-KRW counterexample or unrestricted depth additivity is claimed.

For a nonconstant Boolean f, define A_f as the symmetric adjacency matrix on its input cube, with an edge when flipping exactly one coordinate changes the answer. Let λ(f)=||A_f||; equivalently the largest singular value of its bipartite positive-to-negative sensitivity matrix. A weighted outer sensitivity graph gives coordinate-i edges positive weight w_i.

**Composition identity.** If H=f(g_1(x_1),...,g_m(x_m)) for disjoint input blocks and nonconstant inner functions g_i, then
        λ(H)=||A_f weighted by w_i=λ(g_i)||.
The homogeneous λ(g_i)=λ(g) case is the usual multiplicative spectral sensitivity principle. Here the heterogeneous version is useful for different tournament block sizes.

Proof: partition the full cube by macro output z=(g_1,...,g_m). The block across an allowed macro edge z→z^i is the tensor product of the positive-negative bipartite sensitivity matrix for g_i (or its transpose) and identities for all other fixed-output regions. Its norm is w_i. For a vector partitioned into blocks, take the Euclidean norm of each block; the absolute Rayleigh quotient is bounded by that of the weighted outer matrix on the resulting nonnegative vector. Hence λ(H)≤weighted norm. Conversely, choose unit nonnegative left/right top singular vectors u_i^0,u_i^1 for the g_i sensitivity edge matrix, with each mapped to w_i times the other. In each macro block z take e_z=⊗_i u_i^(z_i). These are orthonormal across blocks and their span is invariant under A_H, on which its matrix is exactly the weighted outer adjacency. This proves equality. Nonconstant inner functions have a sensitivity edge, so w_i>0.

The elementary formula-tree rectangle argument in [previous session 151](https://github.com/eliottcassidy2000/math/commit/f0fdae565cba799176c0681b3752889a9ab22313) gives leaf count ≥λ(H)^2, even if intermediate subformulas explicitly repeat inputs. For binary AND/OR formula depth D, at most 2^D leaves, hence D≥ceil(log₂ λ(H)^2).

## Exact tournament block specializations

Let g_i be transitivity of a labeled tournament on n_i≥3 vertices with independent arc variables. Previous session proved
                   w_i²=binom(n_i,2)+n_i−3.
The peer independently extracted the exact top Fourier matching support in [directory 017](https://github.com/eliottcassidy2000/math/commit/b5bf00cf281b68ea16b61ca3c980a9f074373b23); weighted sensitivity is a complementary resource because it retains neighboring-order rotations.

1. Outer AND: weighted sensitivity graph is a star centered at all ones, so λ(H)^2=Σ_i w_i². This applies to the actual transitivity of uniformly substituted tournament blocks if all macro arcs are themselves independent named bits: the total tournament is transitive iff the macro tournament and every internal tournament are. Treat the macro predicate as one additional g. This is NOT a fixed-depth lower bound additive in all blocks.
2. Outer parity: weighted graph is the full cube with one weighted coordinate flip per direction. Its constant row sum is Σ_i w_i, hence
                       λ(H)^2=(Σ_i sqrt(binom(n_i,2)+n_i−3))².
   In particular m equally sized n-blocks have formula lower bound m²[C(n,2)+n−3]. This is parity of block transitivity states, not global tournament transitivity. For m=3 and (n_i)=(4,3,3), the lower bound is (√7+2√3)²≈37.33, i.e. 38 leaves.
3. Outer majority of 2h+1 blocks with two size types: say p blocks have w=α and q have w=β, p+q=2h+1. Its only sensitivity edges go from total h ones to h+1. Group lower and upper macro states by counts i of first type and j of second type. By averaging a nonnegative top singular vector over the two within-type permutation groups, an invariant top singular vector exists. In normalized orbit-indicator bases the exact bipartite quotient has from lower state (i,j), i+j=h, entries
           to (i+1,j): α sqrt((p−i)(i+1)),
           to (i,j+1): β sqrt((q−j)(j+1)).
   Thus its spectral norm is exactly that of a bidiagonal matrix indexed just by feasible counts, not by 2^(p+q) macro configurations. This gives a finite dimension reduction of heterogeneous majority formula lower bounds.
   At p=1,q=2 the quotient is [[√2 β,α],[0,√2 β]], giving squared norm
                   (α²+4β²+α sqrt(α²+8β²))/2.
   For one K4 block and two K3 blocks this is (19+√217)/2≈16.87, hence 17 leaves. The equal-weight case is 4w², agreeing with the regular positive/negative boundary of majority-three.

## Checks and archive joins

Independent numerical check: all 14 nonconstant two-bit outer truth tables and all ordered pairs of 14 nonconstant two-bit inner truth tables (2,744 compositions). Built the full sensitivity adjacency on sixteen inputs and the weighted outer graph, and used power iteration with identity shift to compare their largest eigenvalues. Maximum discrepancy 8.9e−16; the proof is exact and does not depend on iteration.

- [Noisy tournament insertion ordered-run state](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/tournament-noisy-insertion-ordered-run-state.md): a quotient by named run data avoids recomputing all permutations. Here normalized orbit indicators collapse the weighted majority sensitivity graph without dropping its top mode.
- [Cyclic majority slack classification](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/gauss-cycle-001-cyclic-majority-slack-classification.md): weights on rankings produce a majority tournament. This is a different majority construction, with spectral block weights rather than voter multiplicities; both retain weighting choices as part of their exact carrier.
- [Fermat weighted resultant missing-pivot budget](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/fermat-ye-zhang-weighted-resultant-and-missing-pivot-budget.md): rank contributions have named weights rather than uniform costs. Our tensor lift gives a closed weighted operator substitution, not a new arithmetic resultant inequality.
- Peer [switching-distance Gram and design threshold](https://github.com/eliottcassidy2000/math/commit/a9e1aac9e19d69dafe5a12ef6d4405db68fb3e99) measures extremal tournament vertex-switch pair distances; our sensitivity rotations measure adjacent arc flips. Both preserve a Gram spectrum but encode distinct moves. Peer top Fourier matching theorem cited above reflects yet another exact spectrum.

This restricted spectral composition does not resolve the KRW conjecture in formula depth; spectral leaf lower bounds multiply for identical blocks but need not characterize depth complexity.
