# A shared layer proves the fractional classical height bound; shared masses do not supply it

This extends the [marked transport entropy source crosswalk](./absolute-shtuka-source-height-transport-determinant-entropy.md). The newly reconstructed sector is classical with measured rank and a common layer space. The counterexample below is an exact diagnostic for attempts to reconstruct the source by picking primewise layers with matching first moments; it is not a counterexample to the source height axiom.

## Same marked matrix and one layer law

Use a fixed integer column packet [I|V] and a probability space of ordinary lattice layers. A layer starts with the coordinate axes in a subset A, then adds the original columns V in order. Assume they span on each layer. Keep the initial axes and each original rank-increasing column in order, producing an invertible integer basis matrix B(A). As in the [ordered defect ledger](./absolute-shtuka-source-step-defect-order-and-marked-global-gap.md), the sum of step defects at p on that layer is v_p(det B(A)). The source column masses sh in the measured model are the expectations of the retained-column indicators.

On each layer, take the Gibbs perfect-matching transport for B(A), extend it by zero to the original rectangular board, and average. This gives a single supported transport w with row sums 1 and column sums sh. The entropy objective H_V(w)=Σ w_ji log|[I|V]_ji| − Σ w_ji log w_ji is concave in w. Thus
```
H_V(w) ≥ E H_V(w_A) ≥ E log|det B(A)| = Σ_p log p · E v_p(det B(A)).
```
The last step is valid because there are finitely many layer types (or by nonnegative Tonelli). Each extra column was exposed in the same original order, and all prime components used the same law of A. Hence gluing can be carried out at the level of the transport while retaining fractional ranks exactly.

Separately, in an ordinary or submodular rank model, feasibility of the prescribed transport need not use any entropy. For J any selected columns, the sum of their greedy rank increments is at most the rank of the join of only those columns: skipping predecessors can only increase a remaining marginal increment. That join lies in the coordinate envelope on the neighbors Γ(J), so its rank is at most |Γ(J)|. The fractional Hall inequalities follow. Together with total increment equal to the number of rows, the usual bipartite max-flow criterion supplies w. Thus “the feasible transport exists” and “it has enough cost to pay the prime defects” are distinct tests.

## Same sh, incompatible primewise layer laws on a single physical board

Take four coordinates and two added columns (1,1,1,1)^T and (0,2,3,5)^T. A layer has two initial axes; name it by the unordered *missing* pair ij. Both added columns always increase rank, and the determinant of the marked basis is, up to sign, the difference between the two selected entries of (0,2,3,5). The six magnitudes are
```
ij    12  13  14  23  24  34
D      2   3   5   1   3   2
```
Fix sh=(1/2,1/2,1/2,1/2,1,1). It is the same under every equal mixture of complementary missing pairs. At p=2, use layers 12 and 34: the expected valuation is 1. At p=3, use layers 13 and 24: again the expected valuation is 1. These are exact on the original matrix and the same column labels; both are individually realized with the prescribed sh. But no common layer law realizes these two readings, since the corresponding layer supports are disjoint. In fact the common law's largest total real defect price over all primes is log 3: the row-marginal equations force complementary pairs to have equal probability, so the only three extreme mixtures have mean prices log 2, log 3, and (log 5)/2.

The tournament dictionary is a four-vertex edge board: each edge has a scalar determinant mark and each possible equimarginal layer law is a mixture of the three perfect matchings. The 2-adic and 3-adic optimum live on different perfect matchings. The scalar column-mass report cannot tell these apart; retaining the common matching mixture does. This is a first example wholly inside the actual [identity columns | ordered additional columns] interface rather than an arbitrary set of purported local bases.
