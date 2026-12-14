# Exact individual-bit budget after the uniform tournament seam read

The [uniform spectral atlas](https://github.com/eliottcassidy2000/math/commit/b57c3779932823088e81367b4cf76e02fe1ed009) leaves additive row/column ambiguity. The [two matched registrations](https://github.com/eliottcassidy2000/math/commit/e543137257ac7683d270d44af58e3016faf619f1) repair it by marking 2n cells. If arbitrary individual cells may instead be marked, the exact fixed, atlas-independent budget is
    2n − (floor(n/2)+1) = ceil(3n/2)−1,  for n≥2.
The exact worst-case adaptive budget is n. The fixed upper bound uses traces; the adaptive bound uses the first two coefficients. The lower bounds hold even with the full spectral atlas.

## The test for a fixed set of marked cells

Put a bipartite edge between row i and column j if cell (i,j) is marked. The necessary and sufficient conditions are:
1. at most one isolated vertex on each shore;
2. no proper nonempty union of components with equally many rows and columns.

Necessity uses only the full-row and full-column constant-transcript families. Two isolated rows make the corresponding full-row boards indistinguishable, and likewise columns. A balanced union gives a full-row board from its row set and a full-column board from its column set which have the same number of ones and agree on all probes. They have identical full atlas by the rank-one formula.

For sufficiency, equal registered traces force the difference E of two binary matrices to be row-plus-column additive, with total sum zero. One can see this directly by subtracting traces from two registrations differing by a swap: each rectangular alternating difference of E vanishes, and averaging the traces gives the total. If only one axis of E varies, it must have a positive and a negative value on two fully unprobed rows or columns. If both axes vary, each axis has two levels one unit apart since E is integer with range inside {-1,0,1}. Thus E(i,j)=1_A(i)−1_B(j) for nonempty proper sets of equal cardinality. The marked edges force A∪B to be a union of connected components, prohibited by condition 2.

## Count the components

Let c be the number of connected components. There can be at most one isolate in total. A connected probe graph is already above the bound, so take c>1. Each component has a nonzero shore imbalance. The positive imbalances and absolute negative imbalances sum to the same D. Form proper prefix sums on each side, in any order. The two sets of prefixes are disjoint: equality would yield a proper balanced union. They occupy c−2 distinct positions in {1,…,D−1}, so D≥c−1. Each nonisolated component has at least one vertex on its smaller shore. Therefore n = D + sum of the smaller-shore sizes ≥ (c−1)+(c−1). This gives c≤floor(n/2)+1 and at least 2n−c edges.

For n=2t+1, take t disjoint stars of shore sizes (2,1) and one star (1,t+1). For n=2t+2, take t stars (2,1), an isolated row (1,0), and one star (1,t+2). All positive imbalances are +1, and the unique negative imbalance cancels them only by taking every component. These forests attain the fixed lower bound, simultaneously for every transcript.

## Adaptivity

Read n−1 cells of a matching. On those pairs the row/column potential difference is zero. There are at most n+1 components; more directly, the trace bank fixes the zero-sum block and the observed matching fixes either a unique board, a pair, or a constant-transcript row/column pair as follows. After n−1 matching reads, the missing matching entry is also determined by the trace for that matching. For any two candidates, their difference along the full matching is zero. Thus their difference has the form E(i,j)=a_i−a_j with the matching used to label columns. A nonconstant binary difference forces two potential levels, so every nonzero E is a difference between two distinct level sets. To choose one additional cell universally for this transcript, use the full trace record to find a pair of candidates with different entries, but this is sufficient only if the fiber has at most two candidates. The [binary spectral-fiber classification](https://github.com/eliottcassidy2000/math/commit/b57c3779932823088e81367b4cf76e02fe1ed009) supplies exactly that after matching reads: the single-axis families are fully resolved by the complete matching; the nondegenerate family started with at most two; in the full-row/full-column family the matching gives exactly one candidate of each orientation. Consequently the adaptive upper bound n uses the **full spectral atlas**, or the equivalent first-two-coefficient bank, as stated here, not just the trace bank.

For the adaptive lower bound fix a nontrivial constant-transcript level 0<k<n. As long as the probes form a matching, answer the first n−2 probes with at most k−1 ones and n−k−1 zeros. This stays possible because the two budgets sum to n−2. If a probe first repeats a row or column before n probes, choose that repeated shore as the true orientation. Extend the replies consistently while respecting the same budgets, possible since at most n−2 distinct vertices on that shore have been touched by n−1 probes. Two choices remain among the unseen labels. If all n−1 probes form a matching, their bits are compatible with distinct boards of both orientations, using the missing bit determined by k. Thus the algorithm needs n individual probes on some input. For n=1 the trace already gives the only cell.

This budget is for freely chosen cells, not a number of whole marked matchings. The **fixed** upper bound only uses traces; the **adaptive** upper bound above uses the full atlas or its equivalent first two coefficients.
