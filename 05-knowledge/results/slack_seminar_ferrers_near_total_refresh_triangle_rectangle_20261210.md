# Near-total Ferrers refresh: only triangles and separated rectangles obstruct the singleton floor

The [exact Ferrers star correction](https://github.com/eliottcassidy2000/math/blob/6b0f8664391ce6d141882567a02dc1204e68bfa9/05-knowledge/results/shannon_ferrers_exact_star_correction_and_four_corner_influence_20261210.md) and the [critical matching transition](https://app.slack.com/archives/C0CR5PHT4LR/p1796943297707419) focus on the first refreshes. At the opposite end, when almost every entry is refreshed, the optimal profiles have a different exact geometry. A triangle or a separated 2×2 rectangle is the first obstruction; there is no obstruction from a pure star of any degree.

For fixed Q let t_e be the probability entry e is left unchanged, independently across upper entries. Write M=Σ_e t_e. Normalize the covariance mass as in the star correction, so total mass before refreshing is V_n. Then

    scaled remaining covariance ≥ (Q−1) Q^(−n) M.                 (1)

Equality holds **if and only if** the directed graph of entries with t_e>0 contains neither of these two ordered patterns:

* r<s<c with entries (r,s), (r,c), (s,c);
* r<s<c<d with entries (r,c), (r,d), (s,c), (s,d).

Consequently for every retained budget 0≤M≤E_n, where E_n is the extremal edge count avoiding the two patterns, the exact optimum is the right side of (1). Every profile meeting the budget on such a graph is optimal, including profiles with many partial refreshes. For M>E_n the optimum is strictly larger. This does not conflict with the [strict fractional corner optimizer](https://github.com/eliottcassidy2000/math/blob/16543cc333a0d51d09528e52e420572a79363696/05-knowledge/results/gauss_ferrers_exact_fractional_refresh_design_20261210.md) in the logarithmic-refresh regime; the budget here counts entries *retained* near total refresh.

## The cancellation and the two exact spectral atoms

Use the exact spectral-support description from the star formula: choose a pivot j, independently retain eligible rows ≤j and tail columns >j with probability π=1−1/Q, force column j, suppress the diagonal, and discard outcomes with no tail column. Sum over pivots. Subtract the explicit star correction, and ignore empty support.

For a specified single-row support with row r and column set T of size u≥1, the only possible pivots are r and, if u≥2, min T. At pivot r the forced column has no entry, and the retained tails must be exactly T. Its mass is (Q−1)^(u+1) Q^(−n). At pivot min T the forced column is an actual edge, with the other u−1 columns in the tail, giving (Q−1)^u Q^(−n), and this second possibility requires u≥2 due to the nonempty-tail rule. The subtraction is (Q−1)^u Q^(−n) [Q−2+2·1_(u≥2)]. Therefore the singleton mass is exactly (Q−1)Q^(−n), independent of its location, and the mass of every larger star is zero.

Any support containing two or more rows has no subtraction. If its pivot row is among its retained rows, choose that row, an earlier retained row, and one tail column: the three triangle edges are present. If its pivot row is not retained, choose two retained rows and one tail column: together with the forced pivot column this gives the separated rectangle. Conversely each specified triangle is an exact positive support (take pivot s, rows r,s, and tail c). Each specified separated rectangle is likewise an exact positive support (pivot c, rows r,s, tail d). For either the mass is exactly (Q−1)^3 Q^(−n), from its unique possible pivot and three independent retained marks.

The covariance after refreshing is Σ_(S nonempty) μ(S)∏_(e∈S)t_e with nonnegative μ. Singleton contributions give (1). The above geometric characterization proves both directions of equality, and also gives the explicit lower bound for excess mass

    (Q−1)^3 Q^(−n) · [Σ_triangles ∏_(e in triangle)t_e
                                  + Σ_rectangles ∏_(e in rectangle)t_e].

If M≤E_n, a support of size E_n realizes any real such budget. If M>E_n every feasible profile has a positive motif term, and compactness makes the optimum strictly above (1). In particular exact zero covariance under independent refresh requires refreshing every entry, despite the much faster asymptotic decorrelation at the logarithmic scale.

## Size of the terminal regime

E_n is of order n^(3/2), independently of Q. For the upper bound regard upper edges as a bipartite graph with separate copies of row and column indices. Any two rows share at most one neighbor: two common columns would automatically occur later than both rows, making a separated rectangle. Thus Σ_c binom(indegree(c),2)≤binom(n,2), which by Cauchy–Schwarz yields E_n≤n(1+√(4n−3))/2.

For the lower bound use q² points and q² nonvertical affine lines over a finite field F_q; join each point to its q incident lines. Put all points before all lines. Triangles are impossible, and two points lie on at most one nonvertical line. This gives q³ retained entries on 2q² sites. Taking q a suitable power of two gives the uniform lower bound of order n^(3/2). A single block matching alone would only give order n, while an arbitrary dense rectangle would violate the floor immediately.

Direct binary Walsh checks at sizes n=2,3,4,5 over all retained subsets give E_n=1,2,4,6, respectively; all 2,7,40,357 motif-free retained graphs hit exactly the singleton floor, and all other retained graphs have positive excess.
