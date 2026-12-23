# Exact optimal tree occupancy count and Takagi entropy (171)

Manifest only: 000171-random-cnf-bounded-depth-frege, tree 7720ea48f491449b3db30f660e395e8da05b723b. Independent tree combinatorics. [168](https://github.com/eliottcassidy2000/math/commit/2f92f0d05d7825a8d41ff7be6850d10e4815de3e) computed jet energies by merging marginal queues; [170](https://github.com/eliottcassidy2000/math/commit/a202017833b9c68d62dee42b3651232ce2aaa5e7) gave exact period. Now count EVERY optimal leaf assignment and obtain a continuous fractal entropy law for regular branching.

Let all incoming non-root edge weights be positive, and N_v(k) count distinct optimal nonnegative leaf allocations of total k in subtree v. Each child's marginal list is strictly increasing because its edge weight is positive. At the threshold for choosing k entries from the merged list, let b_c be the number of child entries strictly below threshold, and T the children with one entry exactly at threshold. Put l=k-sum b_c. Then
   N_v(k) = [z^l] prod_(c notin T) N_c(b_c)
                    prod_(c in T) (N_c(b_c)+z N_c(b_c+1)).
Leaf counts are one. This is exact: any optimal integer allocation selects all strictly cheaper marginals and precisely l of the tied children; all internal choices within a child are independent once its total is specified. The parent edge cost is fixed at total k and contributes no further ties.

For rational weights the count itself is periodic with the exact denominator q of harmonic leaf proportions, since translating every optimizer by q pi bijects the unrestricted minimizing lattice cosets at k and k+q. Feasibility in both directions is guaranteed by the no-negative minimizer theorem of 170. This does not assert that the COUNT has minimum period q, only that it divides q.

## Balanced d-ary tree
For a full regular tree of depth h with equal positive edge weights at each respective depth, every child cost is identical and strictly convex, so totals differ by at most one. Write k=d q+r, 0<=r<d. Then
   N_h(k)=binom(d,r) N_(h-1)(q)^(d-r) N_(h-1)(q+1)^r,
   N_0(k)=1.
This depends only on d and h, not the positive level weights. At every depth ell, exactly k mod d^ell vertices receive floor(k/d^ell)+1 and all others receive floor(k/d^ell). This follows by induction from balanced splitting and the total count. Consequently the log count is a sum over all depths of interpolated local binomial entropies.

Define the period-d continuous piecewise linear function L_d(x) with values L_d(j)=log binom(d,j) at integer j=0,...,d (endpoints both zero). For k=floor(d^h t), t in [0,1], define t_h=k/d^h. Grouping the balancing law by depth gives the exact finite identity
   log N_h(k)/d^h = sum_(j=1)^h d^(-j) L_d(d^j t_h).
To verify, at depth ell=h-j, the vertices have occupancies floor(d^j t_h) and the next integer in proportions 1-{d^j t_h} and {d^j t_h}. Their local log binomial counts are precisely the endpoints of L_d. Multiplicity d^ell then gives d^-j weighting.

Therefore as h→infinity the normalized count converges UNIFORMLY on [0,1] to
   S_d(t)=sum_(j>=1) d^-j L_d(d^j t).
Indeed the tails are uniformly O(d^-h) and t_h differs from t by <=d^-h; every term's Lipschitz constant after weighting is bounded independently of j, so the first h terms change by only O(h d^-h). The function is continuous and satisfies the exact dilation recursion S_d(t)=d^-1 L_d(dt)+d^-1 S_d(dt), with t considered modulo one in S.

At d=2, L_2(x)=2 log(2) dist(x/2,Z), so S_2 is literally log(2) times the classical Takagi function sum_(j>=0)2^-j dist(2^j t,Z). Thus a recursive spectral jet determinant has a second, much finer counting invariant whose entropy is the same fractal function as binary digit carries. In the ternary case the local piecewise-linear function has a central plateau rather than the binary triangular peak. This is a concrete odd/even branch transition awaiting an exact extremal analysis.

Roots: [digit histogram power-triangle entropy budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/digit-histogram-power-triangle-entropy-budget.md), [Sierpinski trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [cap-two-wall fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md). Peer Fibonacci counts of distinct Smith profiles count possible integral layers; here the determinant valuation can be fixed while its named minimizing allocations have this fractal entropy. Not a calculation of actual tournament isomorphism sequences.
