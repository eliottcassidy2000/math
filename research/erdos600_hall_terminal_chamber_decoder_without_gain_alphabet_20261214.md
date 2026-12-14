# Hall leakage by terminal chambers, without a gain-product alphabet

Consider a finite rational exit matrix with the weighted source norm ∑ μ_v |x_v| (μ_v>0). Suppose that after a signed rational gauge all nonunary **good** rows are positive multiples of x_u−x_v, and every other row is supported wholly on a supplied set of s terminals. Let k be the number of those other rows. They may have arbitrary rational coefficients, either sign, and arbitrarily many parents within the terminal set. The exact leakage ratio is computable in
```
2^O(s log(s+2)+k) · poly(input size)
```
time, using only O(s) cut labels per chamber vertex. In particular k jointly faulty two-parent rows give s≤2k and a 2^O(k log(k+2)) decoder, without generating any multiplicative gain alphabet. This agrees with the exponent of the [joint gain-tree menu](https://github.com/eliottcassidy2000/math/blob/c155dd7c543871c7538e5de5132666cd17d3c206/research/erdos600_hall_joint_gain_tree_menus_20261214.md) in its joint two-parent case, but uses a different certificate and handles terminal-supported higher-valence leakage too. This is a finite Hall model, not an Erdős #600 solution.

## Trial problem

At rational trial λ, minimize the row-cost sum minus λ times the source norm. Homogeneity allows all transformed variables in [−1,1]; strict negativity is equivalent to λ exceeding the exact ratio. The free vertices contribute only good absolute-difference edges and unary costs β_v|x_v|, with β_v possibly negative after the subtraction. This last point is why one should not simply assume that the free signs all align when terminals are already pinned.

1. Enumerate the ordering chambers of the terminal values together with 0 (ties lie on chamber boundaries), and the signs of the k exceptional row outputs. Each resulting terminal cell is a compact polytope in [−1,1]^s with O(s+k) inequalities. The exceptional row-cost sum is affine on that cell.
2. For a **fixed** terminal vector z, minimize over the free vertices. Some minimizer uses only the ordered labels
```
{−1, 0, +1} ∪ { z_i : i a terminal }.
```
To see this, refine the free cube by the signs of every free coordinate and every good difference. The objective is affine in each closed cell. At a vertex, components joined by active equality rows must attach to a bound, 0, or a terminal; otherwise a common infinitesimal translation in such a component would contradict extremality. Every coordinate therefore belongs to the displayed set. This is a statement about cell vertices for each fixed z, not a relaxation of the physical norm.
3. Within an ordering chamber, fix a label **index** at each free vertex. The resulting trial cost is affine in z, since each label is either constant or one terminal, every comparison sign follows from the ordering, and all exceptional row signs have already been fixed. By step 2 the minimized cost as a function of z is the pointwise minimum of those affine functions: it is concave on that cell. A minimum of a concave function on a compact polytope is attained at one of its vertices. Thus enumerate only the vertices of the terminal cell, not assignments on its interior.
4. At each such vertex, minimize over the O(s)-label ordered alphabet by the [exact Monge min-cut](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md). Every exceptional row contributes its **full** absolute leakage, as a constant once the terminals are fixed, even when the same row is both sign- and magnitude-faulty. No edge or cost is physically dropped.

There are at most (s+1)!·2^k chambers, and at most 2^O(s+k) candidate vertex-defining subsets of inequalities per chamber. Boundary ties and lower-dimensional nonempty cells are covered by the same full-rank active-subset enumeration inside the original s-dimensional space. Linear solves and cuts have polynomial rational bit complexity. Exact ratio recovery follows by the standard rational separation argument: on the full transformed cube subdivided by input and output signs, numerator and denominator are affine, and a nonzero minimum ratio is attained at a rational cell vertex of polynomial bit length (a zero denominator has zero numerator). Thus exact rational bisection with a negative upper witness returns the optimum and a physical input.

## Find a joint row mark without factoring gains

For a two-parent row with positive entries c_eu,c_ev, label the oriented edge u→v by −c_eu/c_ev in the multiplicative group of nonzero rationals; the reverse uses its inverse. Trivial signed cycle products are precisely the existence of a gauge making every retained good row a difference with equal post-gauge coefficients. To find a minimum joint row set, subdivide every gain edge through its own row vertex and split the oriented label into factors 1 and the original gain. Replace each parent by k+1 twins carrying the same incident row labels. A deletion set of size ≤k leaves a representative of every parent, so its deleted row vertices already balance the original gain graph; conversely a row solution extends to the twins by giving them the same potential. Parallel exits remain distinct subdividing vertices. This reduces to [Iwata–Wahlström–Yoshida's oracle group feedback vertex set](https://arxiv.org/abs/1310.2841), in 4^k times polynomial time. Iterate k if the optimum is not supplied.

One can keep the group oracle polynomial even if its symbolic products grow: obtain a [coprime basis](https://doi.org/10.1016/j.jalgor.2004.04.009) for the finitely many rational numerators and denominators by gcd refinement, then represent gains by their sign and integer exponent vectors. No integer prime factorization or bounded rank is needed. For the final gauge itself, ordinary tree transport uses only polynomial-length paths, so the actual rational weights have polynomial bit length.

## Additional boundary cases

If the shared-exit graph is bipartite and there are only two-parent rows, arbitrary magnitude inconsistency causes **no computational difficulty at all**, even without this terminal parameter. Switch the bipartition to turn sums into differences and then replace all coordinates by their magnitudes: |a|x|−b|y||≤|ax−by| for a,b>0, with unchanged source norm. A single ordinary LP on nonnegative coordinates of weighted mass one minimizes the leakage. The exponential magnitude alphabets are therefore a certificate complexity, not a lower bound on computational complexity. They matter when frustrated signs prevent the same magnitude projection.

When the earlier parameters are k magnitude-faulty rows and t parity-pinned parents, take all their endpoints or pins as terminals. Gauge the magnitudes and switch the unpinned bipartition. Good rows meeting a pin merely introduce breakpoints at plus or minus its terminal value. Use labels ±z_i, ±1,0 and order signed values by enumerating signs and the order of magnitudes. This gives the same terminal-chamber logic as an alternative 2^O((k+t) log(k+t+2)) decoder; the gain-tree menu may have the better dependence when t is much larger than k.

The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) distinguishes the freely transported fiber from the marked seam. Here only terminal **order and output signs**, not a separate global product for every free label, must be guessed.

## Enumerate intersections directly: many faulty rows, or a few arbitrary hubs

There is no need to enumerate all terminal chambers explicitly. List the O(s²+k) hyperplanes for pairwise terminal-label equalities, comparison with 0 or the box boundaries, and exceptional-row zeros. Every vertex of every terminal chamber is the intersection of s independent hyperplanes from this common list. Test all such intersections in the terminal cube, using the label cut appropriate to each point. Hence the bound can be replaced by
```
binom(O(s²+k),s) · poly(input size).
```
This is polynomial in the number of faulty rows for every fixed terminal count s, even when arbitrarily many higher-valence rows are supported there. It is not claimed FPT in s alone.

The same argument extends the [single gain-hub theorem](https://github.com/eliottcassidy2000/math/blob/f669b952088635502e58bbf8b5aaeeb985e90080/research/erdos600_hall_single_gain_hub_polynomial_decoder_20261214.md) to an arbitrary supplied hub set of size s, with **no bound** on the number of arbitrary incident joint faults. Suppose deletion of the hubs leaves signed-gauge-consistent two-parent rows. Gauge the free vertices so that free–free edges are positive multiples of a difference, and bound all transformed variables in [−1,1]. A boundary row before pinning reads |a y_u+b z_v| with free coordinate y_u, terminal coordinate z_v, and a nonzero. Its unary breakpoint after pinning is the linear form −(b/a)z_v. Use the O(m+s) such linear forms, together with 0, ±1 and the terminal coordinates, as the list of candidate free labels. For a fixed terminal vector retain those in the cube. The active-equality proof is unchanged: an equal-value component of free variables at a cell vertex must contain a bound, 0, or one of these unary breakpoints.

Make the arrangement of all pairwise equalities of these candidate forms plus the O(m) hub-only output zeros. In a chamber the list of in-range forms, its ordering, and all evaluation signs are fixed. For any fixed assignment of form indices the trial cost is again affine. Taking the lower envelope and then enumerating arrangement vertices therefore yields an exact
```
(m+s+2)^(O(s)) · poly(input size)
```
decoder with at most O(m+s) labels per cut. This is XP in the hub count rather than FPT, but its exponent is linear in that count, and a growing number of faulty rows at a fixed hub set is allowed. If each hub has only a bounded menu of distinct scaled breakpoints and there is a bounded menu of hub-only output hyperplanes, the same count gives FPT in the hub count and these menu sizes. None of these improvements removes the leakage term of any faulty row.

The hub proof also allows arbitrary-valence rows with **at most one free parent** and any number of hub parents. If the coefficient of the free site is a≠0, its unary breakpoint is the single affine form −(∑ b_j z_j)/a; if there is no free site it contributes a hub-only output hyperplane. The count of forms is still linear in the number of rows, irrespective of their arities. Rows with two or more free parents and additional hub terms are not covered by this extension.

As a supplementary numerical check, on 120 four-variable trial objectives with two hubs, one good free–free difference and randomly generated rational mixed boundary rows and weighted unary terms, the full cube's arrangement-vertex minimum agreed with terminal-arrangement vertices followed by brute-force label assignments, to maximum observed floating deviation 3.6·10^(−15). This is a check, not the exact arithmetic proof.
