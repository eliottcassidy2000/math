# A tapered two-neighborhood shield improves the square-log constant to 3/8

The [two-neighborhood refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796943439681759) uses the trimmed spectrum, giving upper coefficient 27/64 for a uniformly thinned triangular corner. A nonuniform thinning improves the coefficient to **3/8**, using the same two-neighborhood certificate and the independent inner matching.

For fixed field size Q and α>1, set H=(α−1)log_Q n with a harmless additive O(log log n) enlargement at the end. There is a deterministic set of
\[
(3/8+o(1))H^2
\]
refreshed entries with retained correlation at most n^(−α). This is an upper bound, not a global optimality statement. The optimality below is only over monotone probability tapers depending on the sum of the two corner depths.

## Build the shield

Normalize row and column depths by H' = H+C√(H log H). Independently erase the entry at depths i,j with probability
\[
p((i+j)/H'),\qquad p(s)=(1-\tfrac23s)_+ .
\]
Its support is a triangle of side about (3/2)H'. If r<s are two row depths, monotonicity makes each column's union probability at least g((s+j)/H') with g=2p−p². The same applies to the reflected column test because the probabilities are symmetric. Crucially,
\[
g(t)=(1-4t^2/9)_+\quad(t\ge0),\qquad \int_0^\infty g(t)\,dt=1.
\]
Since g≤1, the expected union size is at least H'−s−O(1). For every pair with s≤H, its independent column indicators have bounded sum of variances O(H'), so a Chernoff bound and the margin in H' give at least H−s neighbors simultaneously for all pairs of rows and columns with positive probability tending to one. Rows beyond H require no positive bound. The total expected budget is the Riemann sum
\[
(H')^2 \int_0^{3/2}s(1-\tfrac23s)\,ds+O(H')
= (3/8)(H')^2+O(H').
\]
Concentration gives a deterministic realization satisfying both union tests at cost (3/8+o(1))H².

## Translate to the trimmed spectrum

Use [Shannon's exact two-row rectangle and singleton spectrum](https://github.com/eliottcassidy2000/math/blob/ec1415bde87655dfe7c26c1ca3b52ad1071b1ad5/05-knowledge/results/shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md). At a pivot with all final shield columns in its unforced tail, expose the first two kept rows r,s. The probability of that first pair is π²Q^{-(s−2)}, and the union constraint multiplies avoidance by at most Q^{-(H-s)}. Sum over pairs with s≤H. If s>H, at most one of the first H rows was kept; that alone costs O_Q(H Q^-H), or the two-row support is impossible if the pivot precedes H. Thus surviving non-singleton rectangular mass at such a pivot is O_Q((1+H)^2 Q^-H).

For pivots inside the last shield bank, expose instead the first two kept tail columns in order of depth from the right. The same argument applies with the row and column roles exchanged, since all shield rows are available. If exactly one tail column was kept, treat the forced pivot column as the second column. Its depth d satisfies Pr(this one tail column)=π Q^{-(d−2)}, and the column-union condition costs Q^{-(H-d)}; forced-pivot adjacency holds for every shield row (well before the pivot). This yields the same bound including the single-tail cases. Empty tails never enter the spectrum.

Add a crossing matching of k=ceil(log n/|log(1−π²)|) entries using disjoint rows and columns just inside the shield. It multiplies the ordinary avoidance probability at each interior pivot by (1−π²)^k. On that interior the same first-pair estimate applies even if one disregards whether the resulting support is two-row, provided the exceptional case of at most one kept shield row is charged through its small probability. The remaining O(H+k) boundary pivots have the upper bound already established. Genuine singleton Fourier mass is exponentially small in n. The resulting correlation is O_Q(poly(H+k)Q^-H/n); increase H by O(log log n) to absorb the polynomial factor. This change and the matching's O(log n) entries are lower order.

## Why a linear taper is extremal within this template

A symmetric monotone profile of the form p(x+y), with 0≤p≤1, suffices for the union certificate whenever ∫(2p−p²)≥1; the latter is also necessary for its limiting row test at depth zero. For given s the strictly convex function
\[
s p-\lambda(2p-p^2)
\]
is minimized on [0,1] at p=(1-s/(2\lambda))_+. With λ=3/4 this profile saturates the coverage integral, so integrating the pointwise inequality proves that 3/8 minimizes ∫s p(s) among all such tapers. This is an exact variational optimum in the sum-coordinate class. Achieving or disproving 3/8 among arbitrary asymmetric shields is a separate extremal problem.
