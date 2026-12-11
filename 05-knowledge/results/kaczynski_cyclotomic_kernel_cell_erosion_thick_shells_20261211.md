# Eroded kernel cells and thick convex shells for cyclotomic clocks

The [kernel Voronoi construction](https://github.com/eliottcassidy2000/math/blob/1834251f263def607335ad68d66c4d77bfc390b1/05-knowledge/results/gauss_cyclotomic_ideal_voronoi_progression_free_20261211.md) can save both a factor close to 2^f in its centered census and a factor of order f in its shell count, in the respective regimes below. It remains invariant under the clock and still excludes an entire bank of positive integer barycenter equations together.

Let O=Z[ζ_N], f=φ(N), I an ideal of index Q, K≥2, and C=V_I/(2K) the scaled kernel Voronoi cell. All barycenter equations \(\sum a_i x_i=A y\) with positive integer weights, \(A=\sum a_i\le K\), lift literally from points of C∩O: their difference belongs to \(I\cap (2A C)\subseteq I\cap V_I=\{0\}\). The same cell is injective in O/I.

## Centering without losing the whole diameter factor

Every nonzero z∈I has squared trace norm ≥f Q^(2/f). Indeed the principal ideal it generates has index at least Q, and AM–GM over the f complex absolute squares gives the claimed norm bound. Thus the inradius of C is at least \(\sqrt f Q^{1/f}/(4K)\). The ambient lattice O has covering radius at most f/2 by unbiased rounding in the cyclotomic power basis, whose vectors each have length \(\sqrt f\).

Put \(\delta=2K\sqrt f/Q^{1/f}\). If δ<1, the shrunken cell (1−δ)C lies at ambient covering-radius distance inside C: the δ-part of C contains the radius-f/2 ball, and convexity gives the inclusion. Every point of (1−δ)C thus lies in a fundamental Voronoi tile of O whose center is in C∩O. Comparing their volumes yields
\[
 |C\cap O|\ge Q(1-\delta)^f/(2K)^f.
\]
One may always take the maximum with Gauss's centered difference bound \(Q/(4K)^f\). In particular when \(Q^{1/f}\gg K\sqrt f\), the leading exponential base approaches 2K instead of 4K, without a noninvariant translation.

## Thick annuli with the same exact exclusion

A nonconstant literal barycenter with all its points in O satisfies
\[
 \frac1A\sum a_i\|x_i\|^2-\|y\|^2
 =\frac1A\sum a_i\|x_i-y\|^2\ \ge\ \frac{2f}{K}.
\]
In fact each nonzero difference is an algebraic integer of squared norm at least f, and at least two differences must be nonzero because their positive weighted sum is zero. Hence one half-open norm interval of length 2f/K excludes all these equations, exactly as a singleton norm shell would. For midpoints this interval length is f. Choose the best of this partition and the spacing partition supplied by the norm divisor \(w=N/\mathrm{rad}(N)\).

Using Gauss's radius bound for I, the largest squared norm in C is at most \(R_C^2=f^3Q^{2/f}/(16K^2)\). There are at most \(1+\lfloor R_C^2/\max(w,2f/K)\rfloor\) cells in the better of the two partitions. Thus an invariant bank avoiding all the prescribed barycenters has size at least
\[
 \frac{\max\{Q/(4K)^f,\ Q(1-\delta)_+^f/(2K)^f\}-1}
      {1+\lfloor f^3Q^{2/f}/(16K^2\max\{w,2f/K\})\rfloor}.
\]
For example at fixed K and squarefree clocks, the thick annulus improves the polynomial part of the denominator by order f. At powers of two the norm divisor is already f (the same as the midpoint interval length), so those improvements are alternatives rather than multiplicative. This does not improve the f=o(log Q) exponent threshold by itself; it improves the losses inside the regimes where the existing construction applies.
