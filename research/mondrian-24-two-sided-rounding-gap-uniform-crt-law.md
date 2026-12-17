# Two-sided Mondrian rounding has a uniform CRT law across prescribed gaps

The [rounding law](https://github.com/eliottcassidy2000/each-problem/commit/999da98bb8fc033e518b2161a5c19b115dd61196) tracks how far the best shorter side falls below its continuous ceiling at a fixed gap. Without extra valuation or primitivity requirements, varying the *prescribed* gap gives a clean exact distribution. It does not replace the minimum-gap aspect frontier by a different optimization problem.

Measure canvas side lengths in units of 24. The two sides are Au and Bv with A=672, B=275, gcd(A,B)=1 and period M=AB=184800. Fix the absolute gap d>0 (physical gap 24d). On the two signed progressions Au−Bv=±d the shorter sides have residues r_+ and r_- mod M. Each residue is eventually fully populated: the scales grow along a Bézout line, and the finite list of forbidden tile ratios removes at most finitely many members. If r_+=Bv is taken from the positive line, negating that pair produces a negative-line representative with smaller side −Au=−r_+−d. Thus the directed gap h=r_-−r_+ mod M obeys
`h ≡ d (mod A), h ≡ −d (mod B)`.
The first congruence uses r_+≡−d mod A. Multiplication by this CRT sign is an involution and a unit mod M. Therefore as d runs through any complete residue bank mod M, the directed separations h run uniformly through 0,…,M−1. If d is sampled only among units mod M, h is uniform on the units as well. This is independent of the choice of Bézout origin.

For a fixed d, measure the residual slack x in the shorter-side ceiling, allowing the real ceiling's phase to run uniformly through a period. The two cyclic gaps are h and M−h (for h=0 interpret as one nonzero gap M). The conditional tail at x≥0 is [(h−x)_+ +(M−h−x)_+]/M. Average this over the M gap classes: for 0≤x≤M, with k=floor(x), the exact tail is
[
\frac{(M-k)^2-(2(M-k)-1)(x-k)}{M^2}.
]
Indeed at integer k the two triangular sums add to (M−k)²; the tail is affine between consecutive integers. Integrating, the exact mean is M/3+1/(6M), in units of 24. With x expressed as a fraction of M the shape differs from (1−x/M)² by at most 1/(4M²). Sampling a real area budget uniformly up to a growing upper bound gives the same phase limit: the ceiling is obtained from b(b+d)≤budget (up to the fixed side units), whose density in b is affine, and weighted full periods have the uniform phase limit.

At one fixed d the conditional mean remains [h²+(M−h)²]/(2M), so pooling across d is a different observable. This is an exact two-axis arithmetic mechanism in the named 24-tile pattern. It asserts neither a new square partition nor a global area minimum.
