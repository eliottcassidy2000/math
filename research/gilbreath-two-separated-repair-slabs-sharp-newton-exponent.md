# Two separated repair slabs halve the local Newton order

Fix a moment degree r≥1 and a separation fraction ρ>0. On b slots, prescribe each named interval quota and the integer binomial moments of degrees 1 through r. Let two of the intervals each have length L and let their starts be separated by at least ρb. Each repair interval may omit a sufficiently small fixed fraction of its slots. The other intervals may have arbitrary forbidden sites.

Put m=ceil(r/2). If a joint fractional representation has all the prescribed counts and moments and margin μ from 0 and 1 on the **two repair intervals alone**, the target is realized by a distinct subset whenever
```
μ ≥ C_(r,ρ) [log(2L) + (b/L)^m] / L .
```
The correction bank uses that many sites (without the division by L), and every switch acts inside a single repair interval. Therefore **L=b^α with α>m/(m+1) suffices with vanishing margin**. This exponent is sharp in the general forbidden-site model. Already at degree two the critical exponent improves from 2/3 for one slab to **1/2** for two. Degree four changes from 4/5 to **2/3**. Nothing here implies realization by consecutive prime gaps.

Sources: [one-slab saturation](gilbreath-newton-saturation-with-named-slab-quotas.md), [its sharp obstruction](gilbreath-named-slab-repair-sharp-sublinear-exponent.md), and the [exact degree-two and degree-three joint capacities](gilbreath-separated-repair-slabs-exact-low-degree-budgets.md). The claim here is about **every sufficiently interior integer target and exact distinct-slot rounding**, not just the extremum in one moment direction.

## A joint coordinate system before reserving sites

Split the derivative orders across the two intervals as m₀=floor(r/2) and m₁=ceil(r/2). Write x=i/b, centers p₀,p₁ at their starts, and δ=L/b. The map from polynomials of degree ≤r modulo constants to their Taylor coefficients of positive orders 1,…,m₀ at p₀ and 1,…,m₁ at p₁ is invertible: the derivative of a kernel polynomial has roots of multiplicities at least m₀,m₁, but degree at most r−1. The operator and its inverse are uniformly bounded for centers separated by ρ in [0,1].

Take one interpolation polynomial Q for each unit Taylor coordinate of order k. In repair slab s use the feature (Q(x)−Q(p_s))/δ^k, and include the two separate slab counts as features. This changes the equation basis, not the target. The features are uniformly bounded. On the selected slab the feature is t^k plus higher powers with bounded coefficients, where t=(x−p_s)/δ. On the opposite slab the first possible power is t^(m_other+1), multiplied by a nonnegative power of δ because m₀,m₁ differ by at most one.

The normalized two-slab Gram matrix is uniformly positive definite on complete intervals. For δ>0 a vanishing combination would make one polynomial constant on a whole interval, hence constant everywhere, and the two extra count coordinates then also vanish. At δ=0, first restrict to the slab with the larger number of jets: all off-slab terms vanish there and its monomials force its own coefficients to zero. Restrict to the other slab next. Compactness gives a uniform bound, and the finite grids converge uniformly to the same Gram matrices since these bounded polynomials have bounded degree and coefficients in t. Removing a sufficiently small fraction of coordinates preserves the bound.

## Real corrections, then exact discrete cleanup

In each designated interval reserve [zero-lower-grade primitive switches](contracted-newton-zonotope-exact-distinct-subset-saturation.md) of grades assigned to it, using both signs and binary dilations up to a fixed positive fraction of L. A grade-k switch changes its first surviving local binomial moment by f^k at dilation f. Higher local moments in that interval have changes O_r(f^k L^(j−k)). Such a radix bank pays any signed integer of size O(b^k) with O_r(log(2L)+(b/L)^k) reserved slots. The usual translation count puts all required copies at disjoint legal positions: a fixed support has Ω_r(L) possible starts, and each forbidden or already reserved slot blocks only O_r(1) starts. Reserve r separate such banks, plus the cleanup bank described below.

Initialize each switch's negative sites selected and positive sites unselected. In the bounded joint features above, freezing all reserved sites moves the normalized target by at most a constant times the number of reserved sites. Refit only the free sites in the two slabs using the inverse Gram matrix. The required change per free coordinate is O_(r,ρ)([log(2L)+(b/L)^m]/L), including both count equations. Thus it fits in the assumed margin. Round by cumulative mass separately in each named slab. Since its remaining quota is integral, the prefix error resets to zero at every slab boundary. The resulting global binomial residual in grade j is O_r(b^j) by summation by parts.

For clarity, in the correction phase use the residual vector normalized in grade j by b^j. A grade-k correction of local size A in the slab at integer start a gives the ideal normalized vector with entry
```
(A/b^k) binom(a,j−k)/b^(j−k)   for j≥k, and 0 otherwise.
```
The remaining terms have size O_r(δ |A|/b^k), by the higher-moment estimate and binomial translation. The ideal column matrix converges uniformly to the transpose of the two-center Taylor map just proved invertible. Its inverses are uniformly bounded. Given normalized residual E, solve in these columns and round each required local size A to the nearest integer. Paying those integers with one bank gives normalized residual O_(r,ρ)(δ ||E||+1/b). Every switch preserves its own quota. The error estimate uses the sum of absolute amplitudes, bounded by the absolute integer demand in each grade because each radix expansion uses just one sign.

Repeat r times using disjoint banks. With r fixed, the normalized residual is O_(r,ρ)(δ^r+1/b), so its unnormalized grade-j size is O_(r,ρ)(L^j+b^(j−1)). Pay it exactly in increasing grades in just one repair interval, now reserving all grades there. Translate coordinates to its start if desired: the same estimate holds by integer binomial translation. An earlier grade k changes grade j by at most O((L^k+b^(k−1)) L^(j−k))=O(L^j+b^(j−1)). The cleanup bank at grade j thus needs O_r(log(2L)+1+(b/L)^j/b) slots. This is O_r(log(2L)+(b/L)^m), since the assumed margin with μ≤1/2 implies L≳b^(m/(m+1)) and r−m≤m. Hence all banks fit the promised reservation size. All changes are on disjoint slots; there is no residue-only step and no reuse, even at the top degree.

## Matching obstruction

Take b=4D+1, with D a large power of two. Give [0,D] quota one but allow only 0 and D. Put clean half-full repair slabs of length L at 2D and 3D, and fix every other quota to zero. Give both distant sites weight 1/2, and set every weight in the repair slabs to 1/2. Choose L divisible by a power of two larger than r+1. All target moments are integral: the distant-site binomial coefficients in positive degrees through r are even, and the sum of each binomial polynomial over either repair interval is even by Pascal summation and binomial parity.

Test the polynomial P with derivative P′(x)=(x−2D)^(m−1)(x−3D)^(m−1), of degree 2m−1≤r. Choosing either distant site rather than its half-half average requires changing its P-moment by Ω_r(D^(2m−1)). Across either repair interval P varies only by O_r(D^(m−1)L^m), so with its count fixed the entire adjustment there is O_r(D^(m−1)L^(m+1)). The two intervals together still need L^(m+1)≳D^m. This proves the exponent is necessary under the same general assumptions, despite perfect half margins and an integral exact fractional center. The obstruction is a polynomial flat to order m−1 at both centers; one center could instead be made flat to order r−1.
