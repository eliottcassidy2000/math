# Powerful-window tails: the optimal cover face gives the full logarithmic power

For fixed integer offsets i=1,…,N, let B_i retain the full p^e at site i when e≥2. Let A be a fixed 0–1 incidence matrix with no empty row, and b a vector of positive thresholds. Test ∏_i B_i^(A_ji)≥T^(b_j) for every row j. Define the cover polyhedron and its minimizing face by

    Q = {x≥0 : Ax≥b},       c=(1/2,…,1/2),
    α = min_(x∈Q) c·x,      P = {x∈Q:c·x=α},       d=dim P.

Assume P contains a point with every coordinate positive. Then the simultaneous natural density is asymptotic to

    E · vol_d(P) · 2^(-N) · ∫_K exp(−c·z) dz · T^(-α) (log T)^d.

Here L=span(P−P), K={z∈L^⊥ : A_j z≥0 for every j tight on all of P}, and integration uses Euclidean measure on L^⊥. E is the strictly positive arithmetic factor

    E = ∏_p (1−1/p)^N E_p[√(∏_i B_(i,p))].

The zero-dimensional volume of a singleton is one. In particular the full log exponent is the dimension of the optimal face, not the number of constraints. This extends the [fractional-cover power exponent](https://github.com/eliottcassidy2000/math/blob/a3d6ad3918810c7ada2c5713e29a56d5316459a2/research/erdos367-935-powerful-pattern-fractional-cover-exponent.md). The positivity assumption is important: if some coordinate vanishes identically on P, its true arithmetic law may survive the scaling and the displayed Euclidean constant need not apply unchanged.

## Continuous square carriers

The independent-prime model and sitewise square extraction are as in [the log-simplex theorem](https://github.com/eliottcassidy2000/math/blob/e489052ccd16ac9a603b34ed3229e8c22c45e16e/research/weil-erdos367-935-powerful-window-conditional-simplex.md). The convolution correction h(r) satisfies Σ|h(r)|(∏r_i)^z₀<∞ for some z₀>1/2. Before introducing that correction consider the continuous surrogate to the square carriers: each has density (1/2)e^(−y/2) on y≥0, where y is the logarithm of its squared value. Set t=log T. The event is y∈tQ. Choose x₀ in the relative interior of P, with all coordinates positive, and write y=t x₀+v+z, with v∈L, z∈L^⊥. The shared tight rows force z∈K. Inactive rows and nonnegative coordinates constrain v but do not affect the limiting feasible z cone.

For fixed z∈K, the normalized v-section t^(-d)vol_d({v:y∈tQ}) converges to vol_d(P). Indeed after scaling by t its defining affine inequalities converge to those for P−x₀; each restriction nonconstant on L has boundary of measure zero, and an inactive restriction constant on L is strict at x₀ and becomes automatic. The same limit holds with any fixed lower bounds y_i≥b_i′: the subset of P on which some coordinate is zero has d-volume zero because x₀ is positive (when d=0 it is empty).

The cone K has c·z≥η|z| for some η>0. If a nonzero z∈K had c·z≤0, x₀+εz would be feasible for sufficiently small ε by the slack of inactive inequalities and the strict positivity of x₀. This would improve the minimum or give a point of P outside x₀+L, both impossible. Compactness of the unit section yields η. Every section has volume O((t+|z|)^d), since nonnegative y with c·y=αt+c·z has all coordinates O(t+|z|). The exponential factor is e^(−αt−c·z), and dominated convergence now proves the geometric factor in the formula. The cone has nonempty interior in L^⊥, since projecting the all-ones direction onto L^⊥ strictly raises every active row. These active rows vanish on L and are nonzero.

## The discrete carrier has the same constant

At carrier value m² the discrete mass is 1/m². The matching logarithmic interval [2 log m, 2 log(m+1)) has continuous mass 1/[m(m+1)]. The ratio is at most two, and tends to one uniformly when all m exceed an arbitrarily large fixed M. Since A is nonnegative, every continuous interval box whose lower corner satisfies the inequalities is contained in the continuous event. Conversely inside the region with every m≥M, start with the stronger continuous inequalities obtained by translating the event by δ times the all-ones vector, where δ≥2 log(1+1/M). Lowering each coordinate to its interval corner then still passes the original test. Translation costs only exp(−Nδ/2) in the continuous weight. The discarded coordinate slabs have negligible relative continuous mass by the positive-face property proved above; their discrete mass is dominated by 2^N times continuous mass in slightly enlarged slabs. Letting M tend to infinity proves agreement of constants.

For a fixed signed correction r, replace y_i by y_i+log r_i, gaining ∏√r_i in the continuous density and adding fixed lower bounds. The same proof gives unchanged geometric constant, times that gain. The full discrete tail for each term is bounded by 2^N∏√r_i times the unshifted continuous integral (discard lower bounds), giving a summable dominating bound. Evaluating the extracted correction at z_i=1/2 sums the gains to E, completing the proof. This is a sequential natural-density statement, not a pointwise upper bound for Erdős #367/#935.

## Examples

* A single k-site window gives d=k−1. A cover with an odd cycle of edge tests has a single optimal point, all shares 1/2, so d=0. An even cycle has one free alternating direction and d=1. The same geometric formula proves both log factors without a separate parity calculation.
* For the [aligned blocks and all intermediate sliding tests](https://github.com/eliottcassidy2000/math/blob/6a82e649bcef6dc8a6e7ec183b622211d318c081/research/littlewood-erdos367-935-sliding-exceedance-catalan-tableaux.md), the optimal face is the product of m uniform-simplex allocation shapes cut by partial-sum interlacing. The constraint cone and arithmetic factor are unchanged from testing only aligned blocks (the bridge tests are not tight throughout the face). Its volume ratio is exactly the rectangular-tableau fraction.
