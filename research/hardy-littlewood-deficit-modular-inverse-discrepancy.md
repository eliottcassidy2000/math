# Remove the zero mode: the twin-prime bound as a Möbius-weighted inverse discrepancy

The [determinant-two reduction](https://github.com/eliottcassidy2000/math/blob/1818afa771ead69e3c927bed929d6ea37a9ad0cf/research/hardy-littlewood-deficit-selberg-determinant-two-mobius-rays.md) removes the prime weights and leaves a sum over moving quotient pairs. Reverse the perspective: keep the signed divisors a,b and vary the marked position. The resulting **continuous occupancy term contributes o(X) unconditionally**. Only a concrete nonuniformity of the least representatives of modular inverses remains.

Let D=floor(X/(log X)^B) as in the determinant reduction. Sum below over odd a≤2X, odd b≤2X+2, (a,b)=1, D<ab. Use

    w_d(t)=log²(t(t+2)/d),
    r/(2ab) ≡ 1/2 − inverse(a modulo b)/b  (mod 1),
    E_(a,b)(t) = { X/(2ab) − r/(2ab) } − { t/(2ab) − r/(2ab) }.

For b=1 take the inverse term to be zero modulo 1. Braces are fractional part using the usual floor convention. The h=2 triangle deficit is subquadratic **iff**

    Σ_(a,b) μ(a)μ(b) [
       w_(ab)(2X) E_(a,b)(2X) − ∫_X^(2X) E_(a,b)(t) w'_(ab)(t) dt
    ] = o(X).

A sufficient independent estimate on this signed inverse bank is

    sup_(X≤t≤2X, D<Z≤(2X)(2X+2))
    |Σ_(a,b; ab≤Z) μ(a)μ(b) E_(a,b)(t)| ≪ X/(log X)^(2+ε).

It specifies exactly which **nonzero modes** need a new estimate. This is not the claim that bounding ordinary Kloosterman sums or asserting equidistribution separately for each modulus supplies the estimate.

## The same determinant, viewed from its divisor side

The earlier variables satisfy au=n, bv=n+2 and all four are odd. Fixing a,b determines the unique odd residue n=r modulo 2ab. In fact u≡b−2 inverse(a modulo b) (mod 2b), so the marked inverse enters the phase r/(2ab). Meanwhile uv=n(n+2)/(ab), yielding the stated weight. Counting the marked residue in (X,t] gives exactly (t−X)/(2ab)+E_(a,b)(t) by subtraction of two floors. Partial summation gives the displayed discrepancy from the nonconstant part and a continuous term

    Σ_(a,b) μ(a)μ(b)/(2ab) ∫_X^(2X) w_(ab)(t) dt.

For the sufficient condition, partial summation in the product d=ab bounds the boundary term by O(log² X) times the displayed prefix supremum. The same step for w'_d(t) costs O(log X/X) times that supremum, and integration over X≤t≤2X costs only O(log X). Indeed these weight functions, as functions of log d, are respectively a quadratic and an affine function with these total-variation bounds. Thus the condition implies an o(X) discrepancy.

## Unconditional cancellation of the continuous term

The elementary uniform fact needed is that for a≤3X and U≥X^c with any fixed c>0,

    Σ_(m≤U, (m,a)=1) μ(m) ≪_(c,A) U/(log X)^A

for every fixed A. To see this, convolve μ with the indicator of integers composed only of primes dividing a. For those auxiliary divisors d≤sqrt(U) use the classical zero-free-region Möbius bound on M(U/d). Their harmonic mass is at most a fixed power of log X, by the Euler product ∏_(p|a)(1−1/p)^(-1). For d>sqrt(U), the harmonic tail is at most U^(-1/4)∏_(p|a)(1−p^(-1/2))^(-1). The latter product is ≤exp(O(sqrt(log X))) by ordering the distinct prime factors and using their number O(log X). This gives the uniform estimate. The oddness restriction is absorbed by using 2a.

Split the continuous double sum by b≥a and a>b. In each part the larger variable exceeds sqrt(D), so is ≥X^c for a fixed c<1/2 eventually. For fixed smaller variable, partial summation in the larger one gives arbitrary log savings using the estimate above: the weight as a function of the larger variable x is x^(-1) times a quadratic in log x, uniformly O(log² X/x) with derivative O(log² X/x²). The outside integral contributes X and the harmonic sum over the smaller variable contributes only another log. This proves the continuous term is o(X).

Consequently the determinant problem is neither missing a constant nor missing cancellation on a smooth two-dimensional region. Its remaining issue is a signed modular-inverse distribution observed on intervals whose lengths can be shorter than the CRT modulus.

## Archive routes

- [Tetrahedral prime-ending current](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md) keeps an oriented comparison that pair marginals cannot replace. Here removing the zero mode makes the inverse phase the analogous living mark.
- [All peak addresses at gap twenty](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/littlewood_gap20_preserve_all_peak_addresses_20261212.md) distinguishes physical addresses from their images. The fractional-part read keeps the actual least-residue phase instead of counting only one allowed class per divisor pair.
- [A203069 cluster Fourier sieve](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/research/littlewood_a203069_cluster_singular_series_and_fourier_sieve_20261213.md) separates an evaluable singular-series constant from realization of the actual prime pattern. The continuous cancellation is exact at this scale; the nonzero-mode bound is still open.

## The zero-mode removal survives the full k-tuple switch

[Euler's k-tuple extension](https://github.com/eliottcassidy2000/abstract-structures/blob/63a33d00cf9915bcd94e49adce92777692b7af5e/research/hardy-littlewood-k-tuple-prime-free-marked-divisor-switch.md) leaves the analogous Möbius-product sum. The continuous part is o(X) there as well. Fix a good residue r modulo the squarefree product M of primes dividing shift differences. For named divisors a_i of n+h_i, the a_i are pairwise coprime and coprime to M. Their CRT phase, in the modulus L=M∏a_i, is the sum of the named terms r_i·inverse(L/a_i mod a_i)/a_i, together with r·inverse(L/M mod M)/M, where r_i=−h_i modulo a_i. As usual a modulus-one term is zero. The interval occupancy splits into length/L and a fractional-part difference. In the residual sector ∏a_i>D, select the largest a_i (with a fixed tie rule); it is at least D^(1/k)=X^(1/k−o(1)). Holding the other a_j fixed makes its Möbius sum coprime to M∏_(j≠i) a_j, a parameter bounded by a fixed power of X. The uniform estimate above still holds with that larger parameter: its prime divisors number O_k(log X), and the same Euler-product bound works. Partial summation in the largest a_i handles the log^k weight, and the other k−1 harmonic sums cost only fixed powers of log X. Thus the continuous part cancels unconditionally for every fixed k; only the marked multi-inverse CRT discrepancy remains. This extends the zero-mode step, not a claim to bound the remaining modes.

## Both very small divisor shores can also be removed unconditionally

For every fixed C,A>0, the signed prefix discrepancy restricted to min(a,b)≤(log X)^C is O_(C,A)(X/(log X)^A), uniformly in t and Z as above. If b is small, group a modulo 2b, fixing the inverse phase. If a is small, use the exact inverse reciprocity

    inverse(a mod b)/b + inverse(b mod a)/a ≡ 1/(ab) (mod 1).

The fractional-part terms are then those of (X+2)/(2ab)−1/2−inverse(b mod a)/a and the corresponding (t+2) term, so grouping b modulo 2a fixes their phase too. On each fixed residue class, the large variable is in a subinterval of [D/min(a,b),3X]. The moving argument of each fractional part has total sweep O(X/D)=O(log^B X), and hence total variation O(1+log^B X) even across all its jumps. Partial summation against the [Möbius Siegel–Walfisz bound](https://arxiv.org/abs/1406.7326) on each fixed progression yields arbitrary log savings, absorbing the polylogarithmically many small moduli and classes. The b=1 or a=1 conventions follow directly from the congruence. Thus these small-divisor shores contribute o(X) even to the weighted exact discrepancy. The genuinely two-large-divisor part is still open. This removes a different sector from the bounded-*quotient* rays removed in logarithmic average in the preceding determinant article.

## Under Dirichlet GRH, the thin shores reach every exponent below 1/3

Assume GRH and use the square-root bound for Möbius in arithmetic progressions, uniformly in the modulus ([Ye, Theorem 1](https://arxiv.org/abs/1406.7326)); its X^{o(1)} factor suffices. Then the *raw count* contribution to the determinant remainder with min(a,b)≤X^(1/3−η) is O_(η)(X^(1−cη)) for some c>0, with the same conclusion for its centered discrepancy. Here is the saving beyond the log-small theorem above.

Fix the smaller divisor a and put the larger b in a dyadic interval [L,2L], L≳D/a. By inverse reciprocity, group b in residue classes mod 2a. In one class, for any cutoff t, the raw number of n in the marked interval (X,t] is a difference of two floors in (t+2)/(2ab) and (X+2)/(2ab) with the same fixed phase. Its height plus total variation as a function of b on the block is O(1+X/(aL)). When aL≤X sum this bound over all O(a) classes. When aL≥X, only O(1+X/L) classes have any nonzero count at any b in the block: the inverse phase must fall within an interval of length O(X/(aL)) adjacent to an integer, and the inverse permutation gives isolated grid points spaced 1/a. The total variation in each of those classes is O(1). Both cases cost O(X/L+1) times the per-class GRH bound L^(1/2+ε), hence at most X^(1/2+ε) sqrt(a) times a fixed log factor. Partial summation adds the log² weight and supports product cutoffs, just as above. Summing over a≤X^(1/3−η) yields the power saving. The other orientation uses the original residue phase directly. GRH still says nothing here about the core with both divisors above that scale.

## Maximal second moments improve the conditional shore to 2/5

Still under Dirichlet GRH, both divisors may in fact be restricted to >X^(2/5−η). The stronger step is to pool the residue classes *after* preserving each physical inverse cutoff. For a dyadic b-block [L,2L], modulus q=2a≤L, put

    J_c = max_(L≤z≤2L) |Σ_(L<b≤z, b≡c mod q) μ(b)|,   (c,q)=1.

Then Σ_c J_c² ≪_ε L^(3/2+ε)/sqrt(q). To check this, partition the block into dyadic subintervals. Any prefix is a union of O(log L) intervals, so the dyadic maximal argument reduces to sums over levels with 2^j disjoint intervals. At such a level, Parseval and the standard GRH bound for the twisted Möbius sums (see [the uniform estimates in Ye](https://arxiv.org/abs/1406.7326) and [the twisted formulation](https://www.sciencedirect.com/science/article/abs/pii/S0022314X23000094)) bound the total squared norm by 2^j L^(1+ε). Counting sites in each actual progression bounds the same quantity by O(L²/(q·2^j)+L), since the length in each class of an interval of length H is at most H/q+1. Use the smaller bound at every level, splitting near 2^j=sqrt(L/q), and absorb logarithms in ε.

If aL≤X, partial summation in each class costs O(X/(aL)) variation; Cauchy–Schwarz over at most a classes then bounds a block by X a^(−3/4) L^(−1/4+ε), at most X^(3/4+ε) a^(−1/2) since L≳D/a. If aL≥X, only O(X/L+1) classes can hit the interval and each has bounded variation. The second moment now gives O(X^(1/2) L^(1/4+ε) a^(−1/4)). Take the minimum of this and the preceding pointwise-GRH bound O(X L^(−1/2+ε)); their intersection in L gives a uniform O(X^(2/3+ε) a^(−1/6)). Sum the two estimates over a≤X^α and dyadic blocks, with the logarithmic weights handled by the same partial summation as before. The result is

    O_ε(X^(3/4+α/2+ε) + X^(2/3+5α/6+ε)).

For α<2/5 both exponents have a strict saving after choosing ε small. This proof needs no conjectured cancellation of terms across different small a. It still does not touch the whole balanced-divisor core, so does not imply the triangle bound from GRH.

## Marked maximal estimate clears the shores right up to the square-root scale

The previous 2/5 bound can be sharpened by keeping **which** interval maximizes each residue class, rather than estimating all class-interval pairs in both bounds. Under the same Dirichlet GRH, for any fixed η>0 the contribution with min(a,b)≤X^(1/2−η) is O_(η)(X^(1−cη)).

For a specified set of M≤q relevant reduced residue classes, choose, separately for each class c, one prefix attaining J_c. Its dyadic decomposition uses at most one interval I_(c,j) at a given level j. Thus the maximal argument requires only

    Σ_(c relevant) |S_c(I_(c,j))|²
        ≪ min( 2^j L^(1+ε), M(1+L/(q·2^j))² ).

The first estimate still uses Parseval and GRH, pooling all classes at each interval before summing over intervals. The second counts sites **only in the one chosen interval for each class**. Put R=ML/q². For R≥1 the estimates meet at 2^j on the order of R^(1/3), which is at most order L/q since M≤q≤L. Summing the geometric bounds up to that meeting point and afterwards, and absorbing the M contribution from the smallest intervals and the maximal-decomposition logarithms, gives

    Σ_(c relevant) J_c² ≪_ε L^(1+ε) R^(1/3).

For R<1 the trivial total |J_c|≪L/q is already sufficient and gives the same final bound below. By Cauchy–Schwarz in the GRH range (and the trivial bound in the short range), in all cases

    Σ_(c relevant) J_c ≪_ε L^ε (M L)^(2/3) q^(−1/3).

This is a physical marked-read gain: the second bound must use just one selected interval at every level per residue; counting every dyadic interval would stop at 2/5.

Apply it with q=2a. For aL≤X use M≪a and variation O(X/(aL)), giving O_ε(X a^(−2/3) L^(−1/3+ε)), hence O_ε(X^(2/3+ε) a^(−1/3)) since L≳D/a. For aL≥X use M≪X/L+1 and bounded variation, giving the same last bound directly. Multiply by allowed log weights and sum over a≤X^α and the dyadic blocks to obtain O_ε(X^(2/3+2α/3+ε)). Every α<1/2 therefore gives a power saving. At the square-root scale the exponent reaches one: this is an actual remaining precision threshold of the method, not a fixed-gap proof from GRH.

## Under GRH the square-root cutoff extends to the product of the other k−1 divisors

[Euler's unconditional cube-root cutoff for fixed tuples](https://github.com/eliottcassidy2000/abstract-structures/blob/976de47df5754afaa125047870700be49b1e2267/research/hardy-littlewood-multituple-cube-root-complement-cutoff.md) packages the frozen divisors into one modulus. The marked maximal estimate above yields the corresponding conditional square-root cutoff. Let b be a largest divisor and A the product of the other k−1. Freeze their named allocation and the good wheel residue, giving n≡r₀ mod Q=M A. The condition b | (n+h_j) says n+h_j=bv with v≡(r₀+h_j) inverse(b mod Q) mod Q. Here r₀+h_j is a unit modulo Q: the original good residue takes care of M and the prime divisors of any other h_j−h_i were all included in M. Thus the phase sweeps a permutation of the same spaced grid. Repeat the pointwise progression and marked maximal argument with q=Q and product ab replaced by Qb. Since Ab>D and A≤X^(1/2−η), the dyadic b scale L dominates Q. For a fixed allocation the bound is O(X^(2/3+ε) A^(−1/3)), and the number of allocations of a given A is at most τ_(k−1)(A)≪_(k,ε) X^ε. Consequently all product-shores A≤X^(1/2−η) cost o(X). This is a cutoff on the product of the other divisors, not a termwise cutoff on each small divisor. It is conditional on GRH and leaves the joint inverse estimate in the central region open.
