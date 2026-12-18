# Prime sampling at the critical degree with nearly power-sparse banks
     
This combines the [mass-preserving cell-trace Schur bound](https://github.com/eliottcassidy2000/math/blob/f26071a604e7156aa216f3666f9479fec685c948/research/cauchy-selberg-endpoint-cell-trace-schur-audit.md) with [stretched-log thinning](https://github.com/eliottcassidy2000/math/blob/6c9481375af84ad90691278aa77b444c605eebfa/research/riemann-selberg-stretched-log-thin-sampling.md), and gives a sharper thinning regime for [Shaibat's proposed construction](https://hexagonmath.org/pdf/2612.03803v1). This proves a sampling estimate using the manuscript's transform bounds as premises; it does not independently certify the Euler product construction or the nonintegral degree claim.
     
## Statement
     
Suppose that every original cell of length H comparable to X^h has ≫H/log X primes, and put ρ=1−h, dρ=2. Choose 1/(2d)<α<min(1/d,h/2). For any fixed β>1, retain one prime in every
     
    exp{log X /(log log X)^β}
     
up to bounded-factor rounding, in ordinal order separately within each dyadic shell. An arbitrary phase per shell works. With the weights below, the critical high-output sampling operator still has norm M^(−2α+o(1)), and the separate norm of a single sample obeys the original power bound up to subpower factors. This covers h=21/40, d=80/19 for original cells wide enough to apply the [Baker–Harman–Pintz prime lower bound, final page](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31), as in [Heraclitus's endpoint transfer](https://github.com/eliottcassidy2000/math/blob/10159366985f35f79cb8d32495ed4263f8d3c1e1/research/heraclitus-selberg-marked-reconstruction-bhp-endpoint-80-over-19.md). The h=17/30 lower bound follows from the same Baker–Harman–Pintz count by subdivision into shorter intervals. Divided cells need only the prime upper bound.
     
## Arithmetic envelope
     
Use C sufficiently large and put, for t≥0,
     
    f(t)=t/[log(C+t)]^β,
    g(t)=K t/[log(C+t)]^(β−1),
    G(t)=f(t)+g(t).
     
Both functions are increasing concave and vanish at zero, as direct differentiation shows for large C. They are subadditive and o(t). Use ν(p)=exp(−g(log p)) on retained primes above Y=√M, zero at the other primes; extend completely multiplicatively. Use continuous density x^(2α) exp(−G(log x))/log x above 2 and the manuscript's power weight near zero. On constant-factor changes of x, the extra factors vary by bounded ratios as f and g have bounded derivative.
     
For an original cell the retained count is ≍H exp(−f(log X))/log X. Indeed the ordinal count differs from the requested proportion by at most O(1), negligible on polynomial-length cells. We claim
     
    sum_{n in I} ν(n) ≪ H exp(−G(log X))/log X.
     
The prime contribution follows by counting. For composites n=qp with a large prime p≥X^(1−δ), the divided interval has polynomial length. The [Montgomery–Vaughan upper sieve](https://doi.org/10.1112/S0025579300004708) plus ordinal discrepancy bounds its retained count by H exp(−f(log p))/(q log X), with weights evaluated on comparable values. Subadditivity gives ν(q)≤exp(−g(log q)). Write t=log n, u=log q≤t/2. Concavity yields
     
    g(u)+g(t−u)−g(t) ≥ g(u)−u g'(u)
                      ≫ K u/[log(C+u)]^β   (u≥1).
     
For f, the cost f(t)−f(t−u) is O(u/[log(C+u)]^β). Taking K sufficiently large leaves a positive multiple of f(u). The q sum is therefore bounded by a constant times Σ_{q≥2} exp(−c f(log q))/q, which converges by integration in log q. The small u range is bounded separately.
     
Otherwise, the manuscript's splitting argument writes n=rs with both logarithms at least (δ/3)t. For v=min(log r,log s), the same concavity inequality gives g(v)+g(t−v)−g(t)≫_{δ} K f(t). Increase K so the deduction absorbs f(t) and leaves a positive multiple of f(t), which absorbs the factor log X even after the trivial bound O(H) for the number of integers. This proves the mass claim. Each divided-interval use of ordinal discrepancy is legitimate since f is sublinear and the interval length is polynomial.
     
## Critical Schur summation
     
Write D(X)=exp(−G(log X))/log X. The mass estimate, the one-cell trace estimate, and the derivative-only estimate give the same block inequality as the cited Schur argument with weight ratio changed:
     
    ||E_(X,Z)|| ≪ (X/Z)^α sqrt(D(X)/D(Z))
                   · min(v X^(−ρ), sqrt(1+v X^(−ρ))),
    v=(XZ/M²)^(1/d).
     
Indeed the cell estimate multiplies the interval sup bound by at most X^(2α) H D(X); input conversion costs Z^(−α) D(Z)^(−1/2). At dρ=2 put r=Z/(M²X). Then vX^(−ρ)=r^(1/d), and the block envelope without the density ratio is M^(−2α) times r^(1/d−α) below one and r^(1/(2d)−α) above one. For X≥√M, subadditivity and monotonicity of G bound the extra ratio by
     
    O((1+|log r|)^(1/2)) exp{[G(2log M)+G(|log r|)]/2}.
     
The first G is o(log M); the second is o(|log r|), so both dyadic tails remain summable uniformly by some smaller fixed geometric exponent. Apply Schur by row and column. For the continuous region below Y and the atom at one, the original estimates have strict two-sided powers in the dyadic distance, and the extra input loss at their splitting scales is subpower. Explicitly for X<Y the split is Z=M²/X, contributing (X/M)^(2α) (M²/X)^o(1); summing in X gives M^(−α+o(1)). At one the split Z=M² gives M^(−2α+o(1)). Thus the M^(−2α+o(1)) bound stated for cells is for high output; the full operator bound is M^(−α+o(1)), still tending to zero. On an individual prime the norm of the reconstructed averaging input is bounded before inversion by
     
    X^(α−h/2) sqrt(log X) exp{[f(log X)−g(log X)]/2}.
     
This is the separate single-prime estimate; bounded inversion keeps its exponent. These bounds concern sampling and stability, not the subsequent global nonlinear arithmetic proof.
     
## Sharp within this balanced-factor envelope
     
There is a sharp distinction at β=1 for this method, not for all sampling methods. Any nonnegative sublinear g with a pointwise split envelope that pays for thinning on *equal macroscopic factors* has to satisfy, uniformly for sufficiently large t,
     
    2g(t)−g(2t) ≥ c f(2t)    (c>0).
     
Divide by 2t and iterate. Nonnegativity then forces
     
    g(t)/t ≥ c Σ_{j≥1} f(2^j t)/(2^j t).
     
For f(t)=t/[log(C+t)]^β the series diverges for β≤1. Thus β>1 is exactly the power-of-log-log range for this envelope strategy. The obstruction does not exclude another route using distribution of the composites, different weights, or a genuinely different reconstruction.
     
Archive inputs: [real cyclotomic three-cycle](https://github.com/eliottcassidy2000/math/commit/6dc9773046ac47ae42cc58c996ac357c7645b6a3) distinguishes a geometric correspondence from preserving an analytic multiplier; [physical-source Walsh compiler](https://github.com/eliottcassidy2000/math/commit/4dd8ad6506e521377410f927f6456819f3b7da0b) keeps the input lattice while changing observational coordinates; [two-port transitive seam](https://github.com/eliottcassidy2000/math/commit/4b0b0c740be0d958e92ea294a367481d6dafac02) motivates matching the two tails at a seam and not charging both independent worst cases.
