# Signed finite-population correction for the rooted selector

A refinement of [Euler's O(N^−1/2) coupling](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md). Keep exactly r distinct omitted reads, with K relevant reads out of N, and assume r,K both lie between c√N and C√N for fixed positive c,C. The target may depend on arbitrary forbidden subsets of the core, not just pairs. Let a_j be the good fraction among j-element subsets of the K core reads, setting a_j=0 for j>K. Set

    F(x) = exp(−x) Σ a_j x^j/j!,          μ = rK/N.

If P denotes the true fixed-quota success probability, then uniformly over all tables of allowed subsets,

    P = F(μ) − (1/r + 1/K) (μ²/2) F''(μ) + O_{c,C}(N^−1).

This gives a signed correction instead of an unsigned error bar. Conditioning on the number of distinct omissions on the core is important: a_j is the density over *injective* sets. If Q is the Poisson-with-iid-labels probability (Euler's diagonal-compatible step-kernel expression in the pair case), then the same statement in those coordinates is

    P = Q + (μ²/(2K)) F'(μ) − (μ²/(2r)) F''(μ) + O_{c,C}(N^−1).

One can therefore keep the cut-law comparison and correct for actual sampling without mixing repeated core labels into the physical observation model.

## Proof

Conditioned on j active omissions, all j-element subsets of the core occur with equal probability. The hypergeometric mass is

    w_j = (r)_j (K)_j (N−K)_(r−j) / (j! (N)_r).

Here (x)_s is the falling factorial. Set π_j=exp(−μ) μ^j/j!. For j≤N^1/12, take logarithms of w_j/π_j and group as follows:

1. The factors (r)_j/r^j and (K)_j/K^j contribute −j(j−1)(1/r+1/K)/2 + O((1+j³)/N).
2. The bulk term (r−j)log(1−K/N)+μ contributes jK/N−rK²/(2N²)+O((1+j)/N).
3. The difference of falling-factorial logs at N−K and N contributes rj/N−Kr²/(2N²)+O((1+j²)/N). In detail, split the sums of log(1−i/(N−K)) and log(1−i/N) at i=r−j. On the common range the difference of the terms is −iK/N² + O(iK(i+K)/N³); on the j remaining terms subtract log(1−i/N)=−i/N+O(i²/N²). Thus the individually O(N^−1/2) quadratic log terms cancel in their difference.

After exponentiation this gives, with uniform integrable error O((1+j⁴)/N),

    w_j/π_j = 1 − (1/r + 1/K) [j(j−1)−2μj+μ²]/2 + O((1+j⁴)/N).

For the truncated tail take m=floor(N^1/12), use E(J)_m=(r)_m(K)_m/(N)_m≤C_1^m, and divide by m!; the Poisson tail with any fixed polynomial weight is also negligible. Sum against 0≤a_j≤1. The Poisson differentiation identity multiplies its j-th mass by [j(j−1)−2μj+μ²]/μ². This proves the first expression.

For the label-Poisson version, Poisson splitting visits each core label independently with mean μ/K. The number of distinct labels is Bin(K,1−exp(−μ/K)), with mean λ=μ−μ²/(2K)+O(N^−1). At fixed λ, the binomial/Poisson likelihood expansion has the same correction with 1/K alone: expand (K)_j/K^j and (K−j)log(1−λ/K)+λ. The derivatives of F up to any fixed order are uniformly bounded by the corresponding finite differences of [0,1]-valued coefficients, so Taylor expansion from λ to μ is uniform. This gives Q=F−μ²(F'+F'')/(2K)+O(N^−1); substituting proves the second expression.

## Sign and scope

For a complete forbidden core (every pair fails), F(x)=e^(−x)(1+x), hence F''(μ)=e^(−μ)(μ−1). Against the injective Poisson reference, the leading correction is positive below μ=1, negative above, and vanishes at μ=1. Thus the naive sign of “sampling without replacement” is not universal. At r=K=√N and N=640,000, directly summing the hypergeometric recursion gives N times the residual after the injective correction about 0.245560 for a complete forbidden core, 0.150064 for two compatible cliques, and 0.229943 for a complete bipartite compatible core. These are checks, not assumptions of the proof.

Arbitrary allowed-subset tables include longer-suffix failures if their full support is in the K recorded core labels. Edges or witnesses outside the marked core require a separate estimate. This is a finite sampling theorem about the selector, not a prime-adjacency statement.
