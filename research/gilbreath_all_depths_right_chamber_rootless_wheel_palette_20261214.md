# Every strict-right depth has an exact finite wheel palette

**Scope.** This extends [Hardy's quadratic wheel screen](https://github.com/eliottcassidy2000/math/commit/1e1396370d14c05afb946fc87920e2fd4281f4a5), using the [atlas distinction between reading and forcing](https://github.com/eliottcassidy2000/abstract-structures/blob/de9441f62c583fd4f304dbbf69797b0beddbfaf5/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md). Here a wheel certifies coprimality only. It says nothing about prime occurrence, bounded gaps, or the anchored wall.

Let r≥2 and let d be odd and squarefree, with every prime p|d larger than r. Write x_j for odd source positions and g_j=(x_(j+1)−x_j)/2. Work in the chamber whose first r−1 comparison rows all win right; the resulting rows are positive signed differences Δ^k g for k<r. Suppose the next absolute row has entries in {0,d}.

## Colors at a prime

Modulo p, the top-strip hypothesis gives Δ^r g=0 regardless of its comparison signs, hence Δ^(r+1) x=0. The source colors are exactly a polynomial P_p(j) of degree at most r, using the initial Newton differences of x. The factorial denominators are units because p>r. A run of at least p source positions sees every input mod p. Thus all source positions avoid p precisely when the polynomial has no root in F_p.

The exact-degree-r contribution to the local palette is

    (p−1) Σ_(s=0)^r (−1)^s binom(p,s) p^(r−s).

Indeed, demanding a prescribed set of s roots is equivalent to factoring off its monic product; if s≤r the remaining degree-r−s polynomial has arbitrary nonzero leading coefficient. If s>r there are no such degree-r polynomials. Summing this count over exact degrees 0,…,r gives the full local palette. At r=2 the constant contribution is p−1, the linear contribution vanishes, and the quadratic contribution is p(p−1)^2/2, recovering Hardy. Marked colors at different primes combine independently by CRT.

## Every word has a lift, with first half-gap 1 if desired

Pick any rootless local polynomial at each prime. Choose x_0 odd positive and the initial positive integers Δ^k g_0, 0≤k<r, in the corresponding CRT classes given by Δ^(k+1)P_p(0)/2. Given any finite or infinite binary word e_j, prescribe Δ^r g_j=d e_j. Integrate downward one row at a time via y_(j+1)=y_j+z_j, where z is the next row. The top prescribed row is nonnegative and every lower initial value is positive. Every lower row therefore remains positive, and the first r−1 comparisons really do win right. The source positions obtained by summing twice the half-gaps retain their rootless colors modulo all p. No eventual periodicity of the word is needed.

In particular one can require each local polynomial to have exact degree r and still set g_0=1. Start with a monic irreducible polynomial F of degree r over F_p. It has no root, and because r<p its evaluation function is not constant. Some adjacent values F(a),F(a+1) differ; otherwise cyclic adjacency would make it constant. Translate the argument by a and scale the output by 2/(F(a+1)−F(a)). This preserves degree and rootlessness and makes the first color difference 2. Consequently g_0=1 satisfies all associated congruences exactly. (If only a unit first gap is required for smaller odd wheel primes as well, a quadratic baseline still works at any depth r≥2, but the exact-degree-r counting statement above is for p>r.)

The upshot for the staircase coloring is precise: increasing the observed depth and even demanding a maximal-degree, root-free color at every wheel prime cannot exclude a single binary top word in this chamber. A new constraint must use information beyond this finite wheel model, such as genuinely consecutive prime positions or a quantitative gap budget.

Finite replay: evaluated all 28,234 exact-degree polynomial candidates for (p,r) = (3,2), (5,3), (7,4), (11,3). The inclusion–exclusion count matched in each case.
