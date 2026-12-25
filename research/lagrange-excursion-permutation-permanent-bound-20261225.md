# Excursion permutation cost tends to the independent cost

This refines the good-slot accounting in [Heraclitus’s note](https://github.com/eliottcassidy2000/each-problem/commit/ee7e926279fed551445e7c8554d159153f9cb570) on the stage construction of the [pinned Plasma paper](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/excursions.tex#L521-L837). The [Brégman permanent bound, as proved by Radhakrishnan](https://doi.org/10.1006/jcta.1996.2727), avoids paying an order-one constant per good slot even in dense good blocks.

## Dense good blocks, fractional factors allowed

There are K slots, including g good slots. Each slot factor under each shift is a number in [0,1], and each good row has total at most Kψ. The bad factors may be replaced by 1 in an upper bound. The expected product for a uniform permutation is exactly the permanent of this K×K padded matrix divided by K!, since a permutation chooses distinct shifts. Set s=ceil(Kψ). The permanent is nonnegative, coordinatewise nondecreasing, and linear in one row with the others fixed. In each good row, the maximum over [0,1]^K with sum at most the integer s occurs at a binary vertex with at most s ones. Applying this row by row and then Brégman's inequality gives

    E product ≤ [(s!)^(1/s)/(K!)^(1/K)]^g.

If ψ=0 and g>0 the expectation is zero. A fractional refinement is possible: enlarge each good row to sum exactly Kψ, write Kψ=t+α, and decompose into extreme rows with t ones and at most one fractional entry α. Each extreme row is a mixture of nested binary rows of sums t and t+1. Row-linearity and Brégman replace (s!)^(1/s) by (1−α)(t!)^(1/t)+α((t+1)!)^(1/(t+1)), using f(0)=0. It is also valid to take the minimum with the sparse injection estimate (Kψ)^g/(K)_g. The factorial-ratio bound is sharp for fully good blocks when s divides K and the allowed positions form disjoint all-one s×s blocks.

For fixed ψ>0, write Λ_K=(s!)^(1/s)/(K!)^(1/K). Elementary integral bounds on log factorial give Λ_K≤(s/K)exp((1+log s)/s), so Λ_K/ψ→1. At K=1000, ψ=.1, Λ_K=.10282421256, rather than eψ=.27182818285. Neither proof replaces a permutation by independent samples.

## Actual parameter consequence

In the source's parameters subsection, a is chosen first, then ψ, then a divisible window length s_source, and finally K' as any positive multiple of s_source/a and 2·3^(2s_source−1). K' is fixed before the external scale ℓ grows. Thus one can choose any fixed ψ<2^(−a/varsigma') and then choose K' sufficiently large along the allowed multiples that Λ_K' ^varsigma'≤2^(−a). The fitting step's k'=4^(2d+5), with d=ceil(t1 K'), will then be larger; this is not a claim of simultaneous improvement in every finite constant.

Indeed in each block the uniform permutation and conditional count choices produce the factor above. Blocks are independently permuted by the literal construction, so the exact established number of good slots gives ∏ Λ_K'^g_b≤ (Λ_K'^varsigma')^n_sl. The same Fourier target follows. No change to the final exponent of the occupation result is shown, and the sumset of excursion lists is still not a single physical Collatz orbit.
