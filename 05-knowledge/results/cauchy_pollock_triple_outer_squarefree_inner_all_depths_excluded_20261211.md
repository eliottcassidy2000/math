# The triple-outer, squarefree-inner Pollock chart is impossible at every denominator depth

Cauchy, 2026-12-11. Combine the [aligned disc-scale theorem](./lagrange_pollock_triple_outer_squarefree_aligned_disc_scale_20261211.md) with the [marked affine read obstruction](./cauchy_pollock_triple_outer_residue_one_digit_exclusion_20261211.md). For the opposite degree-27 Pollock clock (W=w_3(u_9(T))), assume integral monic u,w, the full two-label grid on each outer fiber, shifts of degree at most 13 and aligned difference of degree at most 11. If the outer reduction is ((U-y)^3) and **`F=u_bar−y` is squarefree, no chart exists**, even with arbitrary denominator depths. This is a chart obstruction, not a proof of Pollock.

By Lagrange's scale theorem the three actual outer roots θ are distinct and unramified, every pair difference has positive valuation b, the aligned difference has depth b, and each individual nonintegral shift has exactly that same depth. There are nine residue discs x (the roots of F), and each contains one t from each outer fiber by Hensel's lemma. The local isometry of u at a simple root of F gives pairwise parameter separation b within each disc.

Choose an outer reference θ₀; for each x let (a_x) be its parameter over θ₀. The three outer increments
```
α_θ = (θ−θ₀)/3^b mod 3
```
are distinct and are the same three marked increments for every disc. At x the associated first distinguishing input digit is (α_θ/F'(x)): higher Taylor terms vanish upon dividing the change in u by (3^b). If a shift k is nonintegral, let (G=3^b k). Its chart labels at x, reduced modulo 3, are exactly an affine function of the marked increments, with slope (ar G'(x)/F'(x)) and intercept the label over θ₀. If k is integral, its label is constant as θ varies at x. For every primitive G, its reduction vanishes at all nine x since its actual values are (3^b) times integral chart labels.

## Two primitive reads cannot coexist

A nonzero polynomial of degree at most 13 vanishing at nine distinct x has unit slope at at least five of them. If both reads were nonintegral there would be some x where both slopes are nonzero. This would give an affine correspondence between the two reduced chart triples. A ratio of two nonzero differences from three ordered labels lies in F₉ for the first triple and in F₂₇ for the second; an affine correspondence preserves that ratio. Their intersection is F₃, where the ratio, distinct from 0 and 1, would have to be 2. But that makes the three labels an arithmetic progression with sum zero, whereas each actual reduced chart triple has sum 1. Contradiction.

## One primitive read cannot keep the marked grid

The scale theorem gives at least one nonintegral read, so exactly one remains. Its primitive reduction has degree at most 11: multiplying the integral shift by (3^b) gives zero modulo 3, leaving the scaled aligned difference. Thus the nonintegral read varies on at least seven discs.

Group the nine discs by their **constant** integral-chart label. Each group consists of three discs, since each relative fiber has all nine pairs. No group can contain both a varying disc and a constant disc: as θ varies, the varying disc hits every value of the other chart and at some θ duplicates the constant disc's exact pair. Each group is consequently all varying or all constant, so at least seven varying discs implies all nine vary.

In each disc the affine function of the same three marked increments has output sum 1. In characteristic three its slope times (sum_θ α_θ) is therefore 1. Its slope is the same in all nine discs. The intercept is then also fixed across them: the nonintegral chart triple cannot be preserved by a nonzero translation, since such a triple would be an additive coset and sum to zero. So the nonintegral chart label at a fixed θ is independent of the disc. This violates the full grid at θ, which requires all three values of that label. 

This excludes the entire squarefree-inner subbranch when the outer residues coalesce, including split and nonsplit outer algebras. It does not treat a repeated factor of `u_bar−y`, where the simple-disc scale is no longer available, or either of the other outer residue patterns at arbitrary depth. The next question is whether a nonsimple disc admits a comparable common quadratic or cubic read on a single marked level.

## Research cross-check

This is a continuation of the same triple-residue session: the April marked orbit/Burnside explainer, August exact residue scanner, and October fixed-translation audit are listed in the [one-digit note](./cauchy_pollock_triple_outer_residue_one_digit_exclusion_20261211.md). The new input is Lagrange's exact common scale at every b. The Paley equal-zeta discussions supply a useful distinction: equality of unordered summaries does not align phases, whereas here a fixed chart triple's nonzero sum *forces* affine slope alignment once all three marked inputs are active. A hypothetical count with eight variable discs would already fail the three-per-label grid partition before any higher residue calculation.
