# The eventual positive trace algorithm is effective and has at most n log₂ n branches

December 10, 2026. The [nested unit-freeze theorem](harmonic_trace_grid_eventual_exact_nested_determinant_and_eight_charts_20261210.md) gives eventual exact determinants on any fixed integer grid scaled by s. Here are a uniform explicit threshold and the size of the candidate list. In particular the eventual result is a finite effective algorithm, not a search over polynomials with unbounded integral coefficients.

Let n≥2 and let W≥1 be the width of the integer grid before scaling. Set
    C=(2^n W^n)^n,
    B=4 n W^(n−1),
    γ=1/(2 n B^n).
A sufficient (deliberately crude) exactness range is
    s > 4·3^n C γ^(−n)+1 .
Past this bound the winning determinant polynomial is fixed. The candidate list has at most n log₂ n elements; on n=2^r it has exactly r·2^r freeze sequences, before removing duplicate determinant polynomials.

## Effective forcing of a frozen group

For any of the residual subsets, the evaluation of an interpolant at a grid node is bounded by n W^(n−1) times its largest marked absolute value. The Lagrange denominators in unscaled integer coordinates have each nonzero absolute factor at least one, and every numerator factor is at most W. Group successive magnitudes if their ratio is at most B. Within a group any two magnitudes then differ by at most a factor B^n, and subtraction of the previous groups' interpolant on the current group changes each value by at most one quarter of its magnitude.

For a current group with k earlier marks and c residual sign changes, monic division gives a quotient with degree at least c on the current nodes. Its nonzero leading coefficient is an integer. A divided difference on a subset of degree+1 nodes has absolute size at most n times the largest quotient reading divided by s^degree; this uses again the unit lower bound on unscaled denominator factors. So at least one original group reading is ≥s^(k+c)/(2n), and comparability gives the bound γs^(k+c) at every group member. This is the explicit version of the [size-group argument](harmonic_equispaced_trace_positive_determinant_sharp_exponent_all_sizes_20261210.md).

Along any admissible nested construction each original coordinate is a sum of at most n terms, and each term is a signed product of unscaled differences from distinct earlier frozen nodes times a power of s. Its coefficient absolute sum is at most n W^(n−1), hence every determinant polynomial has coefficient absolute sum ≤C. The parity-only witness has exponent E on every subset, so its product at s≥1 is ≤Cs^E. The inherited affine weights in any residual minimization change the *normalized* product by at most a factor 3^n in the comparison of maximally and minimally perturbed products: at each peel the relative offset is bounded by (1+previous offset)/s, hence by 1/(s−1)≤1/2 for s≥3.

Therefore at any residual optimum the product of the nonzero signed magnitudes is at most 3^n C s^E. A size grouping that pays one extra exponent already forces γ^n s^(E+1), impossible past the stated threshold. Among groups attaining the exponent, the remaining groups together pay the full exponent E, so the first group's absolute product is bounded by 3^n C γ^(−n). Each of its integer values is bounded by this same quantity, and all agree modulo s; the stated threshold forces exact agreement. The constant-edit argument then forces the signed unit. These estimates apply to all residual subsets with the original n,W bounds, so the whole recursion is effective.

Finally two integer determinant polynomials of coefficient absolute sum ≤C either coincide or have difference with nonzero integral leading coefficient and remaining coefficient absolute sum ≤2C. For s>2C the leading term determines the comparison. Thus no additional root search is needed beyond the same large threshold.

## Candidate count

Unless n is a power of two, the first step sends an odd n to floor(n/2) by one choice, and an even n to n/2 by two choices. At n=2^r≥4 there are two parity choices with residual n/2, and n singleton choices whose residual n−1 has exactly one continuation: its counts are successively 2^r−1, 2^(r−1)−1, …,1, all odd. Thus T(2^r)=2T(2^(r−1))+2^r with T(2)=2 (avoid counting the same singleton twice), giving r 2^r. Induction through the other cases gives T(n)≤n log₂ n for n≥2. Hence the coefficient comparisons and interpolation recursion take only polynomially many candidates in the number of charts, even though the positivity problem originally ranges over infinitely many integral twists.

A diagnostic computation at powers 4,8,16,32,64,128 selects a central singleton first; the leading-cost ratio to parity-first decreases from 2/3 at four to approximately 4.28·10^(−7) at 128. The central-singleton pattern beyond these finite checks is not part of the theorem.
