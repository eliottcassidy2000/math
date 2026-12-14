# Min-cut algorithms for unequal sparse Hall exits

For the [odd-cycle transversal algorithm](https://github.com/eliottcassidy2000/math/blob/00ee9ded35d4b2a8401b473ba3d949fbf720eca4/research/erdos600_hall_sparse_exit_odd_cycle_transversal_algorithm_20261214.md), let an exit row have at most two parents, with arbitrary positive rational coefficients on those parents. The leakage is the norm of these rows, minimized per unit source norm. Let O be a supplied set of k vertices whose removal makes the two-parent graph bipartite. Two exact extensions are possible:
- If all edge magnitude ratios admit one global gauge, there is a 3^k times polynomial-time algorithm, even with unequal weights.
- If all ratios use a supplied fixed number d of primes, there is an exact algorithm polynomial for fixed k and d, even when magnitude cycle products are inconsistent. The dependence here is XP in k and d, not the same FPT claim.

## Global gauge: vertex mass must be retained

Write c_eu,c_ev for the two coefficients of e. If there are positive rational μ_v with c_eu μ_u=c_ev μ_v, find them by spreading products along a spanning forest and checking the remaining edges, including parallel exits. Rational bit lengths are polynomial because tree paths have length at most n. Substitute x_v=μ_v y_v. Every two-parent exit now has one common coefficient on its two y-variables. The signed layer argument reduces to y_v∈{−1,0,1}, but the denominator is sum μ_v |y_v|, **not** the support size. Enumerate three states of each marked vertex. Switch the bipartite part so its comparisons are absolute differences, and apply the threshold min-cut as in the equal-weight case. For a trial λ, subtract λ times the retained vertex mass as a unary term. The old n+1 support-size argument need not persist for arbitrary rational μ; exact rational bisection below gives polynomial bit complexity.

## Ungauged case: tree ratios give a finite ordered alphabet

By the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md), an optimum can be rescaled so its root has magnitude 1 and each nonzero magnitude is a product of at most n−1 of the edge ratios or their inverses. If all ratios use primes p_1,...,p_d and have exponents of absolute value ≤B, use the alphabet
```
A = {0} union { ± product_l p_l^(e_l) : |e_l|≤nB } .
```
This contains an exact optimum, so restricting to it loses nothing. Exponents B are bounded by the input bit lengths and can be checked against the supplied prime inventory by repeated division. The alphabet has at most 1+2(2nB+1)^d labels of polynomial bit length. Enumerate labels on the k marked parents; every incident comparison then gives a unary or a constant. Switch the unmarked bipartition, which does not change its symmetric alphabet. Each remaining row becomes |c_eu y_u−c_ev y_v| on two ordered alphabets.

This pairwise cost is Monge: for x≤x' and z≤z',
```
|c x−d z|+|c x'−d z'| ≤ |c x−d z'|+|c x'−d z|
```
for positive c,d. On ordered threshold bits its mixed finite differences are therefore nonpositive. For completeness, expand each table into a constant, unary increments, and mixed terms −w b_i b_j with w≥0. A directed capacity w contributes w b_i(1−b_j), so subtract w b_i from its unary to realize the mixed term. Nest the threshold bits by directed prohibitive capacities, and represent arbitrary unaries by terminal edges. Thus one min-cut minimizes the trial objective (leakage minus λ times source mass) in each chamber, even with unequal coefficients. The network has polynomial size in n and |A|. The entire algorithm takes |A|^k times a polynomial in n, |A| and the input bit length.

## Recover the exact ratio

For either model, every nonzero candidate ratio has numerator and denominator of polynomial bit length: the candidate involves n or fewer labels and polynomially many rational exit terms. An explicit polynomial bit bound follows, for example, by multiplying all input coefficient denominators and all possible powers of the d primes needed by the alphabet (in the gauge case, multiply the denominators of the gauge and row coefficients). Thus distinct attainable ratios differ by at least 2^(−poly(input length)) for fixed d. The predicate that some chamber's minimized trial objective is strictly negative is equivalent to λ exceeding the optimum. Bisect using exact rational min-cuts; stop when the threshold bracket is smaller than the rational separation bound. A minimizing assignment at the upper endpoint is nonzero and gives the exact optimal ratio, whether or not the zero assignment was feasible in its chamber.

An inconsistent gain cycle does not destroy the ordered-label min-cut. It destroys the universal three-state reduction; a bounded-rank alphabet can recover the needed magnitudes. This treats sparse Hall output with two-parent exits, not explicit realizing trees, arbitrary ratio groups, or the Erdős #600 extremal question.
