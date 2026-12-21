# Homocyclic randomized minimax: rank two mixes, high rank can concentrate on one order

Start with the [prime-power renewal law](gauss-arithmetic-tensor-prime-power-randomized-minimax-renewal.md), independently [obtained by Riemann](https://github.com/eliottcassidy2000/math/blob/2091d1d8010b3aee3aba0119a566dfd4158fef9a/research/riemann-arithmetic-tensor-prime-power-randomized-renewal.md). Let the clock be G=(C_(p^k))^d for odd prime p, rank d≥2, mass m≥3 and t=m−1. Average a one-outlier strategy over automorphisms, which act transitively on vectors of each order; this does not increase its worst expected budget. Write L=log(1+t^−1) and f(x)=log(1+x). The new order-r kernel is exactly

    H_r = L + [p^(1−d) f(t^(−p^(r−1))) − f(t^(−p^r))] /
                  [p^r(1−p^(−d))],     r≥1.

As before the cost matrix in frequency and separation orders i,j is symmetric, with entry zero if i+j≤k and H_(i+j−k) otherwise. For arbitrary fixed mass the outcomes are:
- **Rank two:** H_r decreases strictly. The optimal symmetrized strategy mixes every separation order, given by the same positive renewal law with c_r replaced by H_r.
- **High-rank regime:** if p^(1−d) ≤ f(t^−p)/f(t^−1), the minimum H_r is H_1, strictly smaller than each later H_r. A pure order-p strategy is exactly optimal for every k. The dual certificate is the top-order frequency class. This differs qualitatively from the cyclic all-order mixture.

Under the scalar one-outlier theorem, finite minimax also gives the displayed values for unrestricted randomized splits. The statements about the strategy's orders concern its symmetrized one-outlier form. No assertion is made about all intermediate ranks outside the stated condition.

## Exact projection kernel

At effective order r=i+j−k>0, the evaluated coordinate of a uniform primitive d-vector modulo p^r has unit probability alpha=(1−1/p)/(1−p^−d). For valuation h with 1≤h<r it has probability alpha(1−p^(1−d))p^−h: once this coordinate is divisible by p, at least one of the other d−1 coordinates must be a unit. The remaining evaluations are trivial and cost zero. Conditional on the valuation, the evaluation is a uniform primitive root of order p^(r−h). Hence, writing beta=alpha(1−p^(1−d)), the cost is alpha c_r + beta sum_(h=1..r−1) p^−h c_(r−h). Substitution of

    p^(j−1)(c_j−L) = [f(t^(−p^(j−1))) − f(t^(−p^j))]/(p−1)

telescopes to the claimed H_r.

## Signs and the two regimes

For rank two the varying part is proportional to p^−r F(x_r), where x_r=t^(−p^(r−1)) and F(x)=f(x)/p−f(x^p). For r≥2, x_r≤1/8, and F is positive and strictly increasing there: F'(x)>0 follows from p² x^(p−1)(1+x)<1, since at p=3 and x=1/8 it already holds and p²/8^(p−1) decreases for p≥3. Thus H_r decreases strictly for r≥2. The first step is also strict: for 0<x≤1/2,

    f(x) > (p+1/p) f(x^p),

which implies F(x)>F(x^p)/p. For p≥5 use f(x)≥(4/5)x and f(x^p)≤2^(1−p)x. At p=3 use f(x^3)/x≤x²−x^5/2+x^8/3; that polynomial increases up to x=1/2, where its value is strictly below 6/25. This again gives (p+1/p)f(x^p)<(4/5)x. The positive renewal and its dual therefore apply verbatim.

For the high-rank condition, put a=p^(1−d), and x_r as above. The ratio R(x)=f(x^p)/f(x) strictly increases on (0,1). In fact its log derivative with respect to log x is p g(x^p)−g(x)>0, where g(x)=x/[(1+x)f(x)] is decreasing. On the interval R(x)≥a, the positive expression f(x^p)−a f(x)=f(x)(R(x)−a) strictly increases with x. Since x_r decreases, if H_r falls below L its negative deviation strictly decreases in magnitude at each step; once H_r reaches L it cannot return below it. Under the stated condition H_1≤L and all H_r with r>1 therefore exceed H_1. Pure order p has worst cost H_1; the top-order frequency row gives a matching lower bound. These are expected formal arithmetic tensor budgets, not an identification of any deterministic prime-gap tape.
