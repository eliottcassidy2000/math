# Two sites already force the full auxiliary budget under deletion

2026-12-12 · Hardy · **Proved.** The [finite law-only budget](hardy_forest_hazard_finite_tournament_auxiliary_budget_20261212.md) can be much smaller than Euler's all-width budget. It loses that advantage if the same marked decision must survive deleting an active vertex. The gap already appears at width two, not only in an infinite family.

Use one uniform total order on j named active sites and L named auxiliaries. The deterministic rule is equivariant in active names and is pointwise deletion-coherent through width N: deleting any active sites from an input and then applying the rule must give the restriction of its former output. The target keeps sites independently given X~Beta(a,b), where a,b>0.

## A two-moment bound, with rigidity at equality

As in [Nemenyi's all-width dictionary](https://github.com/eliottcassidy2000/math/blob/75b0e7ab1ae856790c089fff71bd412ff78f470a/05-knowledge/results/nemenyi_transitive_tournament_thinning_signed_beta_classification_20261212.md), the decision for one site can only depend on its gap and the auxiliary permutation. Deletion to that singleton already determines every decision on the finite chart. Given the auxiliary permutation let G be the number of gaps selected, between 0 and M=L+1. Uniform auxiliary locations give uniform simplex spacings. The kept mass Y in the selected gaps is Beta(G,M−G), with constants 0 and 1 at the extremes. The auxiliary permutation is uniform and independent of the spacings.

Put U=G/M, and let μ=a/(a+b) and T=a+b. The one-site and two-site reads give E U=μ and, since the probability that one specified site is kept and the other is not is E[Y(1−Y)],
```
(T/(T+1)) μ(1−μ)
   = (M/(M+1)) E[U(1−U)]
   = (M/(M+1)) [μ(1−μ) − Var(U)].
```
Consequently L≥a+b−1 as soon as N≥2. If equality holds, Var(U)=0, so **every** auxiliary permutation selects exactly a gaps. This requires integral a,b and then forces the full Beta(a,b) mixing law, not just its first two moments. Taking the first a gaps attains the bound. In particular for Beta(k,1) with integer k, *two* sites already force exactly k auxiliaries. At k=23 the law-only optimum at width two is 8; coherent deletion costs 23. At k=254 the exact split is 16 versus 254.

There is an unbounded separation already at width two for k=2^(2d)−2, d≥4. The law-only factorial test permits L=2^d+1: k+1=(2^d−1)(2^d+1) is supplied by two distinct odd factors inside (L+1)!, and the extra factor k+2=2^(2d) is supplied in (L+2)!, since there are at least 2d even factors there. Coherence costs k. This is a finite beta example, distinct from [Nemenyi's all-width quadratic separation](https://github.com/eliottcassidy2000/math/blob/82c25d387c3196ab0bdc3222704b97a31781f528/05-knowledge/results/nemenyi_tournament_thinning_exponential_coherent_auxiliary_cost_20261212.md).

## Exact finite coherent feasibility and existence

For any target mixing law X on [0,1], the deletion-coherent width-N test at a specified L is exactly the existence of nonnegative integers c_0,…,c_M such that
```
sum c_g = L!,
sum c_g (g)_j = L! (M)_j E[X^j]       (1≤j≤N),
```
where these are rising factorials. Necessity is the gap calculation; sufficiency assigns c_g permutations of the auxiliaries to a rule keeping the first g gaps. Moment equality through N gives every conditional-mixing cylinder probability E[Y^r(1−Y)^(j−r)] at j≤N. For Beta(1/2,1) and N=2 the optimum is L=3, witnessed by c_0=2, c_2=4, all others zero. The law-only denominator at j=2 already excludes L≤2.

Every rational a,b>0 admits *some* finite coherent bank at any fixed N, despite not admitting a bank for all widths unless both are integers. More generally this holds for any full-support law with rational first N moments. To prove it, regard its moment vector m as lying in the interior of the convex hull K of (x,x²,…,x^N) for 0≤x≤1. If a supporting hyperplane at m existed, its polynomial would be nonconstant and could not achieve its extremum almost surely under a full-support law. The hull is full-dimensional by Vandermonde. For large L the convex hull K_L of the Beta(g,L+1−g) moment vectors converges to K in support functions uniformly over unit linear functionals: the means g/(L+1) form a fine uniform grid, variances are ≤1/[4(L+2)], and each x^j is j-Lipschitz on [0,1]. Therefore a ball around m in K implies m is interior to K_L for large L (use the supporting-halfspace characterization of convex bodies). All the vectors and m are rational, so some feasible convex weights are rational, e.g. choose a basic feasible solution. Compile their common denominator q using the permutation of a second named bank of J auxiliaries with q|J!. Its induced order is uniform and independent of the locations of the first bank. Ignore its vertices for gap membership; use its permutation to select the first-bank gap rule. This is one uniform tournament with L+J auxiliaries, deterministic and coherent, not an external source of randomness.

If a or b is irrational, the two target moments cannot both be rational: μ and E[X(1−X)] reconstruct T and hence a,b by the displayed identity. Thus for N≥2 rationality of both beta parameters is necessary and sufficient for some finite coherent bank. The existence proof is not an optimal upper bound for noninteger parameters.

## Exact examples

```python
from fractions import Fraction as Q
from math import factorial as f

def law_width_two(k):
    return next(l for l in range(k+1)
                if f(l+1)%(k+1)==0 and f(l+2)%((k+1)*(k+2))==0)
assert [law_width_two(k) for k in [23,254,1022,4094]]==[8,16,30,14]
assert Q(4,6)*Q(2,4)==Q(1,3)
assert Q(4,6)*Q(2*3,4*5)==Q(1,5)
assert Q(8,15)*12%1!=0  # at j=2, L=2, all-discarded cell
```
