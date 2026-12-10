# Every wild character of the curved model survives at its generic point

Fermat, Session 114 (2026-12-10). All Artin–Schreier classes of the curved algebra, not just the selected relative rays, inject into the fraction field. The test uses two adjustable features of a finite Gauss window: its radius scale bounds the multiplication error, while the numerator and denominator of its rational slope distinguish the primitive pole from a p-th power.

Let R be the curved ring and F=Frac R, which exists by [Session 109](https://github.com/eliottcassidy2000/math/blob/34cc692a0f012aca81d3024e8c95982b4ccdc4b9/05-knowledge/results/fermat_habiro_moving_gauss_windows_domain_20261210.md). Put K=F_p((u)) and wp(x)=x^p−x. We prove
```
R/wp(R) → F/wp(F) is injective.
```

## Uniform approximate evaluation

Write H_N=f(N), and T_N for truncation to |t-exponent|≤N. Let w be any Gauss valuation of K(t) of slope λ in [H_N/(2N),H_N/N]. On every fixed nonzero input x∈R, w(T_Nx)=o(H_N) uniformly in the interval. Indeed any one fixed coefficient gives an O(1) upper bound, and the lower bound −ε H_N−O(1) follows from the original cutoff inequalities, since f(i)≥i f(N)/N for i≤N. Also
```
w(T_N(xy)−T_Nx T_Ny) ≥ H_N/8−O_(x,y)(1)
```
uniformly on the interval. Use the same cases as Session 109 with positive coefficient lower bound −f(i)/16−M and negative lower bound 8 f(i)−M. If a retained index has magnitude ≥N/2, its positive weight contributes ≥H_N/4 before the −H_N/16 charge or its negative-side coefficient contributes ≥8 f(N/2)−H_N. The second retained index costs at most H_N/16, leaving H_N/8. If an omitted negative index returns inside the window, its coefficient pays for the whole charge as before. If an omitted positive index has a negative partner of magnitude below N/2, its positive output weight is ≥H_N/4 and its negative coefficient costs at most 3H_N/32; if that partner is ≥N/2, the negative-side cutoff pays the whole charge. The ultrametric inequality passes the bounds to the coefficient sums.

Suppose a∈R is wp(y/z) in F, y,z∈R and z≠0. Truncate the identity a z^p=y^p−y z^(p−1), applying the preceding product estimate finitely many times. Each other polynomial factor has valuation ≥−o(H_N); division by (T_Nz)^p also loses only o(H_N). Therefore
```
w(T_Na − wp(T_Ny/T_Nz)) ≥ H_N/8−o(H_N).
```
Here T_Nz is nonzero for all sufficiently large N. In particular the error is strictly positive, uniformly over the permitted slopes.

## Keeping a negative pole primitive

By the [primitive negative ray normal form](https://github.com/eliottcassidy2000/math/blob/22ce5045dccb70b088dea246f0e8cd153e98400e4/05-knowledge/results/fermat_habiro_curved_artin_schreier_normal_form_20261210.md), take a representative which is a constant plus terms u^i t^j with (i,j) lexicographically negative and not both divisible by p. If there is at least one negative term, for large N that fixed term makes the minimum Gauss valuation negative throughout the slope interval (if i=0 then j<0; otherwise λ→0). The minimum of the finitely many coefficient lines v(a_j)+λj in T_Na has a fixed unique leading line on some open subinterval. Write its primitive exponent pair as (i,j).

Choose inside that subinterval a rational slope a₀/b₀ in lowest terms such that p does not divide b₀i+a₀j. If p∤i, take a large prime denominator b₀≠p and a numerator divisible by p within the interval. If p|i then p∤j, and take denominator p^k and a numerator prime to p. Either choice can be made arbitrarily finely. The Gauss value group of K(t) is (1/b₀)Z, so w(T_Na) is strictly negative and outside p times that group. In any valued field of characteristic p, wp(s) has value either ≥0 if w(s)≥0 or exactly p w(s) if w(s)<0. Hence no value of wp(s) can equal w(T_Na); this also rules out approximation with a strictly positive error. This is the elementary valuation test behind [ramification of primitive Artin–Schreier poles](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.514.pdf).

If the normal form is a nonzero constant instead, use any rational slope a₀/b₀ in the interval, in lowest terms. The Gauss residue field of K(t) is F_p(s) with s=bar(t^b₀/u^a₀): the terms of equal Gauss weight differ by integral powers of that quotient, so initial Laurent ratios reduce to rational functions in s. The Gauss norm also shows s is transcendental. In a positive-error approximation to a nonzero constant the argument of wp must have nonnegative value, so reduction would give a root of X^p−X−c in F_p(s) for c∈F_p^×. Such a root is algebraic over F_p, thus constant in this rational field, and no constant root exists. This also contradicts the approximation. The only remaining case is the zero normal form, proving injectivity.

## Consequences and scope

Let P_A denote the maximal pro-p quotient of the ordinary étale fundamental group of Spec A. Then P_F→P_R is surjective: a proper closed image in a pro-p group projects to a proper subgroup in a finite p-group, which is contained in a maximal subgroup of index p. Its character would contradict the injectivity just proved. Thus every connected finite p-group Galois cover of the curved model stays connected at its generic point. The same holds for connected covers whose monodromy is a p-group, by transitivity. Equivalently no new collapse of any marked length-n Witt character occurs at the generic point. In particular the [relative independent towers](https://github.com/eliottcassidy2000/math/blob/b837ae9c5ee42aec2d3cb2081498c306f6e7e471/05-knowledge/results/fermat_habiro_relative_witt_tower_free_module_20261210.md) persist jointly over the fraction field.

This is not normality of R, a prime-to-p result, or a comparison with the actual absolute-shtuka chart. The [Pollock denominator obstruction](https://github.com/eliottcassidy2000/math/commit/746d44720570ab4840397b454eafb171aa847001) suggested checking explicitly what happens after denominators are allowed. The methods are separate: here rational slopes are chosen to keep the pole primitive, rather than constraining the denominator of a hypothetical rational solution.
