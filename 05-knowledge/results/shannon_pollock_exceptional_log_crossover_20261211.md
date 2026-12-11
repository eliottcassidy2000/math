# The exceptional Pollock field census has a two-rail logarithm crossover

Let N(H,Y) count primitive positive ordered ratios at J=1/9 of height at most H and squarefree field radicand at most Y. Let C=0.089771… be [the common tail constant](https://github.com/eliottcassidy2000/math/commit/0a0978cfd0944f8b3e77c7ca54cbfe672a78a7af). For every fixed ε>0, along growing Y≤H^(2/3−ε),
```
 N(H,Y) ∼ C H^(1/3) √Y · min{ log Y, log(H^(2/3)/Y) }.
```
In particular for Y=H^α, 0<α<2/3, the prefactor of log H is min(α,2/3−α). The crossover is α=1/3. This recovers the earlier [small-field uniform law](shannon_pollock_exceptional_joint_shrinking_window_20261211.md) at the low end and gives the *other* logarithm above the crossover. It is a statement about ratios, not all represented tetrahedral sums.

## 1. Retain the factor allocation

Use T=H^(1/6) and the exact conic chart of the uniform law, n=d u, d odd, D=dd', W/d=d u²+d'm². Thus the two positive parameter limits force d,d'≪T². For a fixed squarefree D, the contribution to the main area from each odd allocation d|D is identical: for each odd p|D, allocating it to d costs density 1/(p+1) and gains area multiplier p, and allocating it to d' costs density p/(p+1) without the multiplier. These are equal. The dyadic area multiplier β_D is independent of d, since d is odd and multiplication by d permutes the dyadic residue classes. By [Weil's fixed-field calculation](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86), the allocation coefficient is
```
 c_(D,d) = (3J₁/π²) β_D /√D · ∏_(p odd |D) p/(p+1),
 J₁ = integral from 0 to √(7/3) of M(s)^(−1/3)/√(4−s²) ds.
```

Put Z=T²/(log T)^8 for sufficiently large T. If Y≤Z use the small-field uniform theorem; min selects log Y. For Y≥Z, temporarily keep only d,d'≤Z. The number of discarded **actual points** is O(T²√Y log log T): for a fixed pair d,d' the elementary rectangle bound for positive integers is O(T²/√(dd')), and summing over Z<d≪T² or Z<d'≪T² costs only the harmonic width O(log log T). No coprimality error is needed for that upper bound.

On the retained allocations, the lattice errors in the uniform theorem have sum
```
 ≪ T log T Σ_(d≤Z) τ(d)/√d · min(Z,Y/d)
 ≪ T log T √(YZ) log(2Y/Z)
 = O(T²√Y/(log T)^2)
```
for Y≤T^4. The first inequality uses Σ_(d'≤A)σ_(−1)(d')≪A and symmetry; for the next split at d=Y/Z and use the usual divisor partial sum, or its partial-summation bound on the tail. This leaves a weighted squarefree hyperbola, with both factor coordinates capped.

## 2. Evaluate the truncated Euler product without losing either edge

First D odd. The weight on (d,d') is zero unless both are squarefree and coprime; then it is ∏ p/(p+1) over their prime factors. On odd pairs it is a two-variable convolution of the constant function 1 with g, where at each odd prime the local factor for g in indeterminates u,v is
```
  (1−u)(1−v)(1 + (p/(p+1))(u+v)).
```
Its linear coefficients are O(1/p), and all other nonconstant monomials have total degree at least two. Hence Σ |g(a,b)|/(ab)^σ converges for any σ>1/2, including the log-moment at σ=1. The twist by a nonprincipal character mod 8 on D contributes O(Y^(1/4)): after convolution, split the underlying odd-pair hyperbola into the parts where one coordinate is ≤√(Y/(ab)), subtract their intersection, and use bounded partial sums of the character on the other coordinate after weighting by n^−1/2. After summing the smaller coordinate trivially the cost before convolution is O((Y/(ab))^(1/4)); convergence at σ=3/4 handles the rest. Thus β_D is replaced in the odd main coefficient by its average over the four odd classes.

For the untwisted underlying sum, two successive integral comparisons for n^−1/2 give the odd-lattice density 1/4 with error O(√(Y/(ab))), independently of the rectangle sides. In unscaled coordinates x,y the new lower bounds are a,b, the upper bounds are Z,Z, and xy≤Y. For fixed product t=xy, d(log x) has length L_{a,b}(t) on the admissible interval. Replacing a,b by 1 changes this length by at most log a+log b. The ideal length L(t) for lower bounds 1,1 is log t on t≤Z, log(Z²/t) on Z≤t≤Z², and zero beyond. Then
```
 ∫_1^Y L(t) dt/√t = 2√Y L(Y) + O(√Y)
```
for Y≤Z² since L is 1-Lipschitz in log t. For Z²≤Y≤T^4 the integral is O(√Y), and the final replacement below costs only O(√Y log log T). The scaling contributes 1/(ab) to the Euler coefficient, and its log-moment absorbs the moving lower bounds. The resulting odd constant from the convolution is
```
 (1/4)∏_(p odd)(1−1/p)² (1+2/(p+1)) = κ.
```
This is precisely the same κ as in the comparison of iterated limits. For even D write d'=2e; this replaces Y by Y/2 and the second cap by Z/2. The logarithmic width changes by O(1); the product of the two square-root prefactors contributes 1/2. Together with β_even and the average odd β_D, the total constant is C=(2κJ₁/π²)(6+4^(1/3)), as in the known low-end law.

Replacing Z by T² in the log width changes it by O(log log T), and yields min(log Y, log(T^4/Y)). Thus for Z≤Y≤T^4 the additive error is O(T²√Y log log(3T)); in the stated range the width is ≫_ε log T, and this error is negligible. The same derivation with an angular interval multiplies the main coefficient by the earlier fixed-field angular law. No sharp relative asymptotic is claimed in the last logarithmic band next to Y=H^(2/3).
