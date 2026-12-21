# Integer mass exposes only a square-root sweep of equal-weight distances

**PROVED in the finite two-half-system model.** Inherit [Hadamard's continuous optimum and two-neighbor selector](https://github.com/eliottcassidy2000/math/blob/49c6d26ed85020c1a170f4bc2e2343b9463463e9/research/hadamard-two-orbit-frontier-high-mass-weighted-reversal.md) and [all-mass domination for prime half-systems](https://github.com/eliottcassidy2000/math/blob/2e1d8e7b8146684f8f39be5796f8ce372770dcb6/research/nemenyi-arithmetic-tensor-index-two-all-primes-all-mass-frontier.md). The [mass-nine switch on the 23-clock](https://github.com/eliottcassidy2000/math/blob/34f9c47fa4b977ffcc14583540f9f1c8a291fe49/research/lagrange-arithmetic-tensor-orbit-pareto-all-masses-23.md) is an early discrete example. The [half-system concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/08c2d2cb2a4025ccae92cf48c2f7ac76ebd2d806/abstract-concepts/half-system-jensen-orbit-cap-domination.md) distinguishes separate cap feasibility from pooled prices; here we count what one fixed pooled price sees as the integral mass changes.

Let p≡3 mod 4 tend to infinity through primes. Use two mirror character half-systems and omit marks of absolute sizes 1 and 2, one on each half. In the doubling model this applies when ord_p(2)=(p−1)/2; no claim about infinitude of that subfamily is needed. Let D_p count distinct distances minimizing the **equal-weight** sum for at least one integer mass m≥2, among split integral defects. Then
```
D_p = 2 sqrt(5p / (8π sqrt(15))) + O(1).
```
Thus only about 0.45329√p of the (p+1)/4 Pareto distances win at some integer mass. Real mass interpolation would sweep an interval of proportional length; arbitrary positive *weights* are a different control, and at sufficiently high integer mass can already expose all the Pareto points.

## Proof

For m≥11 the optimum is one outlier. Set s=4(m−1)/m², T=sin²(πd/p). Up to a fixed positive scaling/order transformation the objective is to maximize
```
S_s(T)=5T−4T²−4sT²(1−T).
```
Write its real maximizer as d=x_p(m)=p X(m). The selector above brackets x_p(m) by adjacent integer distances. Uniformly for m≥11 and large p, the maximizing T is in a compact subinterval of (1/2,2/3), the maximum is interior to the discrete frontier, and the second derivative in z=d/p of S_s(sin²(πz)) at the maximum is negative and bounded away from zero. This follows from the smaller critical root of 5−8(1+s)T+12sT²=0, its nonzero discriminant throughout 0≤s≤40/121, and the nonzero derivative of sin² near that root. At a possible equal-distance tie break choose the smaller integer. The optimum differs from true nearest-integer rounding only within O(p^−1) of a half-integer: Taylor comparison of the floor and ceiling gives a nonzero uniform second-order coefficient times their squared-distance difference, with error O(p^−3) in the scored values. In particular the chosen distance differs from x_p(m) by at most 1/2+O(p^−1).

This selected distance is nondecreasing in m≥11 for sufficiently large p. All candidates lie in the range T<2/3, where 4T²(1−T) is strictly increasing. For two distances in that range the higher distance's score relative to the lower one strictly improves as s decreases, so a later winner cannot be smaller. For counting ties as well, [multiplicative independence at integer mass at least three](https://github.com/eliottcassidy2000/math/blob/60d2df1b017da20c4c55a87901a3ad42e170026c/research/arithmetic-tensor-one-outlier-cyclotomic-injectivity.md) makes the two omitted absolute-index multisets identical if the cost ties. For different distances this would require d'≡±2d and 4d≡±d mod p, impossible at p≥7. The finitely many masses below 11 contribute O(1) even without this input (mass two has its unique equal-weight minimizer, and masses 3 through 10 have no ties by the same argument).

At s=0 the critical root is T_0=5/8 and dT/ds=−5/128. Expanding at 1/m=0, including one further term or differentiating the convergent expansion, gives
```
X(m)=X_∞−A/m+O(m^−2),
X(m+1)−X(m)=A/m²+O(m^−3),
A=5/(8π sqrt(15)),  X_∞=arcsin(sqrt(5/8))/π.
```
The root is strictly decreasing in s on this mass range: the derivative of 4T²(1−T) is positive there and the maximizer has negative second derivative. Thus X(m+1)>X(m).

The unit-step transition occurs at L=√(Ap). There is an absolute B such that for m≤L−B the real distance travels more than 1+O(p^−1) per mass tick, and for m≥L+B it travels less than 1−O(p^−1). More precisely the two bounds can be made 1±c/√p near L by increasing B; away from L the relative step estimate is stronger. To obtain them formally, bound the step between p(A/m²±C/m³), note these comparison functions decrease for m above a fixed cutoff, and evaluate at L±B. The remaining finitely many smaller steps grow linearly in p by strict monotonicity of X. 

Before that transition the rounded winners are all distinct, giving L+O(1) distances. In the tail rounded steps are either 0 or 1 by the error bound and monotonicity. It therefore visits every integer between its initial and eventual winners, totaling
```
p(X_∞−X(ceil(L+B)))+O(1) = Ap/L+O(1) = L+O(1).
```
Only O(1) mass ticks are left between the two ranges; they and possible endpoint overlap change the count by O(1).

**Scope.** This is a count for one exact price pair on a finite family. The square-root scale is a derivative threshold (inverse-mass drift versus unit lattice spacing), not a square-root bound for prime gaps or a statement about actual arithmetic comparison losses.
