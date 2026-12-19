# A subpower moving bank still misses almost every forbidden Pollock shell

On the original defect 24a−48 shell in the 1:3 chart, suppose a≤X and the repaired center b is allowed to use *any* primes up to
```
y = exp(c log X · log log log X / log log X)
```
for a fixed 0<c<1/2. For either solid separately the number of candidate pairs (a,b) (hence starts) is at most
```
X (log X)^(2−1/c+o(1)).
```
In particular c=1/3 gives X/(log X)^(1−o(1)), with a bank extending far beyond any fixed power of log X. This is a necessary divisor count, not an estimate for all Pollock representations. It strengthens the scale of the [polylogarithmically growing bank](https://github.com/eliottcassidy2000/math/blob/3e524e3543e390009e94606a7d6873c4b3d1854a/research/riemann-pollock-polylogarithmic-growing-center-bank.md) and starts from [Littlewood's fixed-bank root count](https://github.com/eliottcassidy2000/math/blob/916763d1291601a7b76702cf367aaecfa8d9d65f/research/littlewood-pollock-fixed-center-bank-polylogarithmic.md).

## Weighted count; the root exponent is two, not three

By the height comparison a<b<2a, and b divides H(a), where H is one of 4a(28a²−18a+35), 8a(56a²−36a+73). Let ρ(b) be the number of roots of H mod b. The interval (b/2,b) has length below b, so each root contributes at most one a for that b. Away from finitely many bad primes, H has one independent linear root and a squarefree quadratic, giving ρ(p^k)=2+χ(p) for every k≥1. Here χ is the nonprincipal fixed quadratic character of discriminant square class −899 or −941 respectively. The bad primes have uniformly bounded ρ(p^k) by the source's squarefree polynomial lemma. In the weighted Euler product their contribution is bounded as long as σ≥3/4.

For good primes their Euler factor at σ=1−δ is 1+(2+χ(p))/(p^σ−1). The logarithm of the product up to y is at most
```
2 log log y + O(1) + O(δ exp(δ log y) log y).
```
Indeed use log(1+x)≤x, expand 1/(p^σ−1)=p^−σ+O(p^−2σ), and bound the change from σ=1 by the mean value theorem. The prime sums used are ∑_(p≤y)1/p=log log y+O(1) and ∑_(p≤y)log p/p=O(log y), the [classical Mertens estimates with proof](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/). The character sum ∑_(p≤y)χ(p)/p=O(1) follows from Dirichlet L(1,χ)≠0: the absolutely convergent Euler product gives O(1) for its prime first-order sum at 1+1/log y. Changing back to exponent 1 on p≤y costs O(1) by the weighted Mertens bound. The tail p>y is O(1) by grouping y^j<p≤y^(j+1), whose reciprocal-prime mass is O(1/j) by the first Mertens estimate and is suppressed by e^(−j).

Write L=log log X, W=log L, and take δ=(W−2 log W)/log y. Thus δ log X=(1/c+o(1))L and δ exp(δ log y) log y=O(L/W)=o(L). Rankin's inequality bounds the sum of ρ(b) over smooth b≤2X by (2X)^σ times this Euler product. The logarithm of the multiplier after factoring out X is at most (2−1/c+o(1))L. This gives the displayed bound.

The estimate holds uniformly when restricting a to any arithmetic progression: if the modulus is at most (log X)^θ with fixed θ<1/c−2, the bound is still o(X/modulus). Thus even growing compatible split-depth progressions in that range fail to supply a smooth-center repair for almost all of their starts. No claim is made for unrestricted center choices or for the borderline c=1/2.
