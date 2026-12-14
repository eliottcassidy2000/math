# The cheapest full-denominator singleton star is a parity-constrained median

For t sheets p₁<…<p_t, consider the [linear-cost singleton-shift family](https://github.com/eliottcassidy2000/math/blob/430969c05a05fa563281ffde059c002904f3073b/research/mixed_prime_linear_budget_full_denominator_singleton_shifts_20261214.md) with integer center C≥0: C B+Σ_i T_i B. Its exact normalized degree is S−C+F(C)/D, where S=Σ_i p_i, D=2^(t−1), and
```
G(z) = 1 + Σ_i ∏_{j<i}(1+z^p_j) = Σ_w h_w z^w,
F(C) = Σ_w h_w (C−w)_+.
```
To see this directly, a binary site with one-set J and parity-stripped weight W=C−Σ_J p has maximum prefix budget −W+2(W+max_{i∈J}p_i)_+ when J≠∅. It occurs on the largest active sheet. At J=∅ the same decomposition uses center cost C. The nonbinary sites have only absolute weight. Classifying J by its largest sheet gives the weighted hinge sum above.

The total weight is G(1)=2^t=2D. The same degree may therefore be written as a constant plus (1/(2D))Σ_w h_w|C−w|. This is a **weighted median**: ignoring the denominator the optimum center is any weighted median of the subset addresses. To attain the full reduced denominator, take the nearest feasible integer on each side of the median interval and compare (or take any feasible integer inside it). Feasibility is exactly **F(C) odd**. In particular none of the exponential-sized 3^t grids need be generated. For an exact numerical table, build the subset-sum histogram and scan its cumulative count; F(C+1)−F(C)=Σ_{w≤C}h_w. The scan is pseudopolynomial in the sum of the sheet primes. After the last address the price increases and the parity is constant, so no large centers are missed.

For the successive banks of the first t primes, these are the exact cheapest full-denominator stars, not claimed global optima:
```
t    C     degree 
2    1     11/2
3    4     45/4
4    1     133/8
5    4     419/16
6    9     1187/32
7   14     3273/64
8   21     8445/128
```
At seven sheets this improves the simple C=4 certificate 3505/64 to 3273/64 = 51+9/64. The [two-complementary-shift certificate](https://github.com/eliottcassidy2000/math/blob/291ef133cbdd8fff85cd1b738a169bb583805086/research/mixed_prime_all_bank_sharp_denominator_two_complementary_shifts_20261214.md) used 91519/64 at the same bank. The common pattern with [the Hall median certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/3922669af688df82ee8e49ac1bde8bf4e67abd67/abstract-concepts/hall-ternary-full-degree-small-integer-coefficients.md) is local optimization by weighted absolute deviations; here one must also retain a parity bit that the minimizing median alone cannot certify.

```js
const optimize = p=>{const t=p.length,S=p.reduce((a,b)=>a+b,0),h=Array(S+1).fill(0),d=h.slice();h[0]=1;d[0]=1;for(const k of p){for(let i=0;i<=S;i++)h[i]+=d[i];for(let i=S;i>=k;i--)d[i]+=d[i-k];}let best=Infinity,sol=[],F=0,M=0;const lim=2**(t-1);for(let c=0;c<=S+2;c++){if(F%2===1){const v=(S-c)*lim+F;if(v<best){best=v;sol=[];}if(v===best)sol.push(c);}M+=h[c]||0;F+=M;}return [t,sol,best,lim,best/lim];};
for(let n=2;n<=8;n++) console.log(optimize([2,3,5,7,11,13,17,19].slice(0,n)));
```
