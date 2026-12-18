# Averaging the cap-42 spacing separates local admissibility from order bias

Let A,B be the ordinary offsets (twice the half-offsets) of the [cap-42 tied pair](https://github.com/eliottcassidy2000/math/blob/362105a269db34543ef09fa926ed7cabf8332416/research/ramanujan-gilbreath-cap42-shortest-spacing-two-order-singular-weights.md). On all integer spacings h∈[H,2H), the two orientations have **equal mean singular series** in the limit, each S(A)S(B), despite the factor 6.3535 between their first admissible spacings. The exact densities of the two-orientation regimes are:

| Regime at the same spacing | Density |
|---|---:|
| Both orders admissible | 1/210 |
| Only A first | 2/210 |
| Only B first | 2/210 |
| Neither | 205/210 |

One third of each orientation's mean singular weight lies on the common admissible class, and two thirds on its two exclusive classes. Even in the common class, the two weights are not equal: their limiting root-mean-square difference is **0.3353 times their common conditional mean**. This is a singular-series statement averaged over spacings, not an average of prime indicators or a new prime realization.

## Local formula and the exact three way split

Let A_p,B_p be the distinct occupied classes. Write a=|A_p|, b=|B_p|, c_p(h)=|A_p∩(h+B_p)|, and s=p−a−b. For A first, the number of open classes is f_p(h)=s+c_p(h); for B first it is f_p(−h). Their means over h mod p both equal (p−a)(p−b)/p: each ordered pair of occupied classes contributes one hit to the overlap sum. Dividing each local factor by its mean gives the normalized factors X_p(h)=p f_p(h)/[(p−a)(p−b)]. Thus the normalized forward global weight is F(h)=∏ X_p(h), and the reverse is G(h)=∏ X_p(−h). The omitted normalizing factor is S(A)S(B).

For p=2,3,5 each orientation requires h≡0 (mod p). At 7 the forward survivors are 0,1,3 and the reverse survivors are 0,4,6. In every surviving small-prime class there is exactly one open class for x. The 11 and 13 factors are positive for all h, and primes above 16 cannot block a 16-tuple. This proves the densities exactly, with an O(1/H) count error. It also gives common conditional normalized mean 70, no matter which of an orientation's three admissible classes modulo 210 is chosen. Consequently each such class receives precisely one third of its mean weight. These are raw spacing densities; when sampling only even spacings they double, but the weight fractions do not change.

## Joint second moments: a copy of the clock does not lose its orientation

Within the common class divide F,G by 70. Only p>7 remains in the Euler products. For these primes set
     
    U_p = p·sum_h f_p(h)^2 / (sum_h f_p(h))²,
    V_p = p·sum_h f_p(h) f_p(−h) / (sum_h f_p(h))².
     
The limiting conditional second moment of either normalized orientation is ∏_(p>7) U_p. The mixed moment is ∏_(p>7) V_p. For example, p=11 has U_p=V_p because its overlap pulse is unchanged by reflection. At p=13 the factors are about 1.05213 and 1.04321, so the mixed product is strictly smaller. More generally 0<V_p≤U_p by Cauchy–Schwarz. Both products converge because |V_p−1|≤U_p−1=O(p^−3) by covariance Cauchy–Schwarz: sum_h c_p(h)^2≤(ab)min(a,b)≤512, and sum_h f_p(h)=(p−a)(p−b). Through prime 10,000 the products are 1.3035031582 and 1.2472879577. The remaining log error of each product is less than 0.000003 using U_p−1≤512p/(p−8)^4 and summing over all integers p>10,000 (double the bound on the log for V_p if desired; its negative error is in fact O(p^−4) from c_p(h)c_p(−h)≥0). The RMS difference is sqrt(2(∏U_p−∏V_p)), between 0.3352 and 0.3354.

For the arithmetic limiting argument we use a direct one-parameter spacing version of the truncation used by [Pintz for singular-series averages](https://arxiv.org/abs/1004.1084). On a spacing interval [H,2H), and H larger than both spans, cross overlap at p is possible only if p divides the nonzero product of h plus the 64 cross differences. Its logarithm is O(log H). For p beyond y=c log H, the tail log of each positive factor product is O(1/y+log H/(y log y)), uniformly in h: at ordinary primes the factors are 1+O(p^−2) and at cross collisions 1+O(1/p). The same holds for the squared and mixed products. Choose c small using Chebyshev so the period of the retained prime factors, with any fixed congruence condition included, is ≤H^(1/2). The finite CRT average factors exactly; the incomplete final period contributes o(1) because the truncated products have size at most a fixed power of y (each large-p factor is 1+O(1/p)). The uniform tail is a multiplicative 1+o(1), and all the finite averages remain bounded by the convergent moment products. Vanishing local factors cause no issue. This proves both means and the conditional second moment formulas, not just their values in an independent-residue model.

## Replay

```js
const A=[0,2,42,54,68,80,120,144],B=[0,2,44,50,72,78,120,144];
let U=1,V=1;
for(let p=2;p<=10000;p++){
 let d=2;while(d*d<=p&&p%d)d++;if(d*d<=p)continue;
 const a=[...new Set(A.map(x=>x%p))], b=[...new Set(B.map(x=>x%p))],c=new Map();
 for(const x of a)for(const y of b){const h=(x-y+p)%p;c.set(h,(c.get(h)||0)+1)}
 const s=p-a.length-b.length, f=h=>s+(c.get(h)||0);
 if(p<=13){
   const P=Array.from({length:p},(_,h)=>h), v=P.filter(h=>f(h)>0), w=P.filter(h=>f(h)>0&&f((p-h)%p)>0);
   if(String([v.length,w.length])!==String(({2:[1,1],3:[1,1],5:[1,1],7:[3,1],11:[11,11],13:[13,13]})[p]))throw Error(p);
 }
 if(p>7){
   const S=p*s+a.length*b.length, T=p*s*s+2*s*a.length*b.length;
   let D=0,K=0;for(const [h,n] of c){D+=n*n;K+=n*(c.get((p-h)%p)||0)}
   U*=p*(T+D)/S**2; V*=p*(T+K)/S**2;
 }
}
if(Math.abs(U-1.303503158183866)>1e-12||Math.abs(V-1.2472879576603806)>1e-12)throw Error("second moments");
```

The ratio at the first spacings is therefore not a persistent average first-vs-second order preference. The covariance shows the opposite kind of caveat: equal mean weights do not identify the two orders on a shared spacing. The requirement that all marked sites really be prime remains distinct in both directions.
