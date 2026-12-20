# Third-order Paley shift data determine the marked set up to translation

[Euler's all-lag covariance theorem](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md) recovers the translate-overlap profile of the two-nonsquare set A behind the ramp count. That profile need not recover the set. One additional order of shift information does: on any odd prime field, the mean, covariance, and a single frequency slice of the third correlation recover every nonempty proper A up to translation.

Let C be the nonzero nonsquares in F_p and let f_A(y)=∑_x 1_A(x)1_C(x+y). The original ramp register replaces y by 8h, a known relabeling. Use the raw third correlation
```
T_A(u,v)=∑_y f_A(y) f_A(y+u) f_A(y+v).
```
With the Fourier convention exp(−2πikx/p), its two-dimensional transform is
```
B_A(k,l)= f̂_A(k) f̂_A(l) overline(f̂_A(k+l)).
```
Only l=1 is needed, together with mean and covariance. These data allow translating A but not silently reflecting it.

## Proof

For any nonempty proper subset S of F_p, the indicator polynomial does not vanish at a primitive p-th root: its degree is at most p−1, and divisibility by 1+X+...+X^(p−1) would make all coefficients equal. Its zero frequency is |S|>0. As f̂_A(k)=1̂_A(−k)1̂_C(k), none of the coefficients vanish. Therefore ordinary cyclic covariance gives all nonzero Fourier magnitudes and the mean supplies frequency zero.

If A and A' give the same data, let r(k)=f̂_A'(k)/f̂_A(k). The magnitudes give |r(k)|=1 and the same mean gives r(0)=1. Dividing the equations for B(k,1) then gives r(k+1)=r(k)r(1) for every k. Hence r is a cyclic character, so the two f's differ by a translate. Dividing out the everywhere nonzero nonsquare multiplier shows that the underlying A's also differ by a translate. This is exact algebraic identification, not a numerical phase-stability claim.

## A second-order ambiguity, resolved at order three

At p=31 take S={0,1,4}, U={0,7,13}. The sums S+U and S−U+13 have no collisions and give
```
A  = {0,1,4,7,8,11,13,14,17}
A' = {0,1,4,6,7,10,13,14,17}.
```
Both have the same difference multiset (reverse U, whose own difference multiset is symmetric), and therefore the same shift covariance. They are neither translates nor reflections of one another. Even the raw third moments ∑ f(y)^3 distinguish them: 3219 versus 3243.

```js
const p=31, mod=x=>(x%p+p)%p;
const A=[0,1,4,7,8,11,13,14,17],D=[0,1,4,6,7,10,13,14,17];
const z=[...Array(p).keys()], squares=new Set(z.map(x=>mod(x*x)));
const f=S=>z.map(y=>S.filter(x=>!squares.has(mod(x+y))).length);
const a=f(A),d=f(D), norm=S=>S.slice().sort((a,b)=>a-b).join();
for(const t of z){
 if(z.reduce((s,x)=>s+a[x]*a[mod(x+t)]-d[x]*d[mod(x+t)],0))throw Error(t);
 for(const s of [1,-1])if(norm(A.map(x=>mod(s*x+t)))===norm(D))throw Error("equivalence");
}
if(a.reduce((s,x)=>s+x**3,0)!==3219||d.reduce((s,x)=>s+x**3,0)!==3243)throw Error("moment");
```

This concerns information in the finite Paley register, not independence of prime starts or elliptic rational rank. Compare the [elliptic trace in a three-arc wheel](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) and [the marked tournament viewpoint](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): recovering a finite marked pattern is different from retaining only one aggregate or from recovering a global arithmetic invariant.
