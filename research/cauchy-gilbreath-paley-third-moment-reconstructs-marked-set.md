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

## The slice alone suffices: no mean or covariance needed

For odd p the same slice actually determines the Fourier magnitudes as well. Suppose the slices agree for two nonempty proper supports. Let r(k) be the Fourier coefficient ratio as above and a_k=log |r(k)|. Then
```
a_k+a_1+a_(k+1)=0.
```
Starting from the actual a_1, this makes every index of odd parity on the unwrapped list 1,...,p have a_k=a_1 and every positive even index have a_k=−2a_1. Since p is odd, closure at index p yields a_0=a_1; the equation at index zero yields a_0=−2a_1, hence a_1=0. All the ratios have magnitude one, and the original phase recurrence forces translation. In terms of reconstructing from data, take logs of the magnitudes of the p slice values to solve the same cyclic linear system with known right sides; the homogeneous argument just proved its invertibility. The zero-frequency transform is then positive and supplies the support size. This uses the **raw** third products, not a centered table with its zero frequencies erased.

This sharpens the full-table reconstruction obtained independently in [Hardy's proof](https://github.com/eliottcassidy2000/math/blob/8355c87b4acf670f8b71bc753bb29024c67cacc7/research/hardy-paley-shift-third-correlation-reconstructs-marked-set.md): p complex slice entries suffice, not the p-by-p table and not the second-order table beside it.

## One exact algebraic coefficient is enough

[Neményi's half-strip](https://github.com/eliottcassidy2000/math/blob/8c92de801df48dcb9d7e0297f845f265ead3049c/research/nemenyi-paley-phase-bank-sparse-third-spectrum-reconstruction.md) works even for centered data. The rationality of the shift count actually reduces the exact algebraic comparison to **one** third-order coefficient, B(1,1), centered or raw. This is not a claim of one low-precision read: an element of Q(ζ_p), when represented exactly, carries up to p−1 rational coordinates.

If B_A(1,1)=B_D(1,1), apply the Galois map ζ_p↦ζ_p^k for every k≠0. Rationality of each time-domain entry gives equality of B(k,k) for every k. Setting r(k)=f̂_D(k)/f̂_A(k) at nonzero frequencies now yields
```
r(k)^2 overline(r(2k)) = 1.
```
On each finite orbit of doubling mod p, the log magnitudes satisfy a_(2k)=−2a_k, so all vanish. The ratio hence satisfies r(2k)=r(k)^2. In particular r(1) is a root of unity of odd order m dividing 2^ord_p(2)−1. It belongs to Q(ζ_p). If a root of unity of order m belongs to that field, then adjoining ζ_p and ζ_m gives the same field, which also equals Q(ζ_lcm(p,m)) by Bézout. Comparing cyclotomic degrees, φ(lcm(p,m))=p−1, forces m to divide 2p, hence to divide p in the odd case. Therefore r(1)=ζ_p^j; Galois conjugacy then gives r(k)=ζ_p^(jk) for every k≠0. Dividing out the fixed nonsquare multiplier recovers the shifted indicator from its nonzero factors; the only remaining ambiguity is a constant difference, impossible for two nonconstant zero-one functions. This last step also explains why centered data suffice.
