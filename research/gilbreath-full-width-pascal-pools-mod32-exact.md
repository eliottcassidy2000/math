# Full-width joint Pascal pooling modulo 32 has exact coefficient 65/48

**Independent overlap registers; supplied seed term.** At dyadic depth N≥4 and strip width k≥N, the sharp number of interval reads for the joint apex vector modulo 32 is
```
Nk + 17N²/48 + N/4 − 11/3.
```
At full width this is 65N²/48+N/4−11/3: at N=64 it is **5,559**. This extends the [modulo-eight law](https://github.com/eliottcassidy2000/math/blob/7eb482b70bf2a797d57f3e3da2218e991cff45d1/research/gilbreath-joint-apex-mod-eight-exact-full-width-count.md) and independently gives the [modulo-sixteen law](https://github.com/eliottcassidy2000/math/blob/2870188df6a47ca50469974031d8d0d783f6e676/research/gilbreath-joint-apex-mod-sixteen-exact-full-width-count.md) by coefficient arithmetic. The distinction between a supplied residue and a height bound remains essential.

## Reduction to the minimum weight of a balanced group

At row exponent n put Y=1+X and G_n=(1−X)Y^(n−1)=2Y^(n−1)−Y^n. In the prefix-address graph, a component must have zero total for every shifted charge. Its indicator v satisfies the cyclic G_n convolution modulo the required overlap modulus, 8 for apex modulus 16 and 16 for apex modulus 32. Reducing first modulo two forces period P, the least power of two at least n. Since k≥P, the full cyclic condition is enforced. With a maximum of M_n balanced components, the forest of interval edges costs exactly n+k−M_n. Necessity holds on the zero transcript even for adaptive reads. The component reduction is as in the cited modulo-eight proof.

## Three cyclic thresholds

For a power-of-two period q≥4, compute in the cyclic ring with X^q=1. Put Z=X^(q/2). Then
```
Y^q = 2(1−Z)+4 X^(q/4)(1+Z)                 (mod 8),
Y^(2q) = 8(1−Z)                             (mod 16).
```
For the first identity, C(q,j) has valuation log₂(q)−v₂(j) at 0<j<q, by C(q,j)=(q/j)C(q−1,j−1). The central coefficient is 6 mod 8: dividing it by 2 gives the product of (1+(q/2)/j) for 1≤j<q/2. Only j=q/4 contributes a factor 3 modulo 4 rather than 1. Squaring the expression proves the second identity, since Z²=1 and squaring an omitted multiple of 8 or crossing it with the even part cannot affect mod 16.

The threshold for G_n to vanish cyclically mod 4 is 3q/2, as in the earlier proof. Mod 8 the threshold is exactly 2q. In fact Y^(2q) vanishes mod 8, and Y^(2q−1) vanishes mod 4 by Y^q≡2Y^(q/2) mod 4. Hence G_(2q)=0 mod 8. At n=2q−1, the term 2Y^(2q−2) vanishes mod 8 by the same exponent test, whereas the constant cyclic coefficient of Y^(2q−1) is 4 mod 8. To see the latter multiply the first identity by Y^(q−1): its mod-two coefficient vector is all ones, killing the term containing 4(1+Z), and the remaining constant coefficient is 2(1−C(q−1,q/2))≡4. Once a cyclic G_n vanishes it remains zero upon further multiplication by Y, so nonvanishing at the previous index proves sharpness.

Mod 16 the threshold is exactly 5q/2. For j≥1 the second identity gives G_(2q+j)=8Y^(q/2+j) in the mod-two cyclic ring followed by multiplication by 8. Since X^q−1=Y^q there, the first zero is j=q/2. Periods 1 and 2 are exceptional: the thresholds are respectively 1 and 2 at all these precisions.

## No smaller packets

First, at either precision, every balanced Boolean word has even weight for n<P, because its mod-two polynomial is divisible by Y^(P−n). For a two-site packet with separation d, a mod-two solution needs 2^v₂(d)≥P−n. The only possible pair that survives mod four for P/2<n<P is antipodal. Here is a coefficient proof. Write P=2q and n=q+t, 0<t<q. If t<q/2 the mod-two multiplicity already forces d=q. Otherwise a nonantipodal pair would make G_n change sign under a shift by d. A shift by q is an even multiple of d modulo P, so G_n would have period q modulo four. But G_n=Y^q G_t has coefficient 1 at zero and coefficient 1+2·[X^(q/2)]G_t≡3 mod four at q. The last coefficient of G_t is read modulo two, where it is C(t,q/2)≡1. Hence no such period occurs.

For apex modulus 16, overlap modulus 8, an antipodal pair requires G_n to vanish at period P/2; the threshold is n=P for P≥8. Every nonpower row therefore uses groups of size at least four, and the period-P/4 cosets attain four. At n=P≥8 the optimum uses pairs; a singleton fails the period-P threshold. At n=1,2,3,4 the group weights are 1,1,2,2.

For apex modulus 32, overlap modulus 16, a nonpower row again has no pair. At a power row P=2q≥8, the mod-eight polynomial G_P has coefficients at 0 and q both zero modulo 4 and everywhere else 2 modulo 4; therefore any signed-period relation forces d to preserve {0,q} modulo P. For d≠0 that leaves d=q. The period-q threshold modulo 16 is now 5q/2>P for q≥4, so this antipodal pair fails.

For P/2<n<5P/8 a balanced Boolean packet cannot have weight below eight. Again put q=P/2. Reducing its polynomial modulo X^q−1 over F₂ XORs its halves and preserves divisibility by Y^(P−n), with P−n>3q/4. Any nonzero reduced word has weight at least eight: two successive half-length factorizations by 1+X^(q/2) and 1+X^(q/4) double the weight, and the remaining factor still has even weight. Thus a packet of weight below eight must have equal halves. In its period-q word w the mod-four condition, using Y^q≡2Y^(q/2) and n=q+t, forces w to be divisible over F₂ by Y^(q/2−t), where q/2−t>q/4. Its weight is at most three, must be even, and a weight-two solution must itself be antipodal in q. Consequently the original packet is a coset of period P/4. Its mod-16 cyclic threshold is 5P/8, a contradiction. This interval of n is empty for P=8, so no period-two exception enters this argument.

The cosets of period P/8 give weight eight below 5P/8, and the cosets of period P/4 give weight four from 5P/8 through P. The first four rows have the same weights 1,1,2,2 as before. In a band P/2<n≤P with P≥8 the balanced component counts sum to 7P²/64+P/8, and the first four rows sum to 7. Thus the total component count is 7N²/48+N/4+11/3. Subtract it from Nk+N(N+1)/2. Similarly the mod-16 apex band sum is P²/8+P/4, giving Nk+(N²−7)/3.

## Exhaustive small Boolean replay

```js
function cyclic(P,n,m){
 let a=Array(P).fill(0); a[0]=1;
 for(let i=1;i<n;i++)a=a.map((v,j)=>(v+a[(j+P-1)%P])%m);
 return a.map((v,j)=>(v-a[(j+P-1)%P]+m)%m);
}
for(const m of [8,16])for(let n=1;n<=16;n++){
 const P=2**Math.ceil(Math.log2(n)),G=cyclic(P,n,m);let best=P;
 for(let z=1;z<2**P;z++){
  const t=[];for(let j=0;j<P;j++)if(z>>j&1)t.push(j);
  if(t.length>=best)continue;
  let good=true;
  for(let i=0;i<P&&good;i++)good=t.reduce((s,j)=>s+G[(i-j+P)%P],0)%m===0;
  if(good)best=t.length;
 }
 const expected=n<3?1:n<5?2:m===8?(n===P?2:4):(n<5*P/8?8:4);
 if(best!==expected)throw Error([m,n,best]);
}
```
