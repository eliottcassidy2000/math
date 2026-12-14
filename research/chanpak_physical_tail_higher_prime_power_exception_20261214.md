# The physical tournament return tail has a persistent seven-power exception

Extend [Euclid's physical regular-tail construction](https://github.com/eliottcassidy2000/math/blob/a458941c3ab3e5e9fc296490a78f7670aa9a05e2/research/chan_pak_physical_return_tail_tunes_exceptional_odd_prime_clocks_20261214.md) from prime clocks, using [Ramanujan's weighted cyclotomic lift](https://github.com/eliottcassidy2000/math/blob/a904932ef293ba77c26f7fd4c11149dbf24bcfac/research/ramanujan_chan_pak_weighted_return_mark_prime_power_clocks.md). This is the intrinsic outdegree-ascent read with no artificial seam weight. The explicit physical nine-vertex regular tail has response (A,B)=(3357,50004), and it gives an extra digit on **every** seven-power clock. Unlike the artificial weight-six 17-clock lift, the statistic remains unchanged.

## Full higher-clock rule for unit tails

Let p≥7, p∤AB, q=p^e with e≥2, b=q/p and φ=q−b. At depth d the histogram difference is

    Y^d F(Y),  Y=1−X,
    F(Y)=A(4X)^d+B X(6(2+3X))^d.

Write s=max(0,floor((d−b)/φ)), r=d−sφ. On the cyclic q-clock the exact common p-content is s except that it is s+1 precisely when

    r=q−1 and A+B=0 mod p.

In particular the first extra digit for such a tail is at d=q−1, and the further ones occur in that depth progression modulo φ. For the explicit regular tail above, p=7 meets the condition. The first depths on the 49 and 343 clocks are therefore 48 and 342. Appending the two vertices that select the derivative exception on the seven-bin clock does not preserve higher seven-clock gains.

## Proof and leading digit

As in the weighted lift, the bracket has order at most two mod p at X=1. Positive order requires (2/15)^d=−B/A. It is double exactly when 2d=5 mod p; the second log-derivative there is −3/5. Reduction of Y^d divided by p^s has exact order r. Unless multiplication pushes that order to at least q, the content remains s. In the two potentially exceptional cases:

- At r=q−2, d≡−2 mod p since e≥2. A double root would require p|9 and is impossible for p≥7.
- At r=q−1 we have d≡0 mod p−1, so the cancellation is exactly A+B≡0. Here d≡−1 mod p: the root is double at p=7 and simple at every other p≥7.

In the last case let j be 2 for p=7 or 1 otherwise. The first unit coefficient of the bracket times Y^(d+j), after normalization by p^(s+1), has order b+j−1. The bracket coefficients of lower degree already contain p. They contribute at order at least q−1 (or vanish in this digit), and cannot cancel the leading term. Higher bracket terms have higher weighted degree. This proves there is exactly one extra digit.

For p=7 the quadratic coefficient of the bracket at cancellation is −3/10 times A·4^d, namely −A mod 7 since d is divisible by six. Hence after division by 7^(s+1) its first coefficient in Y is (-1)^s A at order b+1. This is a physical two-channel cancellation, distinct from a vanished independent arc increment. It says nothing about unconstrained ordinary Chan–Pak values or a prime-wall estimate.

```js
function c(p,a,d,A,B){
 const q=p**a,b=q/p,phi=q-b,s=Math.max(0,Math.floor((d-b)/phi)),r=d-s*phi,P=BigInt(p),mod=P**BigInt(s+3);
 let x=Array(q).fill(0n),y=x.slice();x[0]=y[0]=1n;
 for(let i=0;i<d;i++){
  x=x.map((v,j)=>(v-x[(j+q-1)%q])%mod);
  y=y.map((v,j)=>(12n*v+6n*y[(j+q-1)%q]-18n*y[(j+q-2)%q])%mod);
 }
 const z=x.map((v,j)=>(BigInt(A)*(4n**BigInt(d)%mod)*x[(j-d%q+q)%q]+BigInt(B)*y[(j+q-1)%q])%mod);
 function val(v){if(!v)return Infinity;let m=0;while(v%P===0n){m++;v/=P;}return m}
 const delta=(r===q-1&&(A+B)%p===0)?1:0;
 const actual=Math.min(...z.map(val));if(actual!==s+delta)throw Error([p,a,d,A,B,actual,s+delta]);
 if(p===7&&delta){
    let k=b+1,u=0n;for(let j=k;j<q;j++){let bin=1n;for(let i=1;i<=k;i++)bin=bin*BigInt(j-i+1)/BigInt(i);u+=bin*(z[j]/P**BigInt(actual));}
    u*=(-1n)**BigInt(k);
    if((u-(-1n)**BigInt(s)*BigInt(A))%P)throw Error('leading unit');
 }
}
for(const p of [7,11,13,17,19])for(const [A,B] of [[1,1],[3357,50004],[3357,200016],[1,p-1]])for(const a of p===7?[2,3]:[2]){
 const q=p**a,phi=q-q/p;
 for(const d of [1,q-3,q-2,q-1,q,q-2+phi,q-1+phi])c(p,a,d,A,B)
}
console.log('Checked 168 physical or formal tail-clock cases, including the marked seven leading unit.');
```
