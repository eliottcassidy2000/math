# Exact ordinary jet clock on every named diagonal source

The [named-source period bound](https://github.com/eliottcassidy2000/abstract-structures/blob/988811eb3119d87f3e03fcf73c3bb9d7440f29a8/abstract-concepts/bsd-ordinary-named-source-period-budget.md) gives an exact maximum formula for nondecreasing heights. Here is a closed formula for **arbitrary** orders of the heights, including staircase resets that shorten the period below the jet width.

Let K have basis p^(h_j) g^j for 0≤j<t, with any integer heights h_j, and let A=1+g/p^a on Q_p[g]/g^t, a≥1. The minimum positive period of A^mK is p^L, where
```
b(i) = ceil(log_p i),
w(i,j) = ai + v_p(i) + h_(j+i) − h_j,
L = max({0} ∪ {w(i,j): 1≤i<t, 0≤j<t−i, w(i,j)>b(i)}).
```
The strict filter is essential. A high-index term may formally ask for more precision but never impose any extra return time: it is identically absent until the return is already long enough to pay that term.

For N=p^r the coefficient of g^i vanishes identically when i>N. For 1≤i≤N its binomial factor has valuation r−v_p(i), including i=N. Indeed v_p(N−j)=v_p(j) for 1≤j<i, so the factorial factors cancel in v_p(binomial(N,i)). In the named basis the entry is integral exactly when either r<b(i), in which case it is zero, or r≥w(i,j). Each pair thus forbids precisely the half-open integer interval [b(i),w(i,j)). All forbidden intervals end by L, so A^(p^L) preserves K: inclusion is equality because the determinant is one. If L>0, the interval attaining L forbids L−1. Return times in Z form a subgroup, so the least period divides p^L, and failure at p^(L−1) forces the claimed least period. This also explains why there can be no valid returning power below an apparently isolated forbidden interval.

For example, let h_j=a(t−1−j), so A maps each scaled basis vector to itself plus the next one. Every formal w(i,j)=v_p(i), a positive maximum as soon as t>p. But w(i,j)≤b(i) always, so the actual period is **one**. The unfiltered maximum fails here because all apparent constraints were already paid when those terms first appeared. For nondecreasing heights the original formula is recovered: the largest unfiltered valuation is at least a(t−1), so at the maximum it exceeds the first-appearance index indeed a i ≥ i > ceil(log_p i) for i≥1 (including i=1).

The [full-jet least period](https://github.com/eliottcassidy2000/math/blob/b5e4b316f2f24f6fbbf263f3b88ccbe9b1e4f72d/research/nemenyi-bsd-ordinary-jet-sharp-smith-period.md) concerns the ambient clock, the [named endpoint price](https://github.com/eliottcassidy2000/math/blob/b56044675d9e23713d38289b8f38fcf00471a0fc/research/heraclitus-bsd-ordinary-jet-named-endpoint-price.md) concerns the target, and the [prime-gap phase clock](https://github.com/eliottcassidy2000/math/blob/07d32f401e15f6be73220b7938fccd4e3ac4b6b8/research/weil-gilbreath-2-6-10-bounded-mismatch-transition-116.md) is a separate example where an aggregate clock does not predict when a named transition is available. This result prices an ordinary diagonal source. It does not diagonalize the common source in the BSD manuscript, since that change need not preserve the actual multiplication map.

## Exact replay

```js
const v=(p,x)=>{let n=0;while(x%p===0){n++;x/=p;}return n};
const ceilLog=(p,i)=>{let b=0,z=1;while(z<i){z*=p;b++;}return b;};
function period(p,a,h){
 let L=0;
 for(let i=1;i<h.length;i++)for(let j=0;j+i<h.length;j++){
  const w=a*i+v(p,i)+h[j+i]-h[j];
  if(w>ceilLog(p,i))L=Math.max(L,w);
 }
 return L;
}
function verify(p,a,h){
 const L=period(p,a,h);
 function okay(r){
  const N=BigInt(p)**BigInt(r);let C=1n;
  for(let i=1;i<h.length;i++){
   if(BigInt(i)>N)break;
   C=C*(N-BigInt(i-1))/BigInt(i);
   let z=C,b=0;while(z%BigInt(p)===0n){z/=BigInt(p);b++;}
   for(let j=0;j+i<h.length;j++)if(b<a*i+h[j+i]-h[j])return false;
  }
  return true;
 }
 if(!okay(L)||L>0&&okay(L-1))throw Error([p,a,h,L]);
}
let c=0;
for(const p of [2,3,5,7])for(let a=1;a<=3;a++)for(let t=2;t<=6;t++){
 for(let s=0;s<4**t;s++){
  verify(p,a,Array.from({length:t},(_,i)=>(s>>>(2*i))&3));c++;
 }
}
if(c!==65472)throw Error(c);

```
