# Universal marked orbit exceptions through order 23

Extend [the order-11 marked cross-ratio certificate](https://github.com/eliottcassidy2000/math/blob/f85763b56284712f48f071ad3825c89298005cc9/research/chebotarev-order-eleven-universal-four-point-exception-at-23.md) to prime order ℓ≤23, for ℓ≥5. The inverse class of a primitive ratio is observed at named points on a nonfixed orbit. The column lists exactly the characteristics ≠ℓ in which *some* four named times fail to identify the ratio up to inverse, over the algebraic closure. For actual specified smaller fields, only ratios and charts available there should be considered.

| Orbit order ℓ | Affine quartet orbits | Exceptional characteristics |
|---:|---:|---|
| 5 | 1 | none |
| 7 | 2 | none |
| 11 | 4 | 23 |
| 13 | 7 | 2, 3, 5, 53 |
| 17 | 11 | 2, 13, 67, 101, 103, 137, 271 |
| 19 | 14 | 7, 37, 113, 151, 191, 229, 419, 457 |
| 23 | 20 | 47, 137, 139, 229, 277, 599, 643, 691, 827, 967, 1151, 1381, 1471, 1933, 2207, 3863, 5657 |

Thus 5 and 7 have universal four-point recovery; 11 is the last order in this range with just one exceptional characteristic. At order 13, characteristic 5 has 273 bad quartets and every six-set contains one. Characteristics 2, 3 and 53 do have a good choice of six fixed time slots (respectively 312, 312 and 338 choices), enough for one arbitrary bad point. In characteristic 5 no six-slot protocol fixed in advance suffices over the algebraic closure. The same failure of every six-set occurs at (ℓ,p)=(17,2) and (19,37). No seven-slot upper bound is claimed here.

## Why the factor ℓ⁶ disappears uniformly

Let a,b,c,d be distinct modulo ℓ. With x=eᵗ over the rationals, normalize the cross-ratio by its nonzero value R₀ at t=0. In the numerator and denominator, exponential factors cancel in pairs. Expanding the remaining hyperbolic sines shows
```
CR(e^t) = R₀ [1+(a−b)(d−c)t²/12+O(t⁴)].
```
The t² coefficient is nonzero modulo ℓ, since 12 and the four distinct differences used in R₀ are units. Replacing t by kt changes the coefficient by k². For k≠±1 the ratio difference has first nonzero term of exact order two at x=1 with unit coefficient modulo ℓ. Each denominator has order two there with unit leading coefficient. So the cross-multiplied difference has exact order six at x=1 with unit leading coefficient, and at x=ζ has exact valuation six at (ζ−1). The characteristic-ℓ factor of its absolute norm is therefore exactly ℓ⁶ *for every prime ℓ≥5*, not only for the replayed orders. It also proves separation in characteristic zero.

For other primes, the cyclotomic polynomial is separable. Its multiplication norm vanishes mod p exactly if the cross-multiplied difference vanishes at some primitive root over the algebraic closure; denominators there are nonzero. This proves both directions of the exception test. Translating and dilating times and then choosing primitive ζ and ratio ζ^k for 2≤k≤(ℓ−1)/2 spans all pair comparisons up to inversion.

## Exact replay

```js
function run(P){
 const n=P-1, R=[], seen=new Set, bad=new Map;
 const mask=r=>r.reduce((x,y)=>x+2**y,0);
 const aff=r=>new Set(Array.from({length:P*n},(_,j)=>mask(r.map(i=>(i*(1+j%n)+Math.floor(j/n))%P))));
 for(let a=0;a<P;a++)for(let b=a+1;b<P;b++)for(let c=b+1;c<P;c++)for(let d=c+1;d<P;d++){
  const r=[a,b,c,d];if(seen.has(mask(r)))continue;
  const o=aff(r);for(const m of o)seen.add(m);R.push([r,o]);
 }
 const e=i=>Array.from({length:P},(_,j)=>BigInt(i%P===j));
 const sub=(a,b)=>a.map((x,i)=>x-b[i]);
 function mul(a,b){const c=Array(P).fill(0n);
  for(let i=0;i<P;i++)if(a[i])for(let j=0;j<P;j++)if(b[j])c[(i+j)%P]+=a[i]*b[j];return c;}
 function norm(x){
  const cols=Array.from({length:n},(_,j)=>{const r=mul(x,e(j));return r.slice(0,n).map(v=>v-r[n]);});
  const a=cols.map((_,i)=>cols.map(c=>c[i]));let prev=1n,sgn=1n;
  for(let i=0;i<n-1;i++){
   if(!a[i][i]){const j=a.findIndex((r,k)=>k>i&&r[i]);if(j<0)return 0n;
    [a[j],a[i]]=[a[i],a[j]];sgn=-sgn;}
   const v=a[i][i];
   for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)a[j][k]=(v*a[j][k]-a[j][i]*a[i][k])/prev;
   for(let j=i+1;j<n;j++)a[j][i]=0n;prev=v;
  }return sgn*a[n-1][n-1];
 }
 function frac(r,k){const [a,b,c,d]=r.map(x=>e(k*x));return [mul(sub(a,c),sub(b,d)),mul(sub(a,d),sub(b,c))];}
 for(const [r,o] of R){const [a,b]=frac(r,1);for(let k=2;k<=n/2;k++){
  const [c,d]=frac(r,k);const v=norm(sub(mul(a,d),mul(b,c))), L=BigInt(P)**6n;
  if(!v||v%L)throw Error("norm");let w=v/L;if(w<0n)w=-w;
  function add(q){q=String(q);if(!bad.has(q))bad.set(q,new Set);for(const m of o)bad.get(q).add(m);}
  for(let q=2n;q*q<=w;q+=q===2n?1n:2n)if(w%q===0n){add(q);while(w%q===0n)w/=q;}
  if(w>1n)add(w);
 }}
 const good6=B=>{let out=0;function go(m,i,r){if(!r){if(![...B].some(b=>(m&b)===b))out++;return;}
  for(let j=i;j<=P-r;j++)go(m+2**j,j+1,r-1);}go(0,0,6);return out;};
 console.log(P,R.length,[...bad].sort((a,b)=>Number(a[0])-Number(b[0])).map(([p,B])=>[p,B.size,P<=19?good6(B):null]));
}
for(const p of [5,7,11,13,17,19,23])run(p);
```

Archive parallels: [quintic missing wild bit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/quintic-inertia-fingerprint-one-wild-bit.md) shows how an unmarked split report loses an arithmetic distinction; [Bézout tie tests](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/analytic-quota-ties-finite-intersection-jet.md) measure first differences before reduction; [marked overlap gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) requires retaining named time slots. No extraction of marked points from ordinary splitting types, or improvement of analytic Chebotarev input, is claimed.
