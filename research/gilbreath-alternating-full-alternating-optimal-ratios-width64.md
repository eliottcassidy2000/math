# Alternating–full–alternating Gilbreath seam: exact optimal ratios through width 128

The [fixed-ratio three-block wheel](https://github.com/eliottcassidy2000/math/blob/85d270ea440e2d8d7468e5613494acd68673e83d/research/gilbreath-alternating-full-alternating-third-wheel.md) keeps the first depth-b hit and showed that varying the filler-to-mark ratio helps at width 8. Here is an exact divisibility reduction for arbitrary dyadic width and the optimal variable ratios through 128.

Take positive even filler C and scale K with 3∤C. On the first and third blocks of width b use (C+K,C) repeated b/2 times; the middle block is b copies of F=C+5K. Require the first hit above C+K to be at depth b, equivalently C<3K by the [mixed-seam calculation](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md). Let P be the product of the primes through b+1.

| Width b | Exact minimum F/P | All optimal ratios C:K | Minimum largest gap F |
| ---: | ---: | :--- | ---: |
| 8 | 13 | 14:5 | 2,730 |
| 16 | 13 | 14:5, 4:7 | 6,636,630 |
| 32 | 12 | 11:5 | 2,406,725,881,560 |
| 64 | 32 | 11:17 | 3,753,228,203,501,023,071,464,640 |
| 128 | 351 | 178:175 | 351P |

## Why P divides the middle gap, and P/3 divides both other scales

For each prime p≤b+1 the middle block would alone fill the wheel if p did not divide F. Hence P|F. Modulo such a prime the middle block is just a zero return. The two outer blocks therefore concatenate *on that wheel* into b repetitions of the alternating period. If 2C+K is nonzero mod p, their b+1 period-boundary addresses fill it. Thus p|2C+K. Since 2F−(2C+K)=9K, every p≠3 through b+1 divides both C and K. This uses the physical third seam: either alternating block on its own has only b/2+1 period-boundary addresses.

Write F=Pm and K=(P/3)n; then C=(P/3)(3m−5n). The constraints are exactly 3m/8<n<3m/5 and 3∤n. For mod 3 the normalized full gap is zero and the outer steps are opposite (because C≡K mod 3), so this wheel is automatically clear. For all other p≤b+1 all steps vanish. The only remaining wheels are b+1<p≤3b+1, where division by P/3 is invertible. Test those on the normalized steps alone. Every better solution would have a smaller integer m, independently of how large the actual gaps are.

The first hit uses only the first mark of the middle block; the third block affects the wheel but cannot change that hit. The calculation gives simultaneous admissibility of the finite offset tuple, not realization by actual consecutive primes.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function solve(b,L){
 const P=Array.from({length:b+2},(_,i)=>i).filter(prime).reduce((a,p)=>a*BigInt(p),1n);
 const Ps=Array.from({length:3*b+2},(_,i)=>i).filter(p=>p>b+1&&prime(p));
 const T=Ps.map(p=>{
  let tab=new Uint8Array(p*p),seen=new Uint32Array(p),S=0;
  for(let f=0;f<p;f++)for(let n=0;n<p;n++){
   let c=(f-5*n+5*p)%p, x=0,h=1;S++;seen[0]=S;
   for(let j=0;j<3*b;j++){
    x=(x+(j>=b&&j<2*b?f:(j%2?c:c+n)))%p;
    if(seen[x]!==S){seen[x]=S;if(++h===p)break;}
   }
   tab[f*p+n]=(h<p?1:0);
  }
  return tab;
 });
 for(let m=1;m<=L;m++){
  const f=3*m;
  const tabs=T.map((tab,j)=>{const p=Ps[j],a=(f%p)*p;return tab.subarray(a,a+p);});
  let hit=[];
  for(let n=Math.floor(f/8)+1;n*5<f;n++){
    if(n%3===0)continue;
    if(tabs.every((x,j)=>x[n%Ps[j]]))hit.push(n);
  }
  if(hit.length)return {b,P:String(P),M:m,cap:String(P*BigInt(m)),n:hit,first:[String(P/3n*BigInt(3*m-5*hit[0])),String(P/3n*BigInt(hit[0]))]};
 }
 return {b,P:String(P),noneThrough:L};
}
const expected=[[8,13,[5]],[16,13,[5,7]],[32,12,[5]],[64,32,[17]],[128,351,[175]]];
for(let [b,m,n] of expected){
 const res=solve(b,m);
 if(res.M!==m||res.n.join()!==n.join())throw Error("height or ratio at "+b);
}
```
