# A Choudhry quintet brings the strict width-eight unit-apex span down to 727

[Littlewood's width-eight proof](https://github.com/eliottcassidy2000/math/blob/065e98b519bbd46093503523dc60cffa429329ee/research/littlewood-gilbreath-width-eight-four-moment-unit-apex.md) establishes the exact number of moments needed. [Fermat's Choudhry witness](https://github.com/eliottcassidy2000/math/blob/051c2466e24ac3f7d30fce6e0f8642d8c84695d1/research/gilbreath-width-eight-choudhry-unit-apex-span-1883.md) gives span 1883, or 5647 with all wheels. Here are smaller upper bounds: **727** for a strict unit-apex collision, **2179** with joint wheel admissibility. Neither bound is claimed to be minimal.

In cumulative half-offset units use
```
A = (0,40M,55M,80M,282M,362M,435M,455M,726M+t)
B = (0,40M,50M,87M,275M,370M,432M,455M,726M+t)
```
for integers M≥1 and 1≤t≤M. The common unscaled power sums of the five free offsets in degrees 1–4 are 1214, 409218, 152854946, 59352807762. The pinned ends agree. The unshifted free quintets (5,30,232,312,385) and (0,37,225,320,382) are not reflections and have the same internal sign tape. They come from [Choudhry's three-parameter construction, equations (2.4)–(2.14)](https://www.e-periodica.ch/download/ens-001%3A2003%3A49%3A%3A77/pdf?bot=1#page=4) at (−9,11,6), followed by translation and common-gcd normalization. The moment identities also follow directly from the displayed small integers.

At M=1 let the shared right endpoint move from 726 to 727. The common tape on (726,727] is
```
-++---+ / -+--++ / +-+-+ / --++ / +-+ / ++ / +
```
At the left endpoint, only the first apex is zero. In row order each signed rightmost subtraction moves from (251,198,152,83,74,31,0) to those values plus one for A, and from (248,209,203,149,97,85,82) to those values plus one for B. All other cells are constant. Hence the apices over the scaled family are **t and 82M+t**. M=t=1 gives 1 and 83.

For M=3,t=1 the apices are 1 and 247, and the span is 2179. Double the half-offsets for odd-prime sites. The union residue counts at primes 2,3,5,7,11,13 are 1,2,3,6,6,8 respectively. The union has at most fourteen distinct sites, so all larger primes pass. To obtain matching ordered residues on any prescribed finite odd wheel, instead choose M divisible by those primes and all odd primes ≤17. All small odd primes then see at most two residue types; translating one board by a common-wheel multiple beyond the first span preserves joint admissibility. Consecutive-prime realization is conditional on Dickson with extra CRT guards on unmarked sites. The compact span, moment threshold, and Gilbreath conjecture are separate.

## Standalone verification

```js
const P=[0,40,55,80,282,362,435,455,726].map(BigInt);
const Q=[0,40,50,87,275,370,432,455,726].map(BigInt);
const mk=(X,M,t)=>X.map((x,i)=>M*x+(i===8?t:0n));
function tape(X){
 let g=X.slice(1).map((v,i)=>v-X[i]),sig=[];
 while(g.length>1){
   let a=g.slice(1).map((v,i)=>v-g[i]);
   sig.push(a.map(v=>v<0n?"-":v>0n?"+":"0").join(""));
   g=a.map(v=>v<0n?-v:v);
 }
 return [sig.join(" / "),g[0]];
}
const sig="-++---+ / -+--++ / +-+-+ / --++ / +-+ / ++ / +";
const moments=[1214n,409218n,152854946n,59352807762n];
for(const X of [P,Q])for(let k=1;k<=4;k++)
 if(X.slice(2,7).reduce((s,x)=>s+x**BigInt(k),0n)!==moments[k-1])throw Error("moment");
for(let m=1n;m<=100n;m++)for(let t=1n;t<=m;t++){
 const [a,b]=tape(mk(P,m,t)),[c,d]=tape(mk(Q,m,t));
 if(a!==sig||c!==sig||b!==t||d!==82n*m+t)throw Error(JSON.stringify([Number(m),Number(t),a,c,Number(b),Number(d)]));
}
const U=[...mk(P,3n,1n),...mk(Q,3n,1n)];
if([2n,3n,5n,7n,11n,13n].map(p=>new Set(U.map(x=>2n*x%p)).size).join()!=="1,2,3,6,6,8")throw Error("wheel");
```
