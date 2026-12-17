# Fixed-weight Walsh probabilities and integer cooling in width eight

The [series–parallel weight enumerator](https://github.com/eliottcassidy2000/math/blob/62f7606b16c92e1f109418fc71d563c791edbbab/research/gilbreath-ragged-pascal-fixed-middle-weight-enumerator.md) counts each fixed-weight output exactly. The [Mersenne depth-127 audit](https://github.com/eliottcassidy2000/math/blob/8995dd69c3f3326925ceb7fcc0c404323dfd23ff/research/gilbreath-homometric-word-pairs-hide-independent-mersenne-gap-bits.md) supplied the first width-eight parity pass and one true integer-zero fold. Here is an independent Walsh evaluation, a uniform error bound for the finite shuffle, and the complete width-eight integer audit at eight neighboring depths. Nothing below assumes that actual prime middle gaps are random.

## Fixed-weight Fourier evaluation

Write g=D−w for the gap length and s=128−D in the near-dyadic case 120≤D≤127, w≥s. More generally take any binary s×g observation matrix M, with columns v_j. For u∈F₂^s let d(u)=|{j:u·v_j=1}|. Fix exactly k ones, uniformly placed in the g sites. For syndrome t the probability is
```
2^(−s) × Σ_u (−1)^(u·t) K_k(d(u);g) / binom(g,k)
K_k(d;g) = Σ_j (−1)^j binom(d,j) binom(g−d,k−j).
```
Expand the indicator of Mx=t by character orthogonality and count by the intersection of the selected sites with the dual ones. This uses exact integer counts. For the contiguous Pascal gap take v_j to be (1+x)^j mod x^s, j=0,…,g−1, and the read is invertibly equivalent to the residual output by the [overlapping-window theorem](https://github.com/eliottcassidy2000/math/blob/2f3580db24a742f3157ea307e990b6beb7bed85b/research/fermat-gilbreath-overlapping-dyadic-window-reciprocal-rank.md). At these zero-boundary checkpoints t=0. The constant-coordinate character forces t_0=k mod 2.

## Exponential error away from sparse weights

Let p=k/g with 0<k<g. Pair each of the min(d,g−d) sites on the smaller dual side with an opposite site. Whenever a pair contains just one chosen site, swapping the two members reverses the character sign without changing the weight; pair off such assignments by the first split pair. Under independent Bernoulli(p), the probability of no split pair is [1−2p(1−p)]^min(d,g−d). Conditioning on weight k multiplies this upper bound by at most g+1, since k is a mode of Bin(g,k/g). Thus
```
|K_k(d;g)| / binom(g,k) ≤ min(1,(g+1)[1−2p(1−p)]^min(d,g−d)).
```
The contiguous Pascal columns repeat with period L=2^ceil(log₂ s); the first s are triangular and independent. Every nonconstant dual word contains a zero and a one per full L-block: the only dual u constant on the block are the zero functional and the constant-coefficient read. Consequently, when parity matches, the difference from 2^(1−s) is bounded by
```
(1−2^(1−s)) min(1,(g+1)[1−2p(1−p)]^floor(g/L)).
```
For mismatched parity the probability is exactly zero. In particular, with s fixed and the density bounded away from 0 and 1, the fixed-weight shuffle is exponentially close to uniform once the forced parity is imposed. This does not apply to a sparse arbitrary ragged gap with no full periods or to its actual prime rearrangement law.

## Finite replay: 82 actual width-eight windows

Scan all odd primes up to 200,000,000. Keep pairs with both named width-eight source words entirely 1 mod 4. Evaluate the Walsh expectation for each window at its own observed k; the sum is a comparison, not an independence assumption. Independently trial-divide the ENTIRE interval of each retained span and do the integer absolute differences. The final column is the latest first time any of those spans became binary (≤1 everywhere), measured in absolute-difference steps **after** taking the half-gaps. No terminal row accidentally equal to the parity row is being used as a cooling proof: binary is forward invariant under absolute difference.

| Depth D | Selected pairs | Odd middle | Parity passes | Shuffle expected | Integer zero outputs | Latest binary entry |
|---:|---:|---:|---:|---:|---:|---:|
| 120 | 9 | 4 | 0 | 0.039062500 | 0 | 79 |
| 121 | 7 | 2 | 0 | 0.078125000 | 0 | 64 |
| 122 | 4 | 1 | 0 | 0.093750000 | 0 | 49 |
| 123 | 11 | 4 | 0 | 0.437500000 | 0 | 52 |
| 124 | 14 | 5 | 1 | 1.125000000 | 1 | 52 |
| 125 | 14 | 5 | 2 | 2.250000000 | 2 | 56 |
| 126 | 12 | 5 | 4 | 3.500000000 | 4 | 85 |
| 127 | 11 | 7 | 4 | 4.000000000 | 4 | 61 |

The total is 82 selected pairs and eleven integer-zero outputs. Every parity pass was a genuine width-eight integer-zero row and every selected span cooled by half-gap step 85, well before the terminal step. The first integer-zero spans at depths 124,125,126,127 start respectively at 65,222,309; 42,871,993; 41,195,353; and 71,475,221. The fact that the cutoff gives small overlapping counts and that the scan preselects paired boundary words prevents inference about typical primes or the leading edge of Gilbreath.

```js
function census(limit,w=8,lo=120,hi=127){
 const m=(limit>>1)+1,C=new Uint8Array(m);
 for(let p=3;p*p<=limit;p+=2)if(!C[p>>1])for(let q=p*p;q<=limit;q+=2*p)C[q>>1]=1;
 let i=-1,b=0;const mask=(1<<w)-1,B=new Uint8Array(256),W=new Uint8Array(256),R=new Uint32Array(256);
 const rows=Array.from({length:hi-lo+1},()=>[]);
 for(let p=3;p<=limit;p+=2)if(!C[p>>1]){
  i++;const bit=(p>>1)&1;b=((b<<1)|bit)&mask;B[i&255]=b; W[i&255]=bit;R[i&255]=p;
  if(b)continue;
  for(let D=lo;D<=hi;D++){
   if(i<D+w-1||B[(i-D)&255])continue;
   const a=i-D-w+1,G=D-w,sites=[];
   for(let z=0;z<G;z++)if(W[(a+w+z)&255])sites.push(z);
   rows[D-lo].push({a,p0:R[a&255],pEnd:p,sites});
  }
 }
 return {oddPrimes:i+1,rows};
}
function results(r,lo=120,w=8){
const pop=v=>{let u=0;for(;v;v&=v-1)u++;return u;};
const choose=(a,b)=>{if(b<0||b>a)return 0n;let t=1n;for(let i=1;i<=Math.min(b,a-b);i++)t=t*BigInt(a-i+1)/BigInt(i);return t;};
const tr=p=>{for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true;};
return r.rows.map((F,i)=>{
const D=lo+i,s=128-D,G=D-w,C=Array.from({length:G},(_,j)=>Array.from({length:s},(_,z)=>(j&z)===z?1<<z:0).reduce((a,b)=>a+b,0));
const pass=F.filter(({sites})=>sites.reduce((x,j)=>x^C[j],0)===0); let actualInt=0,maxCool=0,parcheck=0;
for(const f of F){
 let p=[];for(let a=f.p0;a<=f.pEnd;a+=2)if(tr(a))p.push(a);
 if(p.length!==D+w)throw Error("consecutivity");
 let V=p.slice(1).map((a,i)=>(a-p[i])/2);let cool=null;
 for(let j=0;j<D;j++) {
  if(cool===null&&V.every(v=>v<=1))cool=j;
  if(j<D-1)V=V.slice(1).map((x,i)=>Math.abs(x-V[i]));
 }
 maxCool=Math.max(maxCool,cool??D);if(V.every(v=>v===0))actualInt++;
 if(V.every(v=>v%2===0)!==pass.includes(f))throw Error("parity");parcheck++;
}
const weights=Array.from({length:1<<s},(_,u)=>C.reduce((a,v)=>a+(pop(u&v)&1),0));
const expected=F.reduce((a,{sites})=>{
 const k=sites.length;let q=0n;
 for(const len of weights)for(let t=0;t<=k;t++)q+=(t%2?-1n:1n)*choose(len,t)*choose(G-len,k-t);
 if(q<0n||q%BigInt(1<<s))throw Error("Walsh");
 return a+Number(q)/Number(choose(G,k)*BigInt(1<<s));
},0);
return {D,qualifies:F.length,odd:F.filter(f=>f.sites.length%2).length,pass:pass.length,expected,actualInt,maxCool,parcheck,first:pass[0]?.p0};
});
}
console.log(results(census(200000000)));
```
