# Certify the binary seed with up to three unread raw gaps per cone

The [two-bit lane certificate](https://github.com/eliottcassidy2000/math/blob/2fadce989f004f76eb8d6f87396f1b125d4a5c23/research/littlewood-gilbreath-binary-lane-two-bit-toll-and-exact-read-budget.md#rooted-transfer-with-only-a-short-integer-collar) previously started from a binary even lane observed on the exact prime triangle. Here it starts from **coarse raw colors on thousands of named gaps**, with no knowledge of which of their two permitted values was selected.

Generate the raw half-gaps from the actual odd-prime prefix. If a marked half-gap g is at least 3, keep only its four-wide band and parity, leaving two choices differing by 2. Unmarked sites are kept exact. We require:
- Marked raw sites lie beyond the input supports of the already checked leading column and the short exact integer collar at the seed.
- Selected sites are at least ceil((d+1)/k) apart, where d is the prescribed even-lane seed depth and k is the largest number of simultaneously unread sites in one seed cone.
- In each seed cone, for **every** combination of the selected raw choices in that cone, even-lane outputs are at most one and odd-lane outputs are at most the integer cap. All output parities remain fixed.

The third check is local. When adding a site j, only seed cells whose raw input cones contain j can change. Their union lies in [j−d,j+d]; an earlier marked site below j−d cannot affect any of these cells. Recompute just this strip, with j switched and all subsets of earlier marks inside [j−d,j] switched. At most 2^(k−1) cases are needed. If a check fails, leave j exact. Induction then certifies all simultaneous raw choices, even though the resulting seed heights are not independent. No other parts of the exact triangle are reconstructed for any of the varied completions.

| Rooted half-gaps | Seed depth | Omitted raw heights, k=2 | Omitted raw heights, k=3 | Certified whole-binary row |
|---:|---:|---:|---:|---:|
| 32,768 through 386,119 | 66 | 952 | 1,403 | 162 |
| 65,536 through 821,651 | 72 | 1,757 | **2,588** | 146 |

For the strongest row, spacing is at least 25, the first selected raw index is 104 and the last is 65,510 (zero based). Thus **all 2^2,588 raw completions** have the required binary seed lane and integer cap 10, with the first 16 integer-lane entries unchanged. The same two-bit envelope then certifies the original leading 1 throughout that rooted prefix. The count is for the constructed marked sets, not an optimum over arbitrary marked positions; it does not cover all coarse-color completions or prove perpetual renewal.

```js
function sparse(N,d,C,K,k){
const sieve=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let i=2;i<sieve.length&&P.length<N+2;i++)if(!sieve[i]){P.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;}
const altAt=g=>{const b=3+4*Math.floor((g-3)/4)+((g-3)&1);return b===g?b+2:b};
const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),v=A.slice();
let head=0;for(let t=0;t<d;t++){head=Math.max(head,v[0]);for(let i=0;i<N-t-1;i++)v[i]=Math.abs(v[i+1]-v[i]);}
if(head>1||v.slice(0,N-d).some((x,i)=>x>((i&1)?C:1)))throw Error("exact seed");
let attempts=0,F=[];
for(let j=d+2*K;j<N;j++){
 if(F.length&&j-F.at(-1)<Math.ceil((d+1)/k))continue;
 const g=A[j];if(g<=2)continue;
 const prev=[];for(let i=F.length-1;i>=0&&F[i]>=j-d;i--)prev.push(F[i]);
 let ok=true;for(let m=0;m<1<<prev.length&&ok;m++){
 const from=Math.max(0,j-d),to=Math.min(N,j+d+1),r=A.slice(from,to);r[j-from]=altAt(g);
 for(let i=0;i<prev.length;i++)if((m>>i)&1)r[prev[i]-from]=altAt(A[prev[i]]);
 for(let t=0;t<d;t++)for(let i=0;i<r.length-t-1;i++)r[i]=Math.abs(r[i+1]-r[i]);
 attempts++;if(r.slice(0,r.length-d).some((x,i)=>x>(((from+i)&1)?C:1)))ok=false;
 }
 if(!ok)continue;
 F.push(j);
}
return {N,prime:P.at(-1),d,C,K,attempts,num:F.length,start:F.slice(0,10),end:F.slice(-10)};
}
for(const [N,d,C,K,k,num,tries] of [
 [32768,66,15,22,2,952,1903],[65536,72,10,16,2,1757,3514],
 [32768,66,15,22,3,1403,5607],[65536,72,10,16,3,2588,10347]
]){
 const v=sparse(N,d,C,K,k);
 if(v.num!==num||v.attempts!==tries)throw Error(JSON.stringify(v));
}
```
