# Stitch the finite leading wall directly at a certified binary reset

**Correction, Dec 21:** the earlier 14-level top drop and the resulting 13,428-height-bit / 6,870-head figures are **retracted**. Gauss pointed out that the protected-shell distance is the minimum over **all** strict seeds in a window, not the distance of one marked seed. For example the cap-77 window (17,9,1,77) contains the proposed marked 17 and still folds to (8,8,76), (0,68), then 68 > 63. All deep-jump schedules in the earlier version are uncertified. The valid part is the stitching identity below, applied only to proved one-level shell resets.

## Valid seam

Write the first-difference row of primes as (1,2a_0,...,2a_(n−1)), where a is the normalized odd-prime half-gap tape. At depth t its nonleading part is 2Δ^t a, for Δ the adjacent absolute difference. Hence the leading value evolves by
```
g_(t+1) = |g_t − 2(Δ^t a)_0|.
```
If Δ^R a is certified binary, all subsequent normalized rows are binary. Checking the leading wall through depth R needs exactly the first R half-gaps, by cone locality. That head includes g_R=1, so every later leading value is 1 from |1−2b|=1 for b=0 or 1. No separate right-edge tail reads are necessary; top parity required by the shell proof is still an input.

For example [Weil's verified 8,987-mark shell certificate](https://github.com/eliottcassidy2000/math/blob/8dd85b1440c38c51d9e8887bc2dc730a94b7aafb/research/weil-gilbreath-aligned-sparse-reset-decimated-ending-tail.md) establishes the binary half-gap row at depth 156,364. The direct check of this head ends at prime 2,107,999; it reaches its own binary row at depth 112 with all 113 leading values (including depth zero) checked. Combining them proves the full finite wall using those 8,987 named height bits, the parity and cap inputs, and the exact head instead of separate per-endpoint ending reads.

## Recursive one-level version

Use the unmodified [one-level shell steps](https://github.com/eliottcassidy2000/math/blob/dd0ba9656f39c6bb398e52155df850e3ef944ad5/research/gilbreath-aligned-recursive-sparse-height-and-parity-certificate-million-prefix.md), but recurse on R itself. With K=floor(n/96), the check gives:

| Parent length | K | Binary depth = child length | Named extra bits |
|---:|---:|---:|---:|
| 1,048,576 | 10,922 | 415,755 | 2,910 |
| 415,755 | 4,330 | 165,205 | 2,910 |
| 165,205 | 1,720 | 65,976 | 2,913 |
| 65,976 | 687 | 26,669 | 2,908 |
| 26,669 | 277 | 11,062 | 2,899 |

Thus this particular corrected schedule uses **14,540** named height bits (before deduplication), known top parity and cap77, and **11,062** direct initial half-gaps through prime 117,223. It removes the separate parity-tail computation; it does not claim a smaller height budget than all other schedules or any uniform result. The pre-existing verified finite binary row at 146 is only a way to *generate* the extra-bit observations, not an input to the shell verifier. Later odd stages use genuine units and supply one selected differing higher bit, while the verifier does not assume them 1. Each strict-mark step drops the cap by exactly one.

```js
console.log((()=> {
const M=16290089,N=1048576,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const A=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2);
const GAP=Uint8Array.from({length:N},(_,i)=>A[i]&1);
function shell(n,K){
  let b=GAP.slice(0,n),len=n,total=0;
  function advance(h){for(let i=1;i<=h;i*=2)if(h&i){len-=i;for(let j=0;j<len;j++)b[j]^=b[j+i];}}
  for(let C=77;C>1;C--){
   if(C&1){
    for(let j=0;j+K<len;){let z=j+K;
     while(z>=j&&!(C===77?(A[z]>0&&A[z]<77):b[z]))z--;
     if(z<j)throw Error("no mark");
     total++;j=z+1;
    }
    advance(K);
   }else{
    let h=0,t=0;for(let j=0;j<len;j++){t=b[j]?0:t+1;if(t>h)h=t;}
    advance(h);
   }
  }
  return {n,K,R:n-len,total};
}
function base(n){const b=A.slice(0,n);let lead=1;
 for(let r=0;r<=n;r++){
   if(lead!==1)throw Error("wall");
   let cap=0;for(let j=0;j<n-r;j++)if(cap<b[j])cap=b[j];
   if(cap<=1)return {n,prime:p[n],r};
   lead=Math.abs(lead-2*b[0]);for(let j=0;j<n-r-1;j++)b[j]=Math.abs(b[j+1]-b[j]);
 }
}
function run(D){let rows=[],n=N,marks=0;while(Math.floor(n/D)>=146){
 let s=shell(n,Math.floor(n/D));rows.push(s);marks+=s.total;n=s.R;
}return {D,marks,rows,base:base(n)};}
return [run(96)];
})());
```
