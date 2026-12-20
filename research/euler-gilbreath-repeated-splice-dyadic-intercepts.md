# Repeated admissible splices retain positive intercepts on dyadic rows

[The one-spike construction](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md) gives a nonbinary intercept at depth 64 even after the large-gap coefficient cancels. Repeating the same admissible block yields finite examples at depths 128 through 8192 with the same property. These have many marked large gaps, not one; they test an attempted repair based only on canceling all interior spikes at a dyadic row.

Use the same B of length 32 and sum 96 as in the source. For k=2,4,8,…,256, concatenate k copies of B, separated by the same H, and keep the first 32k+1 raw gaps. The marked spike sites 32,65,… are all strictly interior (the final site is an ordinary gap). At apex depth d=32k, a power of two, the Pascal coefficient of every marked spike is zero. This means the affine slope with respect to the **common parameter H** is zero on the final regime. It does not say the intercept is zero.

In fact the exact intercepts at depths 64,128,256,512,1024,2048,4096,8192 are

    13, 12, 11, 8, 34, 7, 6, 3.

To ensure **all-wheel admissibility** simultaneously for any fixed k, write M=96+H, S the 33 half-offsets of B, and impose M≡0 at every odd prime ≤33k. For each such prime the union of marked offsets is contained in the one set S, translated now by zero. S omits a residue at every odd prime: the source checks the primes through its size, and larger primes cannot be covered. Primes >33k cannot be covered by the ≤33k marks. The original offsets are twice these half-offsets so they omit residue 1 at prime 2. Arbitrarily large H exist, and can meet the affine threshold. These are actual admissible finite patterns, not observed consecutive-prime examples and not a statement that the list remains nonbinary at every dyadic depth.

Exact integer replay:
```js
const B=[..."15451321233421534332435154353132"].map(Number);
function fold(A){
 const a=new Int8Array(A.length),b=Int32Array.from(A,(x,i)=>(a[i]=x===null?1:0,x??0));
 let h=0;
 for(let n=A.length;n>1;n--)for(let i=0;i<n-1;i++){
  if(a[i]===a[i+1]){a[i]=0;b[i]=Math.abs(b[i]-b[i+1]);}
  else{b[i]=a[i]?b[i]-b[i+1]:b[i+1]-b[i];a[i]=1;h=Math.max(h,-b[i]);}
 }
 return [a[0],b[0],h];
}
const S=[0];for(const x of B)S.push(S.at(-1)+x);
for(const p of [3,5,7,11,13,17,19,23,29,31])if(new Set(S.map(s=>s%p)).size===p)throw Error(p);
const out=[];
for(let k=2;k<=256;k*=2){
 const A=Array(k).fill(B).flatMap((b,i)=>i?[null,...b]:b).slice(0,32*k+1);
 out.push(fold(A));
}
if(JSON.stringify(out)!=="[[0,13,49],[0,12,95],[0,11,192],[0,8,430],[0,34,1161],[0,7,2278],[0,6,4408],[0,3,8859]]")throw Error(out);
```

The cancellation rule is valid for several marked spikes sharing one H: every intermediate slope is 0 or 1, because unequal slopes leave coefficient one and equal slopes leave zero. Their supports follow the same Rule 90 parity triangle as a binary input with all spike locations marked. The intercept experiences subtraction at a mixed comparison and a genuine absolute difference at an equal-slope comparison. The exact seam argument for a single marked ancestor therefore cannot be applied automatically to a bank of distinct marked ancestors. The example only disproves the proposed stronger cooling rule on sparse large-gap admissible words; it is not a counterexample to the prime-2 wall.
