# The fixed endpoint is redundant in the full-prime single-erasure model

The [marked-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/c09d515c68a6b6a71260a8fc430d65c16f1432e7/research/gilbreath-eight-million-one-erased-prime-fixed-endpoint.md) proves row 174 for the 8,388,608-gap coarse tape after deleting one whole prime test from the full panel. Its endpoint need not be supplied: a simple forward scan forces 148,948,157 even in the **larger** model that permits every odd prime power simultaneously, with no requirement of a shared base prime.

For the scan allow all odd primes and all odd powers p^k for k≥2. The raw band labels are the only gap data presented to the forward transitions. Every possible step is positive. Its absolute position is therefore at most the initial prime plus twice the sum of the high endpoints of the bands, which here is 164,310,829. Sieve odd positions through 180,000,000 and code each as prime, proper prime power, or other composite. The scan has peak **two** possible endpoints; exactly 327,015 layers have two and the longest consecutive such run is two. The last seven positions are all forced; in particular the final layer is a singleton.

Consequently for each individual deleted prime p the final position is forced (its language is a subset of this union-of-powers supermodel). Apply the fixed-endpoint theorem **in the original single-base model**, not in the larger one. This proves the whole finite row 174 without a marked endpoint or exact raw reads. No sparse robust test bank is claimed. One can take a finite full panel consisting of all odd primes up to 164,310,829, since a composite candidate cannot have any larger factor.

## Replay
```js
const N=8388608,W=180000000,S=new Uint8Array((W>>1)+1),P=new Uint32Array(N+1);
let count=0;
for(let q=3;q<W;q+=2)if(!S[q>>1]){
 if(count<=N)P[count++]=q;
 if(q*q<W)for(let j=q*q;j<W;j+=2*q)S[j>>1]=1;
}
if(count!==N+1)throw Error("sieve");
for(let q=3;q*q<W;q+=2)if(!S[q>>1])
 for(let j=q*q;j<W;j*=q)S[j>>1]=2;
let A=[0],Z=[],max=0,nMulti=0,run=0,maxrun=0,U=3;
for(let i=0;i<N;i++){
 const p=P[i+1],h=(p-P[i])/2,l=h<3?h:3+4*((h-3)>>2)+((h-3)&1);
 const d=h<3?0:h===l?1:-1;
 U+=2*(h+2*Math.max(0,d));Z.length=0;
 for(let u of A)for(let v=u+Math.min(d,0);v<=u+Math.max(d,0);v++){
  if(v===Z.at(-1))continue;
  const j=p+4*v;if(j<3||j>=W)throw Error("outside range");
  if(S[j>>1]!==1)Z.push(v);
 }
 [A,Z]=[Z,A];
 max=Math.max(max,A.length);nMulti+=+(A.length>1);
 run=A.length>1?run+1:0;maxrun=Math.max(maxrun,run);
}
if(U!==164310829||P[N]!==148948157||A.join()!=="0"||
   max!==2||maxrun!==2||nMulti!==327015)throw Error("forward census");
```
Relative states in the code are offsets measured in units of four from a reference position; that reference is fixture data for generating bands and labelling states, not a position read. This is equivalent to pushing every absolute candidate plus each band increment. It proves the endpoint from coarse data even after enlarging the allowed local arithmetic alphabet.
