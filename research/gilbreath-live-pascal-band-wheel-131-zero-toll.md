# The live cap-16 parity obstruction survives the wheel through 131

[Euler's wheel threshold](https://github.com/eliottcassidy2000/math/blob/4e4ab0b56f21e5e49304a3d34ec8a11d90b06e70/research/euler-gilbreath-staircase-parity-wheel-first-threshold.md) asks whether a blocked parity history is actually a worst witness at a live band. At the actual prime prefix ending at **99,991**, with every future half-gap at most 16, the answer distinguishes rejecting a witness from increasing the minimum.

The [adaptive integer-debt test](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md) certifies 108 arbitrary appends. At stage t=108 the remaining original register is the 57 sites **[9533,9590)**, with incoming cap 15 (so the method wants 14 guaranteed ones). The unconditioned exact Pascal minimum is zero. Holding the bands from that test fixed:

* **Through 41, no wheel constraint improves any of the 109 tested tolls** (the 108 successful bands and the failed band). For each toll the same deterministic minimizing phase reconstruction still lifts to eligible integer positions.
* At 43 that reconstruction first loses its lift, and only on the failed band. But the zero-cost equation on its 57 sites has rank 57 among 108 phase bits. Another solution still gives **zero toll even with every odd prime through 131**. The rejected minimizer alone is therefore not evidence of an improved toll.
* We make no claim about wheel 137 or above, or about recomputing a new chain of earlier bands with stronger wheels. The lifted positions below are wheel-eligible, not certified consecutive primes.

Canonical failed-band witness (earliest appended parity first):
```
000000000000000000000000000000000000000000001001111101011100001110001100001110111110000110011100101000010101
```
Alternate zero-toll witness that lifts at 131:
```
001001011001011001000100100101111100011011111101111111011100001110101001101011011010010100001011011001111010
```

## Exact phase decoder and wheel replay

The low Pascal block pairing gives a deterministic witness by carrying the two candidate costs; ties select the zero bit of the eliminated coordinate. When t is at most the half-width, the selected masks on both halves coincide. Otherwise minimize over u at each pair after recovering their difference v; reconstruct (u,u XOR v). Apply the same Pascal transform to the resulting mask to recover its coefficient vector (the transform is an involution over F2). Reverse the first t coefficients to get the chronological appended parity history. The wheel test is exact existential reachability forward on increasing half-positions. It retains no artificial independence between different steps of a witness.

Use the functions primes, diagonal, and hybrid from the linked adaptive replay. The following code verifies the two claims and checks all fixed successful bands as well. At unsuccessful t=108 the call to hybrid does not return the band; its starting boundary is the endpoint of the last retained band. For the integer-debt receipt one can also return current `[start,L,up]` at the failed check in hybrid.

```js
function witness(a,b,t){
 const w=a.length;if(!t)return Array(w).fill(0);
 if(t===w)return a.map((x,j)=>+(b[j]<x));
 const n=w/2,c=[],d=[];
 if(t<=n){for(let j=0;j<n;j++){c.push(a[j]+a[j+n]);d.push(b[j]+b[j+n]);}const u=witness(c,d,t);return [...u,...u];}
 for(let j=0;j<n;j++){c.push(Math.min(a[j]+a[j+n],b[j]+b[j+n]));d.push(Math.min(a[j]+b[j+n],b[j]+a[j+n]));}
 const v=witness(c,d,t-n),u=v.map((x,j)=>+(b[j]+(x?a[j+n]:b[j+n])<a[j]+(x?b[j+n]:a[j+n])));
 return [...u,...u.map((x,j)=>x^v[j])];
}
function phase(a,b,t){
 const u=witness(a,b,t),v=u.slice();
 for(let j=1;j<v.length;j*=2)for(let i=0;i<v.length;i++)if(i&j)v[i]^=v[i^j];
 if(v.slice(t).some(Boolean))throw Error('coefs');return {history:v.slice(0,t).reverse(),cost:u.reduce((x,y,j)=>x+(y?b[j]:a[j]),0)};
}
function lifts(hist,H,x,P){
 let U=new Set([x]);for(const bit of hist){let R=new Set;for(const a of U)for(let d=bit?1:2;d<=H;d+=2){const y=a+d;if(P.every(p=>(2*y+1)%p))R.add(y);}U=R;if(!U.size)return false;}return true;
}
const [q,A]=diagonal(100000),H=16,R=hybrid(A,H),V=Uint8Array.from(A,a=>a&1);
if(q!==99991||R.h!==108||R.bands.at(-1)[1]!==9533||A.length!==9590)throw Error("bands");
const P=primes(131).slice(1),R41=P.filter(p=>p<=41),R43=P.filter(p=>p<=43);
const start=(q-1)/2;
for(let t=0;t<=108;t++){
 const [i,j]=R.bands[t]||[9533,9590],w=2**Math.ceil(Math.log2(Math.max(1,t)));
 const a=Array(w).fill(0),b=a.slice();
 for(let k=i;k<j;k++)(V[k]?a:b)[k&(w-1)]++;
 const z=phase(a,b,t);
 if(!lifts(z.history,H,start,R41)||lifts(z.history,H,start,R43)!==(t<108))throw Error("canonical phase "+t);
 if(t===108){
   const h="001001011001011001000100100101111100011011111101111111011100001110101001101011011010010100001011011001111010".split("").map(Number),u=h.slice().reverse();
   if(z.cost!==0||!lifts(h,H,start,P))throw Error("alternate lift");
   for(let k=i;k<j;k++){
     let c=V[k],r=k&(w-1);
     for(let s=0;s<t;s++)if((s&r)===s)c^=u[s];if(c)throw Error("positive alternate toll");
   }
   const piv=Array(t).fill(0n);let rank=0;
   for(let k=i;k<j;k++){
     let x=0n,r=k&(w-1);for(let s=0;s<t;s++)if((s&r)===s)x|=1n<<BigInt(s);
     for(let s=t-1;s>=0;s--)if(x&(1n<<BigInt(s))){if(piv[s])x^=piv[s];else{piv[s]=x;rank++;break;}}
   }
   if(rank!==57)throw Error("zero toll rank");
 }
 let u=0;for(let k=0;k<V.length;k++){const b=V[k];V[k]=u;u^=b;}
}
```

Archive connections: [Gauss's weighted shared-parent staircase](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) shows why a witness must retain the middle input; here parity coefficients must share one actual wheel path. [The all-prime marked collar](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) shows why rejecting one local maximizing address may leave a different global witness. [The BSD residue-phase span test](https://github.com/eliottcassidy2000/math/blob/0935c0f78df8fba6f9ce519c4d16afff2af7c27c/research/shannon-bsd-unramified-normal-phase-divided-power-lattice.md) motivates retaining the affine family of all minimizers instead of treating one representative as canonical mathematics.
