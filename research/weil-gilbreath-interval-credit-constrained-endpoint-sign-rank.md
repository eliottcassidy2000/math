# Shared endpoint signs give exact interval credit with affine screens

[Gauss's inactive-frequency compression](https://github.com/eliottcassidy2000/math/blob/d4af3c3a29f874d371a9e7586a6d478ffe349ec9/research/gauss-gilbreath-shared-face-exact-inactive-frequency-prefix.md) handles a prefix or single interval for an unrestricted affine correction. The same endpoint cancellation works with **linear screens on the correction** and a **weighted union of named intervals**. In that setting there may be no sparse legal frequency. Compress its observable signs instead.

Let G depend only on k named active bits of an m-bit address. Let affine corrections c+w·x range over an arbitrary affine subspace A of their m+1 coefficients. For b intervals I_l, with nonnegative constant weights a_l, maximize

    S(c,w) = Σ_l a_l Σ_(x∈I_l) (−1)^(G(x)+c+w·x).

Then the minimum weighted live count is (Σ_l a_l |I_l|−max S)/2. **The sign is not dropped**: c may be pinned or tied to other coefficients by the screens.

Fix the active frequency and either specify the least nonzero inactive bit j, or specify that all inactive bits vanish. Intersect these pins with A by Gaussian elimination. If j exists, every complete aligned block of width 2^(j+1) cancels separately within each interval. At most two incomplete blocks per interval remain. On each remaining block the higher inactive bits are constant. Their relevant output is one endpoint sign per named block, together with the effect of c. Combining repeated blocks, project the feasible coefficient coset onto that sign vector. It is an affine space computed by linear algebra. A representative of any vector in its image exists by construction; the sum of the corresponding signed endpoint coefficients is exactly S. Search only that affine image, whose rank is at most 2b, rather than all inactive choices. If the constant is free and uncoupled, one can factor out the common sign and use differences relative to the first block, reducing the rank bound to 2b−1. If no inactive bit is active in the correction, only the sign of c remains unknown after pinning w.

This yields at most 2^k(m−k+1) pins, each followed by a rank-adaptive search on the endpoint signs. One can evaluate each fragment by splitting into aligned faces, summing over its free active coordinates and factoring out the number of free inactive positions, as in Gauss's formula. Thus for fixed k and b the search is polynomial in address dimension, without assuming unrestricted corrections or coordinate reorderings. It applies to facing registers after binary certification; face compression over a union of intervals is not asserted when its downset hypothesis fails.

## Prime-derived example where the inactive bit matters

On the coarse prefix ending at prime 386,119, take the already certified binary block of size 16 at depth address 15,392 in the right diagonal. Its named bits are

    0,1,0,0,0,1,0,0,1,1,0,0,1,1,0,0.

The inactive address mask is 4. On the internal four-site interval [1,5) in this block, every active-only affine correction leaves at least one live hit. The unrestricted affine correction with frequency mask 6 attains zero. In particular, treating the inactive bit as absent would overstate a certification by one; a screen that really pins that frequency bit to zero restores the one-hit lower bound. The prime data specify the binary base register; affine perturbations are the stated readout model, not additional prime tapes. This example is not a proof that arbitrary prime-derived suffixes have a small active support.

The [coarse whole-row reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) justifies the binary block. The [shared-face read-budget note](https://github.com/eliottcassidy2000/math/blob/15b02aded0d040724bee393c13c69dcac3206245/research/weil-gilbreath-shared-face-deadline-optimal-linear-read.md) similarly takes a quotient by what cannot change the named observation, and [Shannon's convex-tension certificate](https://github.com/eliottcassidy2000/math/blob/fab5dbefa6b000746696259f39a98bec0da58f77/research/shannon-bsd-packed-convex-tension-circulation-certificate.md) likewise keeps a single shared witness in coupled intervals. The open Gilbreath step is supplying enough such binary addresses from actual consecutive primes at every needed depth.

## Replay

The exact sign-image algorithm agrees with exhaustive constrained frequency search in 1,300 weighted families (up to five intervals); the largest endpoint-image rank tested is five.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n}, p=x=>pop(x)&1;
function restrict(base,V,pins){
 V=V.slice();for(const [w,s] of pins){
  const i=V.findIndex(x=>p(x&w));
  if(i<0){if(p(base&w)!==s)return null;continue;}
  const g=V.splice(i,1)[0];if(p(base&w)!==s)base^=g;
  V=V.map(x=>p(x&w)?x^g:x);
 }
 return [base,V];
}
function compressed(n,D,g,I,base,V){
 const N=1<<n,active=[],inactive=[];
 for(let j=1;j<N;j<<=1)(j&D?active:inactive).push(j);
 let max=-Infinity,imgmax=0, trials=0;
 for(let w=0;w<N;w++)if((w&~D)===0)for(const j of [0,...inactive]){
  const pins=active.map(a=>[a,+(!!(w&a))]);for(const b of inactive)if(!j||b<=j)pins.push([b,+(b===j)]);
  const R=restrict(base,V,pins);if(!R)continue;
  const G=new Map(), block=j?j<<1:N;
  for(const [l,r,v] of I){
   const add=(u,z)=>{if(z<=u)return;const a=u&~(block-1);let k=0;for(let x=u;x<z;x++)k+=v*(1-2*(g[x]^p((w|j)&x)));G.set(a,(G.get(a)||0)+k);};
   if(!j){add(l,r);continue;}
   // Add the two partial blocks only, not twice when the interval fits in one.
   const a=l&~(block-1),b=(r-1)&~(block-1);
   if(a===b){if(l!==a||r!==a+block)add(l,r);}
   else{if(l!==a)add(l,a+block);if(r!==b+block)add(b,r);}
  }
  const Z=[...G].filter(([a,v])=>v), masks=Z.map(([a])=>N|(a&~D)),co=Z.map(([a,v])=>v);
  const vec=u=>masks.reduce((s,k,i)=>s|(p(u&k)<<i),0),P=new Map();
  for(let u of R[1]){let a=vec(u);for(let i=0;a;i++)if(a>>i&1){if(P.has(i))a^=P.get(i);else{P.set(i,a);break;}}}
  let states=[vec(R[0])];for(const a of P.values())states=states.concat(states.map(x=>x^a));
  imgmax=Math.max(imgmax,P.size);trials+=states.length;
  for(const a of states){let s=0;for(let i=0;i<co.length;i++)s+=((a>>i&1)?-1:1)*co[i];max=Math.max(max,s);}
 }
 return [max,imgmax,trials];
}
let seed=2127,tests=0,ranks=0;
const rnd=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0, (seed>>>8)%n);
for(let n=4;n<=8;n++)for(let t=0;t<260;t++){
 const N=1<<n,D=rnd(N),a=Array.from({length:N},()=>rnd(2)),g=a.map((_,x)=>a[x&D]),base=rnd(2*N),V=Array.from({length:1+t%8},()=>rnd(2*N));
 const I=[];for(let x=rnd(5);x<N&&I.length<5;){const y=Math.min(N,x+1+rnd(Math.max(2,N>>3)));I.push([x,y,1+rnd(4)]);x=y+1+rnd(8);}
 let words=[base];for(const v of V)words=words.concat(words.map(w=>w^v));
 let best=-Infinity;for(const w of words){let s=0;for(const [l,r,v] of I)for(let x=l;x<r;x++)s+=v*(1-2*(g[x]^p(w&(N|x))));best=Math.max(best,s);}
 const x=compressed(n,D,g,I,base,V);if(x[0]!==best)throw Error([n,t,x,best]);ranks=Math.max(ranks,x[1]);tests++;
}
console.log([tests,ranks]);
```

```js
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}

const {A}=encode(32768),g=A.slice(15392,15408);
if(g.join()!=="0,1,0,0,0,1,0,0,1,1,0,0,1,1,0,0"||g.some((b,i)=>b!==g[i^4]))throw Error("binary block");
let all=4,active=4;
for(let w=0;w<16;w++)for(let c=0;c<2;c++){
 let n=0;for(let x=1;x<5;x++){let b=w&x,s=c;for(;b;b&=b-1)s^=1;n+=g[x]^s;}
 all=Math.min(all,n);if(!(w&4))active=Math.min(active,n);
}
if(all!==0||active!==1)throw Error("screen");
```
