# A million-prefix eight-append Pascal rectangle from a single rolling parity bank

The [all-layer phase theorem](https://github.com/eliottcassidy2000/math/blob/84e1725f5210fa76e3d160ce8b5b56ecb39a0927/research/shannon-gilbreath-all-pascal-phase-minplus-32-step-rectangles.md) previously certified 32 appends on a 130-prefix sample. Here we cover **every prefix among the first 1,048,576 appends from 3 having at least 2,208 half-gaps**, i.e. 1,046,369 actual prefixes. Each allows all 81^8 ordered sequences of eight positive hypothetical half-gaps from 1 through81. Earlier primes are fixed; initial leading wall and binary row146 are inherited from the exact one-million audit. The old maximum half-gap and hence maximum old driver is77.

Instead of explicitly integrating each original word k times, use the actual future parity edge after k actual appends as a particular solution of Δ^k q=p. Any other hypothetical k-append parity edge differs by one of the same homogeneous Pascal phases, independently of which actual parity extension was used as a reference. The scan can therefore serve eight different original prefixes at once. Actual future primes are only a convenient way of selecting an affine representative; the min over phases makes the conclusion uniform over hypothetical histories and there is no assumed future agreement.

Take the deterministic horizons h_k=160+256k, k=0,...,8. The guaranteed all-phase counts in the eight intervals, minimized over the complete panel, are
```
[89,89,90,88,82,84,80,84]
```
The respective first minimizing prefixes [zero-based index, prime] are
```
[[541926,8034589],[203840,2806987],[86934,1116641],[107547,1406429],[621571,9306313],[651427,9786923],[659238,9913133],[57947,718919]]
```
All minima are at least80, so G=81 is admissible by the moving-horizon induction. The value 80 is attained, so this scan with the **same predetermined windows** cannot certify G=82 by the same criterion. This does not exclude other windows or stronger bounds. The first 2207 appends are outside this eight-append claim; for the remainder there is no sampling. The initial binary horizon is still empirical and uniform only across the first million.

At all eight minimizing prefixes I independently recomputed the original edge's raw-parity Pascal zeta transform and k-fold zero-entry integral and got identical counts. This checks that the actual-future-reference rolling transport correctly preserves the affine phase fiber.

## Replay

Use 32-site words. One new gap parity integrates an entire word with five XOR shifts and a carry from the preceding word. Each 256-site stage's counts on the eight residues are computed using byte unpacking into independent eight-bit lanes (maximum32 per lane), then collapsed to the smaller required period and the exact min-plus recursion. This counts the full panel without enumerating 2^k phase words or re-folding magnitude triangles.

```js
const Q=1<<20,N=18000000,K=8,H=160,W=256,D=H+K*W,WORDS=D/32;
const s=new Uint8Array(N+1),P=new Int32Array(Q+K+1);
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
let n=0;for(let i=3;n<P.length&&i<=N;i+=2)if(!s[i])P[n++]=i;
if(P[Q]!==16290089)throw Error("sieve");
const A=new Uint32Array(WORDS),lo=new Uint32Array(256),hi=new Uint32Array(256);
for(let z=0;z<256;z++)for(let t=0;t<4;t++){lo[z]|=((z>>t)&1)<<(8*t);hi[z]|=((z>>(t+4))&1)<<(8*t);}
const best=Array(K).fill(999999),bad=Array(K).fill(0),witness=Array(K).fill(null);
function getMin(a,b,k){
 let L=1;while(L<k)L*=2;const cnt=new Int32Array(8);
 let c=0,d=0;
 for(let i=a/32;i<b/32;i++){let w=A[i];c+=lo[w&255]+lo[(w>>>8)&255]+lo[(w>>>16)&255]+lo[w>>>24];d+=hi[w&255]+hi[(w>>>8)&255]+hi[(w>>>16)&255]+hi[w>>>24];}
 for(let t=0;t<4;t++){cnt[t]=(c>>>(8*t))&255;cnt[t+4]=(d>>>(8*t))&255;}
 let z=new Int32Array(L),o=new Int32Array(L);for(let t=0;t<8;t++)z[t%L]+=cnt[t];
 for(let t=0;t<L;t++)o[t]=(b-a)/L-z[t];
 let l=L;
 while(k!==0&&k!==l){let h=l>>1;
 if(k<=h){for(let t=0;t<h;t++){z[t]+=z[t+h];o[t]+=o[t+h];}}
 else{for(let t=0;t<h;t++){let x=z[t],y=o[t],u=z[t+h],v=o[t+h];z[t]=Math.min(x+u,y+v);o[t]=Math.min(x+v,y+u);}k-=h;}
 l=h;
 }
 let m=0;for(let t=0;t<l;t++)m+=k===0?z[t]:Math.min(z[t],o[t]);return m;
}
for(let j=0;j<Q+K-1;j++){
 let carry=((P[j+1]-P[j])/2)&1;
 for(let t=0;t<WORDS;t++){let z=A[t];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;A[t]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 for(let k=0;k<K;k++)if(j-k>=D-1&&j-k<Q){let m=getMin(H+k*W,H+(k+1)*W,k);if(m<best[k]){best[k]=m;witness[k]=[j-k,P[j-k+1]];}if(m<80)bad[k]++;}
}
if(best.join()!=="89,89,90,88,82,84,80,84"||bad.some(x=>x!==0))throw Error("frontier");
console.log(best,witness);

```

The next natural target is a rolling 32-append certificate using the same idea, with bit-sliced counters for period32. Neither finite scan implies a uniform first-hit horizon or recharge rate for the infinite prime tape.
