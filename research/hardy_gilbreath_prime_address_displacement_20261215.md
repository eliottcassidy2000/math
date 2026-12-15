# Physical displacement margins for the Gilbreath sign code

Extend [Ramanujan's exact linear-time decoder](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md). At coordinate i in a consecutive odd-prime block, keeping the sign costs zero; flipping it costs half the distance from p_i to the nearest admissible integer of opposite residue mod 4. Admissibility can mean strict coprimality to a wheel, or actual odd primality. Feed these costs into the decoder instead of unit Hamming costs. The answer is exact for independent addressed replacements: choose a nearest representative independently for each target sign. It gives a lower bound if order, distinctness or gap caps must also be preserved. It is not a bound for insertions and deletions with free reindexing.

Minima over the first 20,000 odd-prime starts, listed for target parities 0 then 1 and normalized to half-units of displacement:

| m=depth+1, window size | Sign Hamming | Wheel through 5 | Wheel through 13 | Wheel through 29 | Actual primes independently |
|---|---|---|---|---|---|
| 27, 64 | 7,7 | 7,7 | 9,9 | 9,11 | 13,16 |
| 128, 512 | 130,134 | 173,165 | 238,239 | 288,282 | 401,387 |
| 257, 1024 | 287,288 | 376,378 | 517,516 | 612,618 | 783,823 |

Thus the 64-address physical prime displacement floor is **26 or 32** in ordinary units (first minimizing starts 48,989 and 49,019). The strict wheel allows an exception for primes equal to wheel factors when used as a relaxation of actual primality; the prime column has no wheel exclusion. The computed prime nearest-distance search verifies its radius against the sieve boundary. Next: enforce order where nearest candidate sets overlap. These finite distances do not avoid the [sparse splice obstruction](https://github.com/eliottcassidy2000/math/blob/330e54cc4623886d52d0d33485cf38d725a75e41/research/gilbreath_sparse_wheel_splices_capped_gap_barrier_20261215.md), prove Cramér-scale prime gaps or decide the actual wall.

```js
const N=300000,S=new Uint8Array(N+1),P=[];
for(let p=2;p<=N;p++)if(!S[p]){if(p>2)P.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}
function dist(C,m){
 if(!m){let out=0;for(let j=0;j<C.length;j+=2)out+=C[j];return out;}
 if(m*2===C.length){let out=0;for(let j=0;j<C.length;j+=2)out+=Math.min(C[j],C[j+1]);return out;}
 const q=C.length/2;
 for(let j=0;j<q;j+=2){const a=C[j],b=C[j+1],c=C[j+q],d=C[j+q+1];
 if(m*2<=q){C[j]=a+c;C[j+1]=b+d;}else{C[j]=Math.min(a+c,b+d);C[j+1]=Math.min(a+d,b+c);}
 }return dist(C.subarray(0,q),Math.min(m,q/2)===m?m:m-q/2);
}
const wheels=[[3,5],[3,5,7,11,13],[3,5,7,11,13,17,19,23,29]];
function cost(p, mode){
 for(let h=1;;h+=2){
   if(mode==='prime'){if((p-2*h>=3&&!S[p-2*h])||(p+2*h<=N&&!S[p+2*h])){if(p+2*h>N)throw Error('sieve too short');return h;}}
   else if(wheels[mode].every(q=>(p+2*h)%q!==0)||(p-2*h>=3&&wheels[mode].every(q=>(p-2*h)%q!==0)))return h;
 }
}
for(const mode of [0,1,2,'prime']){
 const w=P.slice(0,21024).map(p=>cost(p,mode));
 for(const [m,n] of [[27,64],[128,512],[257,1024]]){
  let Q=1;while(Q<=m)Q*=2;
  const best=[Infinity,Infinity],where=[-1,-1]; const C=new Float64Array(Q*2);
  for(let k=0;k<20000;k++)for(let c=0;c<2;c++){
   C.fill(0);for(let j=0;j<n;j++){let b=(P[k+j]>>1&1)^(c&&((j&m)===m));C[2*(j%Q)+(b^1)]+=w[k+j];}
   const x=dist(C,m);if(x<best[c]){best[c]=x;where[c]=k;}
  }
  text({mode,m,n,best,where:where.map(k=>P[k])});
 }
}
```
