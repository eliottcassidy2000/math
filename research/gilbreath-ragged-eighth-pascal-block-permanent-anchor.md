# Do not discard the last partial Pascal block

The actual prime prefix through **1,742,539** forces at least **39,940 odd half-gap drivers on every later right edge**, up from 39,821 in the [seven-whole-block calculation](https://github.com/eliottcassidy2000/math/blob/e41b0f1a1160f4bb123c8d9e387f634159504cad/research/hardy-gilbreath-multiblock-pascal-tail-mass.md), without adding a prime. At depth **98,304** or later the guaranteed count rises from 7,924 to **8,019**. Every earlier driver of height at most **8,020** passes the tail-mass comparison. The lower bound on the rooted ceiling rises to **39,941**, not an upper bound on the actual next prime gap. These guarantees hold after arbitrary positive half-gap completions.

The [three-block syndrome result](https://github.com/eliottcassidy2000/math/blob/cd24833619921bb9d1ea7a05a71343a2cf4db0b0/research/gilbreath-three-block-exact-pascal-syndrome-73087.md) correctly keeps the high phase shared across all low lanes. The atlas principle of [retaining the coupled address instead of only marginal data](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/full-conductor-cut-to-curried-read-width.md) suggests retaining the partially observed high row in that same frame.

## Why a ragged block gives named constraints

Use the same notation as the seven-block proof: lane u is a transformed low address, adjacent complete P-blocks start at qP with P a power of two, and s is their offset in the reversed anchor. An anchor of length 8P−1 gives seven complete aligned blocks followed by a prefix of length r=P−1−s in the eighth block. At low address u<r the inverse low Pascal sum reads only submasks of u, all at most u. Hence that eighth, partially known block gives a **genuine eighth syndrome bit in just those lanes**. No prefix fill assumption is being imposed. The lanes u≥r still have only seven bits.

Build the seven-bit and eight-bit column cost tables by the same one-boundary split modulo eight. For a fixed offset and a fixed shared phase h=q mod 8, sum the eight-bit cost over u<r and the seven-bit cost elsewhere. Then take the minimum over s,h. The two tables are not independently minimized; they describe the same q. As before, to bound the tail at depth kP, allow the columns with high index less than k for free. A zero-fill is used in the replay only to slide a padded array; the fake eighth bits are discarded whenever u≥r. This cannot double-count a driver because lanes partition the depth indices.

| Inclusive depth | Previous seven blocks | With the partial eighth block |
|---:|---:|---:|
| 0 | 39,821 | 39,940 |
| 16,384 | 34,447 | 34,611 |
| 32,768 | 29,353 | 29,491 |
| 49,152 | 24,251 | 24,363 |
| 65,536 | 18,124 | 18,263 |
| 81,920 | 12,081 | 12,179 |
| 98,304 | 7,924 | 8,019 |

The smaller anchor through prime 386,117 gives 9,941 total and 1,969 at depth 24,576, versus 9,892 and 1,924 without the partial block. On the unchanged larger anchor through **3,681,149**, the seven-block total of 79,769 rises to **80,067**, and the tail at depth 196,608 or later rises from 16,007 to **16,135**. Later/hotter drivers and the true next-gap bound remain open.

## Exact replay
```js

function partial(P,limit){
 const sieve=new Uint8Array(limit+1),p=[];
 for(let t=2;t*t<=limit;t++)if(!sieve[t])for(let i=t*t;i<=limit;i+=t)sieve[i]=1;
 for(let t=3;t<=limit&&p.length<8*P;t+=2)if(!sieve[t])p.push(t);
 if(p.length!==8*P)throw Error("raise sieve");
 const g=p.slice(1).map((x,i)=>((x-p[i])/2)&1).reverse();
 function cost(J){
 const Q=8,nstates=1<<J,C=[];
 for(let h=0;h<Q;h++){
   const left=(1<<Math.min(J,Q-h))-1,right=(nstates-1)^left;
   const pats=Array.from({length:Q},(_,v)=>{
     let x=0;for(let i=0;i<J;i++)if((((h+i)%Q)&v)===v)x|=1<<i;return x;
   });
   C.push(Array.from({length:Q+1},(_,skip)=>{
     let d=new Uint8Array(nstates).fill(100);d[0]=0;
     const opts=[...new Set([...pats,...pats.map(u=>u&left),...pats.map(u=>u&right)])];
     for(const u of opts){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],1+e[i^u]);}
     for(const u of pats.slice(0,skip)){const e=d.slice();for(let i=0;i<nstates;i++)d[i]=Math.min(e[i],e[i^u]);}
     return d;
   }));
 }
 return C;
 }
 const C7=cost(7),C8=cost(8);
 function st(s){const b=new Uint8Array(P);for(let j=0;j<8;j++)for(let i=0;i<P;i++)b[i]|=(g[s+j*P+i]??0)<<j;
   for(let k=1;k<P;k*=2)for(let i=0;i<P;i++)if(i&k)b[i]^=b[i-k];return b;}
 const A=st(0), z=Array.from({length:9},()=>[Infinity,0,0]);
 const H=new Uint32Array(128),I=new Uint32Array(256),W=new Uint32Array(A.buffer);
 for(let s=0;s<P;s++){
   const r=P-1-s;
   H.fill(0);I.fill(0);
   for(let i=0;i<r;i++)I[A[i]]++;
   for(let i=r;i<P;i++)H[A[i]&127]++;
   if(s%4093===0||s===P-1){const b=st(s);if(b.some((v,i)=>v!==A[i]))throw Error("bad slide "+s);}
   for(let h=0;h<8;h++)for(let k=0;k<=8;k++){
     const d=C7[h][k],e=C8[h][k];let w=0;
     for(let i=1;i<128;i++)w+=d[i]*H[i];
     for(let i=1;i<256;i++)w+=e[i]*I[i];
     if(w<z[k][0])z[k]=[w,s,h];
   }
   if(s===P-1)break;
   let hi=A[P-1];for(let j=0;j<8;j++)hi^=((g[s+j*P]??0)^(g[s+(j+1)*P]??0))<<j;
   for(let i=0;i<W.length-1;i++)W[i]^=(W[i]>>>8)|(W[i+1]<<24);
   const i=W.length-1;W[i]=((W[i]^(W[i]>>>8))&0x00ffffff)|(hi<<24);
 }
 return {P,prime:p.at(-1),z:z.map(a=>a[0])};
}

for(const [P,L,q,expected] of [
 [4096,500000,386117,[9941,8584,7313,6069,4517,3032,1969,0,0]],
 [16384,1800000,1742539,[39940,34611,29491,24363,18263,12179,8019,0,0]],
 [32768,4000000,3681149,[80067,69221,59061,48744,36527,24437,16135,0,0]]
]){
 const r=partial(P,L);
 if(r.prime!==q||r.z.join()!==expected.join())throw Error(JSON.stringify(r));
}
```
