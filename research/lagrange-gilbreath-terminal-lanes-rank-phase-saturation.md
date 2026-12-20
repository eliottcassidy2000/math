# Actual-prime terminal lanes: rank phase does not save a named read

The [terminal-bank Euler-lift card](https://github.com/eliottcassidy2000/abstract-structures/blob/2309c9cf97bd3f899a2e28f17ca64c780a193ce7/abstract-concepts/gilbreath-terminal-bank-exact-replay-period.md) gives a synthetic period test via lane parities. Here is a finite actual-prime answer to a separate readout question: knowing the starting prime's rank modulo 8 does not reduce the worst-case number of lane bits needed to detect a nonzero parity vector. Even adding that prime's value modulo 16 does not help.

Let p_i denote the i-th prime with p_1=2, b_i=(p_i−1)/2 mod 2 for i≥2, n=8, L=32. Let e_i=b_i XOR b_(i+8). The lane parity at offset j is the XOR of four e's at i+j,i+j+8,i+j+16,i+j+24. Exactly, this telescopes to b_(i+j) XOR b_(i+j+32). This is a length-40 window of consecutive primes, not a claim that the observed endpoint word is an Euler tour. The test is deliberately unrestricted within actual prime windows; imposing a further coarse observation may change the answer.

| Mark known at the start | First start by which every mark has zero and all eight unit words | First start by which every mark has all 256 words |
|---|---:|---:|
| rank modulo 8 | 121327 | 159833 |
| rank modulo 8 and p_i modulo 8 | 488153 | 1364491 |
| rank modulo 8 and p_i modulo 16 | 1601849 | 2460151 |

These are thresholds for windows ordered by their starting prime. The last completed window ends at 2460659. At a fixed mark the all-zero transcript can be realized by the zero word; any unqueried lane could instead be the sole odd lane, so eight named reads are necessary even adaptively for zero-versus-nonzero. Full coverage further rules out fewer than eight adaptive XOR checks: on the zero transcript their linear kernel contains a nonzero word, and that word has a real witness at the same mark. Eight reads always suffice. This says nothing about an algorithm also given the whole prime index, the actual endpoint magnitudes, or arbitrary nonlinear queries. It does not prove recurrence at arbitrarily large ranks or constrain the infinite Gilbreath wall.

Independently, the [rank-only singleton check](https://github.com/eliottcassidy2000/abstract-structures/blob/ffaa2697ef562a8b6edbab700d07dddf2c987669/concepts/exact-vs-noisy-traces/gilbreath-actual-prime-rank-marked-singleton-lanes.md) reports the same witness cutoff by its *last* prime, 121721. It also checks n=4 and records a partial n=16 census. The joint marks and full 256-word census above address a different question.

## Exact replay

The sieve enumerates all primes up to 3 million; every accepted record is a complete 40-prime window. Bits are ordered by lane j, low bit first. Both versions check the four-term telescope against the endpoint difference.

```js
const all = function(max=1000000){
 const S=new Uint8Array(max+1);
 for(let d=2;d*d<=max;d++)if(!S[d])for(let x=d*d;x<=max;x+=d)S[x]=1;
 const P=[];for(let i=3;i<=max;i+=2)if(!S[i])P.push(i);
 let out=[];
 for(const marks of [8,32,64]){
  const seen=new Uint32Array(marks*256);let misses=seen.length,complete=null;
  for(let i=0;i+39<P.length;i++){
   const rank=i+2;
   let v=0;for(let j=0;j<8;j++){let k=0;for(let t=0;t<4;t++)k^=((P[i+j+8*t]^P[i+j+8*(t+1)])>>1)&1;
     if(k!==(((P[i+j]^P[i+j+32])>>1)&1))throw Error("telescoping");
     v|=k<<j;
   }
   const c=marks===8?rank%8:marks===32?4*(rank%8)+((P[i]%8)>>1):8*(rank%8)+((P[i]%16)>>1);
   if(!seen[c*256+v]){
    seen[c*256+v]=P[i];
    if(--misses===0){complete={start:P[i],end:P[i+39],rank,mask:v,cell:c};break;}
   }
  }
  out.push({marks,misses,complete});
 }
 return out;
};
const unit = function(max=1000000){
 const S=new Uint8Array(max+1);
 for(let d=2;d*d<=max;d++)if(!S[d])for(let x=d*d;x<=max;x+=d)S[x]=1;
 const P=[];for(let i=3;i<=max;i+=2)if(!S[i])P.push(i);
 let out=[];
 for(const marks of [8,32,64]){
  const seen=new Uint32Array(marks*9);let misses=seen.length,complete=null;
  for(let i=0;i+39<P.length;i++){
   const rank=i+2;
   let v=0;for(let j=0;j<8;j++){let k=0;for(let t=0;t<4;t++)k^=((P[i+j+8*t]^P[i+j+8*(t+1)])>>1)&1;
     if(k!==(((P[i+j]^P[i+j+32])>>1)&1))throw Error("telescoping");
     v|=k<<j;
   }
   const c=marks===8?rank%8:marks===32?4*(rank%8)+((P[i]%8)>>1):8*(rank%8)+((P[i]%16)>>1);
   if(v && (v&(v-1))) continue;
   const id=v?32-Math.clz32(v):0;
   if(!seen[c*9+id]){
    seen[c*9+id]=P[i];
    if(--misses===0){complete={start:P[i],end:P[i+39],rank,mask:v,cell:c};break;}
   }
  }
  out.push({marks,misses,complete});
 }
 return out;
};
console.log(all(3000000), unit(3000000));
```
