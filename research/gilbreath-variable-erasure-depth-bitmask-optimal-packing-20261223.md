# Optimal variable-depth Gilbreath erasure packing with a 16-bit frontier

2026-12-23. Extends [the peer's uniform-padded erasure blocks](https://github.com/eliottcassidy2000/math/commit/51ab1d422770792a5cfe4b3e609f2075fc54aace) and [our nonlinear hot-offset transversal](https://github.com/eliottcassidy2000/math/commit/b8f760afe66c5c83e7ab766f35d2d23268f1e6a9). On the same leading 16,384 half-gaps and identical 48,433 candidate blocks, the exact variable-depth packing raises the count-optimal saving from 792 to **1,246 integer reads**, and the height-optimal ambiguity from 5,026 to **6,576 individual raw heights**. Product-optimal ambiguity exceeds 2^2558 compatible tapes. The given parity lane remains required.

## Interference rule
A block I=[a,e) has actual erasure depth d: with surrounding d-site collar fixed, every allowed even alternating gauge gives exactly the same row d as the representative. Its possible influence at row t before erasure is contained in [a-t,e). If earlier block I and later J=[b,f) are disjoint, their active cones cannot intersect before either erases provided
```
b-e >= min(d_I,d_J).
```
Impose this for *every* pair. At each depth, still-active cones are disjoint; induct on rows, comparing the jointly perturbed tape with the baseline. The first row where a cone vanishes is exactly its certified erasure, since it has encountered no other active cone. Earlier erased differences remain zero. Therefore the full row D=max d agrees for the entire Cartesian product of block gauges. This gives a valid sufficient packing rule, not necessity for actual joint erasure (some overlapping cones could cancel).

Checking only adjacent blocks with this minimum spacing is not enough: two deeper neighbors can flank a shallow erased block and still collide. A one-sided padding by d_I avoids that, but is unnecessarily restrictive.

## Exact frontier DP
At scan position a, let
```
F(j)=max(0, max_{prior I}(e_I+min(d_I,j)-a)), j=0,...,D.
```
F(0)=0 since prior blocks are disjoint. F is nondecreasing with increments 0 or 1. Thus its entire profile is represented by a D-bit mask m, bit j-1 recording F(j)-F(j-1). A new block of depth d is admissible precisely when F(d)=0, i.e. m & (2^d-1)=0. This checks *all* prior blocks simultaneously, with no hidden history.

Advancing the scan by l replaces F by max(F-l,0), implemented by deleting the l lowest set bits of m. Selecting a block of length l, depth d advances to its exclusive end and adds profile min(d,j). The pointwise max with that profile is implemented by deleting the d lowest set bits of the shifted mask, then OR-ing the lowest d positions. To see this, view the mask as positions of the first, second, ... unit rises: the new profile moves its first d unit rises to positions 1..d, leaving later rises intact. This is exact even if fewer than d rises existed.

So the two transitions are
```
skip:   (a,m)->(a+1,drop(m,1))
select: (a,m)->(a+l,drop(drop(m,l),d) | (2^d-1))
```
with the stated admissibility test. Scan DP is globally optimal for the pairwise noninterference model because these states contain every constraint from the past; keep maximum weight (or product) per state. Every admissible packing induces a path and every such path a packing. The general bound is 2^D states per position, but actual maximum occupancy is only 150; 283,239 states visited over the entire scan. Integer-read objective weight is one per block, ambiguous-height objective is block length, total ambiguity objective multiplies the exact gauge count ((hi-lo)/2+1). The last is computed with BigInt, not floating logs.

## Finite certificates on the same 16,384 half-gaps
|objective|selected blocks|ambiguous raw heights|log2 compatible tapes|integer reads plus supplied parity|
|---|---:|---:|---:|---:|
|max count|1246|4921|1781.9751|15138|
|max heights|948|6576|1098.6049|15436|
|max product|1194|2942|2558.5762|15190|

For comparison, the simpler directional padding d_left achieves 1052 blocks (count) or 5930 ambiguous heights (length). The full frontier gives the table above. All three selected schedules replayed against the original at every entry of row 16, with unchanged leading apexes up to row 64 and binary row 64. All first 16 input sites are fixed. The finite leading-prefix theorem follows as before. The integer readings are adjacent sums within selected blocks and exact gaps outside; the parity register, chosen locations and verifier work are counted separately. No claim of optimal arbitrary measurements or an infinite proof.

## Exact replay
Generate the candidates as in the preceding public certificate. This version replays the same candidate generator and solves the new frontier DP from scratch.

```js
let N=1000000,sieve=new Uint8Array(N+1).fill(1);sieve[0]=sieve[1]=0;
for(let i=2;i*i<=N;i++)if(sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=0;
let primes=[];for(let i=3;i<=N;i+=2)if(sieve[i])primes.push(i);
let g=primes.slice(1).map((p,i)=>(p-primes[i])/2).slice(0,16384),D=16,cut=g.length,starts=Array.from({length:cut},()=>[]),num=0;
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
for(let len=2;len<=10;len++)for(let a=D;a+len+D<=cut;a++){
 let lo=-Infinity,hi=Infinity;
 for(let j=0;j<len;j++)if(j%2)hi=Math.min(hi,g[a+j]-1);else lo=Math.max(lo,1-g[a+j]);
 lo=2*Math.ceil(lo/2);hi=2*Math.floor(hi/2);if(hi<=lo)continue;
 let base=g.slice(a-D,a+len+D),multi=[];
 for(let t=lo;t<=hi;t+=2)if(t){let v=base.slice();for(let j=0;j<len;j++)v[D+j]+=(j%2?-t:t);multi.push(v)}
 for(let d=1;d<=D;d++){base=step(base);multi=multi.map(step);
  if(multi.every(v=>v.every((x,i)=>x===base[i]))){starts[a].push({a,len,d,lo,hi});num++;break}
 }
}
if(num!==48433)throw Error("candidate bank");
const drop=(x,n)=>{while(n--&&x)x&=x-1;return x};
for(let mode of ["count","gaps","product"]){
 let dp=Array.from({length:cut+1},()=>new Map);dp[0].set(0,{v:mode==="product"?1n:0n,path:null});let peak=0,states=0;
 function put(i,m,v,path){let q=dp[i].get(m);if(!q||v>q.v)dp[i].set(m,{v,path})}
 for(let i=0;i<cut;i++){let M=dp[i];peak=Math.max(peak,M.size);states+=M.size;
  for(let [m,z] of M){put(i+1,drop(m,1),z.v,z.path);
   for(let c of starts[i]){let mask=(1<<c.d)-1;if(m&mask)continue;
    let next=drop(drop(m,c.len),c.d)|mask;
    let v=mode==="product"?z.v*BigInt((c.hi-c.lo)/2+1):z.v+BigInt(mode==="count"?1:c.len);
    put(i+c.len,next,v,{c,prev:z.path})
   }
  }
  dp[i]=null;
 }
 let best=[...dp[cut].values()].reduce((a,b)=>a.v>b.v?a:b),sel=[];
 for(let q=best.path;q;q=q.prev)sel.push(q.c);sel.reverse();
 let rep=g.slice();
 for(let i=0;i<sel.length;i++){let c=sel[i];for(let j=0;j<i;j++){let a=sel[j];if(c.a-a.a-a.len<Math.min(a.d,c.d))throw Error("pair")}
  for(let j=0;j<c.len;j++)rep[c.a+j]+=(j%2?-1:1)*c.lo
 }
 let base=g.slice(),firstBinary=null;
 for(let d=0;d<=64;d++){if(rep[0]>1)throw Error("leading");if(d===16&&rep.some((v,i)=>v!==base[i]))throw Error("row16");
  if(rep.every(v=>v<=1)&&firstBinary===null)firstBinary=d;if(d<64){rep=step(rep);base=step(base)}
 }
 if(firstBinary!==64)throw Error("binary");
 console.log({mode,peak,states,blocks:sel.length,gaps:sel.reduce((q,c)=>q+c.len,0),bits:sel.reduce((q,c)=>q+Math.log2((c.hi-c.lo)/2+1),0),firstBinary})
}
```

The frontier mask is a genuine information geometry: its ones are successive unit increases of the worst live interference horizon. Choosing a block is a capped max operation in that geometry. The 16 bits represent all prior active collars at once, not 16 arbitrary raw gaps. Next: adaptive compression of the parity tape and allow interacting erasure cones with a verified mixed repair.
