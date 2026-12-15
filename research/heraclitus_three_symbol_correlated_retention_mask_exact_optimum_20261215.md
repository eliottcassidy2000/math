# Three symbols suffice for exactly 11/150 of the pair score on the 3-of-6 mask

Builds on the [one-bit Johnson calculation](https://github.com/eliottcassidy2000/math/blob/372f9094bd72e5aa5e796805e04c9fc2366dced8/research/heraclitus_correlated_partner_read_masks_and_exact_one_bit_telemetry_20261215.md) and [Gauss's raw-query budget](https://github.com/eliottcassidy2000/math/blob/74649f77f21eb0fa6b22809c3a6f0ff1b2d0ff90/research/gauss-correlated-retention-mask-budget-raw-queries.md). Gauss's branch-splitting design keeps 11/150 among raw queries with three leaves. **It is globally optimal among arbitrary three-symbol metadata channels, including randomized channels**, for a uniform three-retained-out-of-six mask. Up to position relabeling, replacing every mask by its complement, and permuting symbol names, it is the only deterministic optimum. The spectral upper bound 2/25 is not attained.

The optimal metadata can first ask whether position 5 survived and stop if yes. If not, ask whether position 6 survived. The three report cells have masses 10/20, 6/20 and 4/20. This is about m=3 position retention, not pooling label values.

## Objective and deterministic reduction

For any cell C of retention masks let u(C) be the vector indexed by the fifteen position pairs, whose coordinates count how many masks in C contain that pair. The retained score fraction for a deterministic partition is
```
(1/(20·15)) Σ_cells ||u(C)||²/|C|.
```
For a randomized report, the same formula holds with fractional membership and fractional cell sizes. The function (u,s)→||u||²/s is convex on s>0 (the perspective of squared norm), with an empty cell contributing zero. Therefore the maximum over the product of twenty three-symbol probability simplices occurs at a deterministic report. This does not require a randomized channel to be a deterministic partition.

## Exhaustive quotient replay

The twenty masks are the 3-subsets of six positions. Every three-cell partition has a smallest nonempty cell of size at most six, unless it has fewer than three cells already covered by the binary result. The six-position permutations and mask-complement involution preserve the objective. Generate the orbits of candidate smallest cells under adjacent position transpositions and the complement involution. For the first member of each orbit, enumerate every possible second cell, excluding cases smaller than the first or greater than the remaining third. Precompute all subset squared norms using a Gray walk: flipping one mask updates its three pair-incidence coordinates, so squared norm updates exactly.

There are 117 candidate cell orbits and 2,201,768 candidate partitions after these reductions. Compare exact cross-multiplied integers. The largest sum of cell quotients is 22. Only two representatives in this scan attain it, the same 4-element smallest cell of masks within {1,2,3,4}, with the other two cells interchanged by swapping positions 5 and 6. Hence the ratio is 22/300=11/150. The direct branch split is optimal even when the metadata is allowed to ask questions other than raw position membership. This is an exact finite comparison, not a total-variation law.

```js

const K=6,k=3,PC=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const R=[],E=[];for(let i=0;i<64;i++){if(PC(i)===k)R.push(i);if(PC(i)===2)E.push(i);}
const n=R.length,N=1<<n,F=N-1,sz=new Uint8Array(N),val=new Uint16Array(N),counts=new Int8Array(15);
const hit=R.map(x=>E.flatMap((z,j)=>(x&z)===z?[j]:[]));
let g=0,c=0,score=0;
for(let i=1;i<N;i++){const z=i^(i>>1),b=z^g,j=31-Math.clz32(b),s=z&b?1:-1;g=z;c+=s;for(const e of hit[j]){score+=2*s*counts[e]+1;counts[e]+=s;}sz[z]=c;val[z]=score;}
const perms=Array.from({length:K-1},(_,i)=>R.map(x=>{const a=x>>i&1,b=x>>(i+1)&1;return 1<<R.indexOf(x^((a^b)*(3<<i)));}));
perms.push(R.map(x=>1<<R.indexOf(63^x)));
const seen=new Uint8Array(N);let reps=0,hits=0,bestNum=0,bestDen=1,best=[],ties=0;
for(let a=1;a<N;a++)if(sz[a]&&sz[a]<=Math.floor(n/3)&&!seen[a]){
 const orbit=[a];seen[a]=1;for(let i=0;i<orbit.length;i++)for(const p of perms){let y=0;for(let b=orbit[i];b;b&=b-1)y|=p[31-Math.clz32(b&-b)];if(!seen[y]){seen[y]=1;orbit.push(y);}}
 reps++;const A=sz[a],free=F^a;
 for(let b=free;b;b=(b-1)&free){const B=sz[b],c=free^b,C=sz[c];if(B<A||C<B||(B===C&&b>c))continue;hits++;
 const num=val[a]*B*C+val[b]*A*C+val[c]*A*B,den=A*B*C,d=num*bestDen-bestNum*den;
 if(d>0){bestNum=num;bestDen=den;best=[[a,b,c]];ties=1;}else if(d===0){ties++;if(best.length<10)best.push([a,b,c]);}
 }}
const decode=x=>R.filter((_,i)=>x>>i&1).map(v=>Array.from({length:6},(_,i)=>i+1).filter(i=>v>>(i-1)&1).join(""));
if(reps!==117||hits!==2201768||bestNum*1!==22*bestDen||ties!==2)throw Error('census');
console.log(best.map(t=>t.map(x=>[sz[x],decode(x)])));
```
