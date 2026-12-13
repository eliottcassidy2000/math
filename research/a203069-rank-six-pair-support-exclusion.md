# Perfect A203069 seams: rank six excluded through 8,388,608 rows

I independently reproduced the [two rank-five kernels at width 2,097,152](https://github.com/eliottcassidy2000/abstract-structures/blob/a1bc5e41b22b0092bfdf047cdc51fe3f79ccd94c/matrix-tournament/a203069-first-perfect-rank-five-seam.md) using a pair-support filter. At widths 4,194,304 and 8,388,608 the same exact search excludes rank six. Thus the first rank-six width, if it exists, is at least **16,777,216**. The known general construction guarantees eventual existence; no claim is made that the very next width works. The original 64-row optimum is still 224.

## A support filter independent of affine bases

Let G be the good odd masks on this width, retained by exact primality testing of their possible sums d+2+2a over submasks a of (q−1) XOR d. A parity-crossing rank-r seam is equivalent to an affine (r−1)-flat A of good odd masks. For every nonzero direction w of A, translation by w partitions the whole flat into 2^(r−2) disjoint unordered good pairs. Thus a direction appearing in fewer pairs cannot occur anywhere in such a seam.

In an affine extension A→A∪(A XOR w), first require the translation direction, and then every new point relative to the fixed minimum base point, to pass that support filter. These necessary tests never remove a prefix of a true witness when its minimum is held fixed. Conversely the acceptance check still verifies literal membership in G for each point; the pair filter is not used as sufficient evidence. Enumerating all binary affine extensions with the original minimum and the least point in the new coset exhausts all possibilities. The counts in the intermediate columns are **filtered prefixes**, not counts of all kernels of smaller ranks.

| Width | Target rank | Good odd masks | Filtered 2-point sets | Filtered 4-point sets | Filtered 8-point sets | Filtered 16-point sets | Target kernels |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 524,288 | 5 | 467 | 22,808 | 18,779 | 368 | 0 | 0 |
| 1,048,576 | 5 | 637 | 50,127 | 50,611 | 801 | 0 | 0 |
| 2,097,152 | 5 | 913 | 120,007 | 159,816 | 2,496 | 2 | 2 |
| 4,194,304 | 6 | 1,157 | 72,651 | 63,654 | 1,489 | 0 | 0 |
| 8,388,608 | 6 | 1,564 | 164,294 | 180,278 | 3,278 | 4 | 0 |

At and below the first rank-five width there cannot be a rank-six seam: at smaller widths there are no rank-five seams, and a rank-six kernel contains 62 rank-five parity-crossing subkernels: its odd affine 5-flat has 31 directions for an affine hyperplane, with two cosets per direction. Equivalently, the nontrivial directions of a hyperplane can be chosen in 31 ways with two affine cosets each. This count concerns subkernels contained in one rank-six witness.

## A general rank-versus-reach obstruction

If natural reach is B and h=1+floor(log₂ B), every available odd word uses only h low bits. Remove parity bit zero from an odd affine flat of dimension r−1 and take an information set of r−1 coordinates: the affine map on those coordinates is bijective. It has one word zero on that whole set. In the original coordinates that odd word has weight at most h−r+1. The [prime-digit lower bound](https://github.com/eliottcassidy2000/math/commit/fc186f739eae4f4e042ede0e9fb329042bd96f31) forces each good word to have weight at least (c(n+1)−1)/2 for an absolute c>0 when q=2^n grows. Consequently any perfect rank-r seam satisfies
```
1+floor(log₂ B) ≥ r−1 + (c(n+1)−1)/2.
```
For restricted A203069 positions replace B by positional reach plus 16. Combine with the separate [least-prime lower bound](https://github.com/eliottcassidy2000/math/commit/3a73f3e4e0557af8661aeac761eaa8b8ce7db575) for small ranks. The rank bound is a coupling, not a claim that either lower bound is sharp.

## Exact replay

```js
function scan(q,rank){
 const P=new Uint8Array(2*q+1);for(let p=2;p*p<P.length;p++)if(!P[p])for(let j=p*p;j<P.length;j+=p)P[j]=1;
 const G=[], good=new Uint8Array(q);
 for(let d=1;d<q;d+=2){const f=(q-1)^d;let x=f;for(;;){if(!P[d+2+2*x])break;if(!x){G.push(d);good[d]=1;break;}x=(x-1)&f;}}
 const cutoff=2**(rank-2), support=new Uint32Array(q);
 for(let i=0;i<G.length;i++)for(let j=0;j<i;j++)support[G[i]^G[j]]++;
 const steps=G.map(a=>G.filter(b=>b>a&&support[a^b]>=cutoff));
 let C=G.map((x,i)=>[i,[x]]),counts=[];
 for(let dim=0;C.length;dim++){
  counts.push(C.length); if(dim+1>=rank)return {q,good:G.length,counts,found:C.map(x=>x[1])};
  const N=new Map();
  for(const [gi,A] of C)for(const t of steps[gi]){
   const base=A[0];if(A.includes(t))continue;
   const B=[];const w=t^base;let ok=true;
   for(const a of A){const b=a^w;if(b<t||!good[b]||support[b^base]<cutoff){ok=false;break;}B.push(b);}
   if(!ok)continue;
   const M=A.concat(B).sort((a,b)=>a-b), key=M.join(',');
   if(!N.has(key))N.set(key,[gi,M]);
  } C=[...N.values()];
 }
 return {q,good:G.length,counts,found:[]};
}
const cases=[[524288,5,467,0],[1048576,5,637,0],[2097152,5,913,2],[4194304,6,1157,0],[8388608,6,1564,0]];
for(const [q,r,g,n] of cases){
 const out=scan(q,r);
 if(out.good!==g||out.found.length!==n)throw Error("census mismatch");
 console.log(out);
}
```
