# Radix-nine checkerboard: sharp dimension thresholds for one error plus one erasure

Continue the [two-axis mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/7b3687ca054bb64f19b0eb93c8810a304dad19ce/research/absolute_shtuka_canonical_checkerboard_exact_fault_banks_20261215.md) and [Fermat's higher-axis single-error result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/59f39f2ec227a5ab1c010a9294aeeb6948eb5ee5/notes/fermat-higher-rank-checkerboard-faults-20261215.md). Fix middle radix nine and a trusted first read identifying a checkerboard color. One erroneous returned translation and one flagged erasure require Hamming distance four. The exact minimum number N of further fixed reads is:

| Axis count d | N |
|---:|---:|
| 2 | 20 |
| 3 | 21 |
| 4–5 | 22 |
| 6–11 | 23 |
| 12–253 | 24 |
| 254 or more | strictly greater than 24 |

The last row is a sharp cutoff at 24, not the full budget above that cutoff.

Each axis partitions the usable query slots into eight real cut classes and possibly unused slots. The exact distance is the minimum of the size of the union of two adjacent cut classes in one axis, or of two arbitrary cut classes in distinct axes. The witnesses are even-color displacements by two along one axis or by one along each of two axes; any larger even-parity displacement has one of these two separating subsets. This is a returned-label test, not raw faults or a claim about the Lean source.

## Below 24 slots

For N<24 every axis has minimum cut size at least two: otherwise each of the eight cut classes of any other axis must have size at least three. Write N=16+t. An axis has at least 8−t two-slot cut classes, and any two such classes from different axes are disjoint. Consequently 2d(8−t)<=16+t, forcing t>=ceil(16(d−1)/(2d+1)). This gives the first four rows and forces 24 for d>=12. The included reproducible search constructs each optimal partition through d=11, with disjoint size-two classes and triples which neither repeat nor swallow a size-two class from another axis. The final verification checks all cross-axis unions, so the witness does not rely on the randomized search having any particular distribution.

## Exactly 24 slots

At 24, a singleton cut would force another axis to have eight disjoint triples using *all* slots, one of which would contain the singleton. Their union would have size three, impossible. An empty cut is likewise impossible. Let L count all two-slot cuts across the bank. They are pairwise disjoint. At least d−L axes have no two-slot cut and thus must partition into eight triples. No triple of such an axis can contain any of the L marked pairs. Each marked pair excludes 22 triples, and the excluded families are disjoint because the pairs are disjoint. Thus 8(d−L)<=2024−22L, or 8d<=2024−14L. This rules out d>=254 even with irregular cuts or unused slots in some axes. At d=253 it forces L=0 and hence a true triple resolution. Conversely [Baranyai's complete hypergraph factorization](https://www.sciencedirect.com/science/article/pii/0095895679900029) partitions all 2024 triples of 24 slots into 253 parallel classes, each of eight triples. Use any d classes. Different classes share no triple, hence all required cross-axis unions have at least four slots.

Archive transfers: [weighted graphic Pascal seams](https://github.com/eliottcassidy2000/abstract-structures/commit/db632d03e3ac8bb117218dae5e26a9612adbe1c1) suggest separating allowed query geometry from Hamming distance; [square-sum CRT witness capacity](https://github.com/eliottcassidy2000/abstract-structures/commit/0df9d47764157517cee89cdda43310f907087506) suggests charging how many physical marks a small mixed window can support; [two-anchor quotas](https://github.com/eliottcassidy2000/abstract-structures/commit/228aa4e59b6484a5715b12dc7af52c67379f5c18) suggest treating the low and high occupancies separately before merging.

## Reproducible exact witnesses below 24

```js
const replay=()=>{
let seed=826563;const rnd=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%n;
const g=8,out=[];
for(let d=2;d<=11;d++){
 const t=Math.ceil(2*g*(d-1)/(2*d+1)), N=2*g+t,L=g-t;
 const all=Array.from({length:N},(_,i)=>i), owner=new Map;
 for(let i=0;i<d;i++)for(let j=0;j<L;j++)owner.set(2*(i*L+j),i);
 const seen=new Set, axes=[];
 for(let i=0;i<d;i++){
  const lo=Array.from({length:L},(_,j)=>[2*(i*L+j),2*(i*L+j)+1]);
  let yes=false;
  for(let trial=0;trial<500000;trial++){
   const b=all.filter(x=>x<2*i*L||x>=2*(i+1)*L);
   for(let j=b.length-1;j>0;j--){const u=rnd(j+1);[b[u],b[j]]=[b[j],b[u]];}
   const tr=Array.from({length:t},(_,j)=>b.slice(3*j,3*j+3).sort((u,v)=>u-v));
   if(tr.some(v=> seen.has(v.join())||v.some(x=>owner.has(x)&&v.includes(x+1))))continue;
   tr.forEach(v=>seen.add(v.join())); axes.push([...lo,...tr]);yes=true;break;
  }
  if(!yes)throw Error([d,i]);
 }
 for(let i=0;i<d;i++)for(let j=0;j<i;j++)for(const a of axes[i])for(const b of axes[j])if(new Set([...a,...b]).size<4)throw Error([i,j,a,b]);
 out.push({d,N,axes});
}
return out;
};
console.log(replay().map(({d,N})=>[d,N]));
```
