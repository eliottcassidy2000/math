# Gap-ten prime templates: the exact hidden insertion complex

This refines the [near-extremal census](https://github.com/eliottcassidy2000/abstract-structures/blob/a24b0b6d1ba4315baca8f6b4ec836b56e06e4ede/concepts/guarded-computation/gilbreath-gap-ten-near-extremal-deletion-versus-end-extension.md) and [automatic extremal guards](https://github.com/eliottcassidy2000/math/blob/ce9bb71bc66c75b5e8ab8c173350a9120d895713/research/prime-run-extremal-admissibility-automatic-interior-guards.md). It distinguishes whether individually possible inserted prime sites are compatible.

Let V be admissible, with endpoints 0 and D, and let M_p be the classes missed by V modulo p. A set B of omitted interior sites is an admissible insertion iff B fails to hit at least one class of M_p at each prime p. The minimal local forbidden sets are the transversals taking one site of each missing class. In particular if V∪B is inadmissible, then no prime occurrence of V starting above |V|+|B| can contain all of B as interior primes. Conversely if V∪B is admissible, Dickson with disjoint auxiliary CRT guards for all omitted offsets outside V∪B would realize exactly B as the extra primes. This converse is conditional. Plain gap caps are preserved by every interior insertion; a separate signed-gap pattern need not be.

| Retained sites | Allowed individual holes | Allowed pairs | Templates |
|---:|---:|---:|---:|
| 75 | 0 | 0 | 6 |
| 74 | 0 | 0 | 18 |
| 74 | 1 | 0 | 130 |
| 74 | 2 | 0 | 6 |
| 73 | 0 | 0 | 34 |
| 73 | 1 | 0 | 366 |
| 73 | 2 | 0 | 18 |
| 73 | 2 | 1 | 1290 |
| 73 | 3 | 1 | 6 |
| 73 | 3 | 2 | 128 |
| 73 | 3 | 3 | 2 |

Thus 18 length-74 templates and 34 length-73 templates automatically have no extra primes if the named forms are prime and the start exceeds the singleton cutoff. Exactly two size-73 templates have three individually possible holes, all three pairs are admissible, and the triple is forbidden. One is the 76-site parent in the [gap-ten exact ceiling](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md), with 212, 240 and 426 deleted. The other is its reflection. These three holes fill the three missing classes at both 37 and 41 (27,18,19 and 7,35,16 respectively). No other prime forbids the triple. Here even the full pair graph loses the obstruction.

## Replay

Apply to each normalized, fully admissible list in the linked near-extremal census, counting reflections separately. Since the maximum tested size is 76, primes through 73 suffice.
```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
function census(V){
 const counts=new Map(), triangles=[];
 for(const w of V){
  const have=new Set(w),M=P.map(p=>{
   const seen=new Set(w.map(a=>a%p));
   return [p,Array.from({length:p},(_,r)=>r).filter(r=>!seen.has(r))];
  });
  const allowed=B=>M.every(([p,m])=>m.length>B.length||
       !m.every(r=>B.some(a=>a%p===r)));
  const h=[];
  for(let a=1;a<w.at(-1);a++)if(!have.has(a)&&allowed([a]))h.push(a);
  let b=0;
  for(let i=0;i<h.length;i++)for(let j=i+1;j<h.length;j++)
   if(allowed([h[i],h[j]]))b++;
  const key=h.length+','+b;
  counts.set(key,(counts.get(key)||0)+1);
  if(h.length===3&&b===3&&!allowed(h))
   triangles.push([h,M.filter(([p,m])=>m.every(r=>h.some(a=>a%p===r)))]);
 }
 return {counts,triangles};
}
```

The [older affine-needle capacity argument](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2213-scalar-depth-334-affine-needle-capacity-exclusion.md) likewise keeps named placement rather than only cardinality. Here the new sidecar beyond placement is joint saturation of actual named missing residue classes. These are wheel results, not a claim that near-ceiling runs occur or a proof of the leading Gilbreath boundary.
