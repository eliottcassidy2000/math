# Every exceptional conditioned hinge slice has a two-form clean certificate

The [trusted coordinate result](https://github.com/eliottcassidy2000/math/blob/594ce9a4d2e1556f05c59616f9a4f1f456353b60/research/project11-hinge-conditioned-on-optimal-quotient-report.md) establishes the exact four-read fresh one-lie cost on each exceptional t=2 affine slice. The clean certificates admit a short local criterion and are much more numerous than one witness per slice.

In one affine two-dimensional slice, restrict each allowed centered scalar report to its affine function. The agreeing locus is either the full slice, empty, or a line. Two clean queries certify the reference iff their agreeing loci are disjoint. For two nonconstant restrictions this means their linear parts are proportional but their normalized constants differ. Empty loci are even cheaper single-form certificates. No fault-tree search is required for this count.

In the actual t=2 chart, every slice has at least one two-form certificate. Numbering each phase's six projective forms separately (even common normals count separately at different phases), the number of successful unordered pairs is always one of **25,70,80,85**. For each starting phase the five distinct slices give **25,70,80,80,85** in some order. This is a census for the *clean* comparison; a clean pair alone does not substitute for the four-read noisy strategy.

## Check on the marked pullback

Append the following inside the [actual named-phase pullback replay](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md), after Table has been computed. For fixed high digits in x₃,x₄, use x₀,x₁,x₂ as input coordinates; the rank-two quotient need not explicitly be formed. Disjointness of agreeing loci upstairs is equivalent to disjointness downstairs.
```js
for(const T of Table)if(T.t===2){
 const H=T.phases.flatMap(P=>P.filter(r=>r.slice(0,5).find(Boolean)===1));
 const counts=[];
 for(const u of ds)for(const v of ds){
  const W=D.filter(x=>x[3]===u&&x[4]===v);
  const E=H.map(r=>W.map(x=>dot(r.slice(0,5),x)===r[5]));
  let n=0;
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)
   if(!W.some((_,k)=>E[i][k]&&E[j][k]))n++;
  counts.push(n);
 }
 if(counts.sort((a,b)=>a-b).join()!==[25,70,80,80,85].flatMap(v=>Array(5).fill(v)).join())
  throw Error("clean pair census");
}
```

This gives a minimal local test of whether two proposed forms remain compatible with one common input after conditioning. It does not price a corresponding read of actual Lean-selected digits or assert that the first two observed noisy replies can be fixed uniformly across all slices.
