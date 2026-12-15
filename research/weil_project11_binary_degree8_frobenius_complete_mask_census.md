# Degree eight: the complete binary rank-three Frobenius mask census

This is the degree-eight companion to [the degree-seven two-Fano census](https://github.com/eliottcassidy2000/math/blob/3e4c4170e1521b395ec5dbca7dd1f14929b5468d/research/project11_fano_degree7_exact_exceptional_witness_orbits_20261215.md) and completes the [rank-three two-packet example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e8ad58475694925590651474289656eb5a6afde2/notes/project11-frobenius-partial-core-and-rank-three-two-erasures-20261215.md). The carrier is a three-dimensional binary coefficient space V in F_256 and the named read labels are the eight Frobenius exponents, with at most one read at each label. Different labels can give proportional rows. Nothing is asserted about the distribution of the source-selected pivots.

| Bad triples | Structure of dependent triples | Scalar orbits | Coefficient spaces |
|---:|---|---:|---:|
| 0 | none | 356 | 90,780 |
| 8 | triples wholly of one parity | 20 | 5,100 |
| 8 | translates of {0,1,3} | 2 | 510 |
| 8 | translates of {0,2,3} | 2 | 510 |
| 24 | triples containing a repeated residue mod 4 | 1 | 255 |

Thus exactly **6,375 of 97,155** spaces are exceptional. In contrast to degree seven, dependent triples by themselves are not the maximum losing sets: a whole parity quartet can already have rank two. A set of any size is rank-deficient exactly when *all* its triples are dependent (vacuous below three labels).

**Exact erasure budgets.** For a bank B and coefficient space V, the number of deletions needed to kill full recovery is
```
|B| − max{|B∩C| : C is a rank-deficient label set for V}.
```
For bank sizes 3 through 8, maximizing that distance simultaneously for all V yields **1,1,2,2,3,4**. Examples of attaining masks at these sizes: 012, 0123, 01234, 012345, 0123456, 01234567. Consequently 0,1,2,3 erasures require respectively **3,5,7,8** distinct exponent labels, and four erasures cannot be tolerated universally. The single exceptional mod-four orbit by itself already needs seven labels for two erasures: any six labels include a deficient four-set in either an equal-parity quartet or a union of two complete mod-four pairs. The universal bank test is not the sum of separate erasure budgets. Compare [marked erasure cores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frobenius-interleaved-palettes-erasure-core.md), [local Hermite puncturing](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md), and [trace-filtered named points](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/normal-basis-trace-filtered-points.md). Those are distinct objects; here the deficient subsets are row-matroid data with the exponent labels retained.

**Exhaustiveness of the replay.** A scalar stabilizing V permutes its seven nonzero elements by free cycles whose length is the scalar order. Since gcd(7,255)=1, the scalar action on these spaces is free. Each orbit has size 255 and its seven normalized members V/v, for nonzero v∈V, are precisely the members containing 1. The replay enumerates all normalized spaces by extending 1 to an ordered independent triple and deduplicating by the full binary span: there are 2,667 normalized spaces, each repeated by 24 ordered completions of the fixed first vector before deduplication. Thus each of the 381 scalar orbits is represented seven times. The named minor vanishing mask is unchanged by change of basis or simultaneous scaling of V; the latter just scales row j by a nonzero p^j-conjugate scalar. The replay checks all 56 minors and all subsets, including every deficient superset of a triple. The arithmetic field is F_2[T]/(T⁸+T⁴+T³+T+1).

**Two structural rows.** A rank-three binary subspace lying in a scalar F_16 line has rank-three Moore rows on any three different residues modulo 4, and rows with equal residues modulo 4 are proportional. Each of the 17 scalar F_16 lines has 15 binary hyperplanes; all 255 spaces so obtained belong to one scalar orbit. More generally, a binary rank-three space of F_4-rank two contributes to the parity pattern unless it already lies in a scalar F_16 line. Same-parity rows lie in a two-dimensional space W_i. Two distinct same-parity labels are independent unless all coefficient ratios are fixed by their difference, which here forces containment in a scalar F_16 line. No row of the opposite parity lies in W_i: stability under σ² would put the entire other phase in W_i, making the total rank at most two. There are 357 F_4-planes in F_256 as a dimension-four F_4-space, each with 15 binary hyperplanes; their F_4-span is that plane. Subtracting the 255 mod-four spaces gives 5,100. The other two exceptional line systems and the sharp optimal-mask table are supplied by the exhaustive finite replay below, not an extrapolation from the degree-seven Fano result.

```js
const F=256,T=Array.from({length:F},()=>new Uint8Array(F));
for(let a=0;a<F;a++)for(let b=0;b<F;b++){let x=a,y=b,s=0;while(y){if(y&1)s^=x;y>>=1;x<<=1;if(x&256)x^=283;}T[a][b]=s;}
const sq=x=>T[x][x], D=(a,b,c)=>T[a[0]][T[b[1]][c[2]]^T[b[2]][c[1]]]^T[a[1]][T[b[0]][c[2]]^T[b[2]][c[0]]]^T[a[2]][T[b[0]][c[1]]^T[b[1]][c[0]]];
const pc=x=>x?1+pc(x&(x-1)):0, bins={}, flags={}, patterns={}, budget={}, rc=new Set(), masks=[], weak=new Set();
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++)masks.push([i,j,k,(1<<i)|(1<<j)|(1<<k)]);
for(let a=2;a<F;a++)for(let b=2;b<F;b++){
 if(a===b||(a^b)===1)continue;
 const U=[1,a,a^1,b,b^1,a^b,a^b^1], name=U.slice().sort((a,b)=>a-b).join(',');
 if(rc.has(name))continue;rc.add(name);
 const W=[[1,a,b]];for(let i=1;i<8;i++)W.push(W.at(-1).map(sq));
 const bad=masks.filter(([i,j,k])=>!D(W[i],W[j],W[k])).map(x=>x[3]),sig=bad.join(',');
 patterns[sig]=(patterns[sig]??0)+1;
 bins[bad.length]=(bins[bad.length]??0)+1;
 for(const m of bad)flags[m]=(flags[m]??0)+1;
 const missing=new Set(bad);const flats=Array.from({length:256},(_,k)=>k).filter(B=>masks.every(x=>(x[3]&B)!==x[3]||missing.has(x[3])));for(const C of flats)weak.add(C);const best=Array(9).fill(-1);
 for(let B=0;B<256;B++){
  if(pc(B)<3)continue;
  const keep=Math.max(2,...flats.map(x=>pc(x&B)));
  best[pc(B)]=Math.max(best[pc(B)],pc(B)-keep);
 }
 const bstr=best.slice(3).join(',');budget[bstr]=(budget[bstr]??0)+1;
}
const universal=Array(9).fill(-1);
for(let B=0;B<256;B++){if(pc(B)<3)continue;let k=Math.max(2,...[...weak].map(x=>pc(x&B)));universal[pc(B)]=Math.max(universal[pc(B)],pc(B)-k);}
console.log({spaces:rc.size,bins,flags,patterns,budget,universal});

```
