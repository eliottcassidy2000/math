# Balanced pooled punctures recover rotating seams up to a score fiber

**PROVED, with a finite sharp threshold for the final read.** Consider a named tournament with a marked simultaneous seven-rotation on k seven-banks and no spectators. A query deletes one named vertex from each bank and returns the entire named robust-cut spectrum on the remaining vertices. With the original spectrum and k such queries one recovers all internal kernels and all mixed seam masks, but **even every possible balanced query** retains only the outdegree vector of the remaining uniform seams. An extra *unbalanced* query deleting between zero and six vertices per bank repairs that ambiguity up to five banks; for six or seven banks no single fixed such query is universally sufficient, and two suffice.

The model differs from the [single-vertex puncture theorem](https://github.com/eliottcassidy2000/math/blob/e243a6014c4b6ed1dd7a126954b17d0068d4a2f2/research/tournament-robust-cut-spectrum-score-and-puncture-threshold.md): we know the rotation and discard the deleted vertices' degrees in each query. As in that theorem, a named robust-cut spectrum is exactly interchangeable with the named scores.

## Recovery from a baseline and single-bank shifts

Write f_ij(d) for the arrow bit from x in bank i to x+d in bank j. Use f_ii(0)=0, the usual internal rule, and the complement/reflection relation between different banks. At the surviving x in bank i, the score lost when the deleted sites have phases t_j is
```
L_i(x) = sum_j f_ij(t_j−x).
```
The omitted x=t_i is recoverable too: summing the displayed relation over all seven x gives exactly the original score of any vertex in bank i, since each term runs through its complete difference set. Thus the full seven-entry loss profile is known.

Take a baseline at all phases zero and k−1 further reads, shifting just one bank j from phase zero to phase one on its dedicated read, leaving the last bank unshifted. Subtracting the baseline gives `f_ij(1−x)−f_ij(−x)` for every i on the jth shifted read. Summing around the seven-cycle recovers each f_ij up to an additive constant. A nonconstant 0/1 kernel has its constant uniquely fixed, and a diagonal kernel is nonconstant with its zero value specified. Across a uniform off-diagonal seam only the two choices all-zero and all-one remain. The reflected complements recover the entries from shifted to unshifted banks. For the last diagonal subtract the known derivatives of all its off-diagonal kernels from the baseline derivative, then pin the value zero.

If U is the graph of uniform seams, the contribution to the original bank score from U is seven times its bank-level outdegree, and the contribution to every balanced loss profile is exactly that outdegree. Thus the transcript is *exactly* the mixed seams plus the labeled orientation score fiber of U. This explains a ghost that persists even under adaptive balanced phases: reversing a directed cycle of uniform seams gives an indistinguishable different board. Conversely any two orientations in the same score fiber differ by a balanced directed edge set, hence by a union of directed cycles. A given orientation is uniquely recovered precisely when its uniform-seam orientation has no directed cycle. This also separates the present uniform ghost from the [threefold center test](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md), which reads the mixed seams instead.

## Additional unequal deletion counts

For an extra query keep at least one vertex per bank; let w_j∈{0,...,6} be the deletion count there. From any surviving score in bank i subtract the already known internal and mixed-seam losses. What remains is the weighted outdegree `sum_(i→j in U) w_j`. Nothing depends on the locations of those extra deletions once the mixed contributions are removed.

For k≤5 choose distinct weights, for example 0,1,...,k−1. In a collision the difference of the orientations is a skew matrix D with entries in {-1,0,1} and `D·1=D·w=0`. Every nonzero row must have equally many signs. It cannot have just one positive and one negative, since the weights are distinct, so its support has at least four vertices adjacent to it. For k≤4 there is no support. At k=5 the only possible support is all of K5. A 4×4 principal submatrix is invertible modulo two, where it is zero on the diagonal and one elsewhere. Hence over Q the kernel of D is at most one-dimensional, contradicting the independent vectors 1 and w. At k=3 through 5 one additional query is genuinely needed in the worst case: a uniform triangle can be reversed without changing any balanced read.

For k=6 all **924** multisets of six admissible weights fail; the replay gives an orientation-difference matrix for each. Up to permutation, the multisets exhaust one fixed additional query. Every resulting D can be embedded in a pair of actual orientations of the complete uniform-seam graph: place opposite signs on its support in the two boards, and use any shared arcs elsewhere. Thus the same failure applies to k≥6 by restricting to six banks. The assertion is about a fixed weighted query, not an adaptive minimax lower bound after fixing a particular score fiber.

For six or seven banks two more queries suffice: encode integer weights `1,2,4,8,16,32` and, for the seventh bank, add weight zero. Use the base-seven units and tens digits as the deletion counts in the two queries. Combine the two weighted outdegrees to read the sum of the powers of two in each row. The bits determine every positive-weight neighbor; the original outdegree determines whether the zero-weight neighbor is selected. This works even when the uniform-seam graph is not complete.

## FINITE-EXACT replay at six banks

A row choice (S,T) lists the positive and negative columns. They must be disjoint with equal cardinality and equal sums of weights. For each row, then match its two signs against the earlier rows to enforce antisymmetry. A nonzero completed table is the required collision. Translation of phases is immaterial to this replay, which uses only the uniform seams.

```js
function survives(w){
const k=w.length, M=(1<<k)-1;
const rows=w.map((x,i)=>{
const L=[];let m=M^(1<<i);
for(let s=m;s;s=(s-1)&m)for(let t=(m^s);t;t=(t-1)&(m^s)){
 let e=0,f=0,g=0;for(let j=0;j<k;j++){
 if(s>>j&1){e++;g+=w[j];}if(t>>j&1){f++;g-=w[j];}}
 if(e===f&&g===0)L.push([s,t]);
}
return [[0,0],...L];
});const choices=[];
function f(i,any){
 if(i===k)return any?choices.map(x=>x.slice()):null;
 for(const [s,t] of rows[i]){
 let valid=true;for(let j=0;j<i;j++)if((s>>j&1)!==(choices[j][1]>>i&1)||(t>>j&1)!==(choices[j][0]>>i&1)){valid=false;break;}
 if(valid){choices.push([s,t]);const r=f(i+1,any||!!s);if(r)return r;choices.pop();}
 }return null;
}
return f(0,false);
}

let n=0;
function visit(w,m){
 if(w.length===6){n++;if(!survives(w))throw Error("missing collision "+w);return;}
 for(let x=m;x<=6;x++)visit([...w,x],x);
}
visit([],0);
if(n!==924)throw Error("incomplete weights");
```
