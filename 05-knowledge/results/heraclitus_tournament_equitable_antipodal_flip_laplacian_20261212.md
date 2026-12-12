# All antipodal row-pair flips are out-Laplacian cospectral

The [one-flip six-deck twins](https://github.com/eliottcassidy2000/math/blob/2f1cfdfa487e0651f2dca74d33463f382748c5fc/05-knowledge/results/lagrange_rule30_signed_parity_single_arc_six_deck_twins_20261212.md#spectral-refinement) suggested that the out-Laplacian blindness might not need the six-deck. That is indeed structural: **all 7,560** one-pair flips from the 2,520 plus word lists in that template are cospectral, including those whose six-decks differ. More generally any subset of consecutive antipodal pair arcs can be flipped in any dimension, for arbitrary column interiors, as long as each axis has a balanced marginal. The archive [tournament switching and deletion Gram](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) suggests separating quotient compression from what happens under vertex deletion.

## Equitable pair flip lemma

Partition a directed graph's vertices into cells such that the number of outgoing arcs from a vertex to each *other* cell depends only on the vertex's cell. No internal regularity is needed. For (L=\mathrm{diag}(d_{out})-A), let (U) be the span of the cell indicator vectors. Then (L U\subseteq U): a vector constant on cells is sent at a vertex (x) to the sum, over outgoing neighbors (y), of the difference of the two cell constants, and internal neighbors give zero.

Reverse an arc (a\to b) within one two-vertex cell. The update is
```
L' − L = (e_a+e_b)(e_b−e_a)^T .
```
It kills (U) and has image in (U). Consequently the restriction to (U) and the induced operator on the quotient by (U) both stay exactly fixed. Block upper-triangular determinant factorization gives the same characteristic polynomial. The same reasoning works for the sum of any subset of these updates, with arbitrary added diagonal loads constant on each cell. It also applies to a matched induced subset that is a union of whole cells (degrees recomputed there).

For the cut, use the antipodal row pairs and one cell containing all columns. The consecutive-pair row orientation makes all row-pair-to-other-pair counts equitable; in fact uniform joins between pairs suffice. Each row beats exactly half the columns, and every column beats exactly one row in every pair. Thus the hypotheses hold without any condition on the internal arcs of the columns. Flipping one pair can be viewed after swapping its two row labels as changing the sign of the full parity bias, but the formula does not require a parity-multiplicity model. The extra (7,560-56) cases in the original template follow even when no small-deck comparison has been made.

## One omitted column breaks it, and a general single-flip identity

For any single arc reversal (a\to b), taking traces of squares gives
```
tr((L')²) − tr(L²) = 2(d_b^ext − d_a^ext),
```
where the exterior degrees exclude each other. For antipodal cuts, deleting one column makes the exterior degrees differ by exactly one for the flipped pair, so **every one-column-deleted principal induced tournament detects the flip at its second Laplacian moment**. This is the contrast with the full-cell deletion blindness.

There is an exact test without any equitable partition. Let (M=L[W,W]) for the vertices (W) outside the flipped pair, using original degrees. Write (p,q) for the respective row vectors of exterior adjacency from (a,b). In a tournament set (t=2\mathbf1-p-q) (viewed as a column). Then the characteristic polynomial difference, flipped minus original, is
```
det(zI−M) (d_a^ext − d_b^ext)
    + (p−q)^T adj(zI−M) t .
```
Regard (p,q) as column vectors for the final term. Indeed take the 2-by-2 Schur complement (S) in (zI-L) after eliminating (W). For (v=(-1,1)^T,u=(1,1)^T), (v^T\mathrm{adj}(S)u) is row-one sum minus row-two sum. Those sums differ by −((d_a^\mathrm{ext}-d_b^\mathrm{ext})) minus the exterior resolvent term. The update on (zI-L) is −(uv^T), giving the displayed polynomial.

If the exterior scores agree, (M\mathbf1=t), and the polynomial reduces to (z(p-q)^T\mathrm{adj}(zI-M)\mathbf1). So equality is equivalent to equality of the two exterior walk reads ((p-q)^T M^j\mathbf1=0) for (0\le j<|W|). The equitable model makes those vectors constant on each remaining cell. This criterion is Laplacian-specific: it does not imply equality of directed or skew adjacency spectra, or of motif decks.

### Exact moment replay on all original word lists

```js
function make(seq) {
 const rows=[0,1,2,3,4,5],N=6+seq.length;
 const A=Array.from({length:N},()=>new Uint8Array(N));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   if(j<6) A[i][j]=1;
   else if(i>=6) A[i][j]=+(j-i<=seq.length/2);
   else A[i][j]=+((seq[j-6]>>(rows[i]>>1)&1)===(rows[i]&1));
 }
 return A;
}
function all(words,fn) {
  const seq=[],counts=[2,2,2,2];
  function go(){if(seq.length===8){fn(seq);return;}for(let j=0;j<4;j++)if(counts[j]){
   counts[j]--;seq.push(words[j]);go();seq.pop();counts[j]++;
  }}
  go();
}

function spectralOrder(seq,a){
 const U=make(seq),n=U.length,b=a+1,W=Array.from({length:n},(_,x)=>x).filter(x=>x!==a&&x!==b);
 function arc(i,j){return i===j?0:i<j?U[i][j]:1-U[j][i]}
 const d=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>arc(i,j)).reduce((s,x)=>s+x,0));
 const r=W.map(i=>BigInt(arc(a,i)-arc(b,i))), X=W.map(i=>BigInt(arc(i,a)+arc(i,b)));
 const M=W.map(i=>W.map(j=>BigInt(i===j?d[i]:-arc(i,j))));
 let y=X;
 for(let k=0;k<W.length;k++){
  const o=r.reduce((s,x,i)=>s+x*y[i],0n);
  if(o)return [k+2,String(o)];
  y=M.map(row=>row.reduce((z,x,i)=>z+x*y[i],0n));
 }
 return [0,"0"];
}
const Z=Array.from({length:3},()=>({})),w={};
all([0,3,5,6],s=>{for(let i=0;i<3;i++){const [k,o]=spectralOrder(s,2*i);Z[i][k]=(Z[i][k]||0)+1;if(!w[k])w[k]=[s.slice(),i,o];}});
console.log({Z,w});

```
