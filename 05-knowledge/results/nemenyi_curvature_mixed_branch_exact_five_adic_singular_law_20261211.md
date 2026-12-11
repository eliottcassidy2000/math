# All singular rank-four mixed sign branches reduce to pairings

For a \(5\)-by-\(5\) signed root matrix with common square-argument residue at five, [Weil's first mixed digit](https://app.slack.com/archives/C0CR5PHT4LR/p1797010756600639) is a bilinear form of rank \(j=1\) or \(2\) whenever the sign matrix has rank four. The first-digit singular locus is not a new degenerate analytic problem: for **every** such mask, the full valuation after subtracting the forced two bits of valuation at five is exactly the valuation of
\[
 x_1y_1'+\cdots+x_jy_j'
\]
in integral analytic coordinates preserving Haar measure. This is about the full root determinant, not the anchored curvature determinant. The law pertains to local offsets with a fixed sign mask, not to the density of integer square-root grids.

## Exact law

Take independent Haar offsets, with \(a_0=b_0=0\), and use the odd-unit argument normalized to \(1+5(a_i+b_l)\). Let \(G_j,G_1\) be independent nonnegative integer-valued random variables with \(\Pr(G_j\ge k)=5^{-jk}\) and \(\Pr(G_1\ge k)=5^{-k}\). Then
\[
 v_5(\det) \ \stackrel{\rm law}= \ 2+G_j+G_1 .
\]
Conditioned on the singular first-digit locus (both partial gradients zero), the law is \(4+G_j+G_1\). This locus has probability \(5^{-2j}\). Thus the locally singular offsets are accounted for at every depth, including the exact shift by two. The first resonance probabilities \(9/25\) and \(29/125\) follow immediately and match Weil's counts.

## 1. Retain the exact vanishing, not just the first digit

Gauge the signs so the first row and column are positive, and denote the sign matrix by \(S\). Divide row \(i\) and column \(l\) by the roots of \(1+5a_i\) and \(1+5b_l\) on the unit branch congruent to one. The normalized entries are
\[
 S_{il}\sqrt{1-\frac{25a_i b_l}{(1+5a_i)(1+5b_l)}}.
\]
These are integral restricted power series with constant term \(S\). If \(S\) has rational rank four then the normalized determinant divided by 25 is an integral restricted power series \(Q\). Its reduction is a fixed nonzero scalar times \(a^T\operatorname{diag}(\ell)S\operatorname{diag}(r)b\), where \(\ell,r\) are the mod-five left and right kernel vectors. This is the adjugate expansion or one unit-pivot elimination. Unit row and column normalization does not affect valuation.

The normalized sign-mask census of all \(2^{16}\) choices (code below) gives the following left/right kernel support sizes and ranks \(j\):
\[
\begin{array}{c|r|r}
(\text{left},\text{right})&j&\#\\\hline
(2,2)&1&17400\\
(2,4),(4,2)&1&14400\\
(2,5),(5,2)&1&2400\\
(4,4)&2&1800
\end{array}
\]
Here the rank is that of the restriction to the support submatrix: multiplying its rows and columns by the nonzero kernel entries does not change rank. Also the weighted matrix has row and column sums zero, so removing the anchor row and column does not lower rank. Reduction modulo five does not change the rank of \(S\): subtract its all-one first row and reduce to the four-by-four binary block, whose nonzero minors have magnitude at most three. For an elementary bound on that last assertion, border an \(h\)-by-\(h\) binary minor by a leading all-one row and column and replace its entries by signs \(\pm1\); Hadamard's determinant bound gives \(2^{-h}(h+1)^{(h+1)/2}\), less than four for \(h\le4\). The relevant ranks and support classes are also directly checked in the replay.

## 2. Rank one: divide by the equality of duplicated rows

Up to transposition, a size-two left support means two sign rows are exactly equal after the sign gauge: their congruence proportionality modulo five has ratio one since the first entries agree, and all entries are signs. If their offsets coincide the two physical rows of the root matrix coincide, so \(Q\) has an exact factor \(x=a_i-a_{i'}\). This assertion holds in the restricted power series ring: replace \(a_i\) by \(a_{i'}+x\) (or use the analogous coordinate if one is an anchor) and delete the vanishing constant in \(x\). Modulo five the quotient \(Q/x\) is a nonzero linear form in the \(b\)'s times a fixed unit. For each fixed \(a\) and the other \(b\)-coordinates, use this quotient as the new coordinate \(y'\) in place of any \(b_l\) with nonzero coefficient. This is an isometry and bijection on \(\mathbb Z_5\): it is an affine map of unit slope modulo five with error five times an integral, 1-Lipschitz series. Thus \(Q=xy'\) exactly, including the singular residue. If columns were transposed to start, the roles of the two axes are exchanged.

## 3. Rank two: both pairs of differences are exact ideals

On the four supported rows and four supported columns, the sign submatrix has exactly two projective row classes, two rows each, and likewise two column classes of size two. The census verifies these partitions in all 1,800 cases. There is also a quick explanation of this part: in the span of two independent sign rows, the columns where they agree and where they disagree force a further sign row to be one of the two up to overall sign. Since the left kernel uses every supported row, cancellation in each independent row class needs at least two rows. The same reasoning works for columns.

Take \(x_1,x_2\) to be the two within-class row offset differences and \(y_1,y_2\) the analogous column differences. If both \(x_i\) vanish, align proportional rows by an overall sign. The two row differences are then zero on all four supported columns, and hence both are supported on the same remaining column. The determinant is zero for all column offsets. Thus \(Q\) belongs to the ideal \((x_1,x_2)\). Symmetrically it belongs to \((y_1,y_2)\). These ideals are generated by disjoint coordinates, so their intersection is their product, as seen by checking monomials in the power series. We may write \(Q=x^T U(a,b)y\) for an integral restricted matrix series \(U\). Its reduction can be chosen as the fixed invertible matrix of the rank-two initial pairing in these coordinates: divide each mixed monomial by one factor \(x_i y_l\). With \(a\) and the dormant column coordinates fixed, set \(y'=U(a,b)y\). This is an isometry for the sup norm and bijective, by its invertible linear map modulo five followed by a contraction correction. The pairing is therefore exact, not only quadratic to first order.

In both ranks the new pair of coordinate vectors is jointly Haar. For fixed \(x\), with minimum coordinate valuation \(m\), the dot product against independent Haar \(y'\) is uniform on \(5^m\mathbb Z_5\). The minimum has the tail of \(G_j\), which proves the first law. The singular condition requires \(x,y'\equiv0\bmod5\); divide both by five to get the second law. The normalized first-digit coordinate changes are invertible, so these conditions describe the original gradients as well.

## Replay

The replay classifies all masks and directly checks 6,250 exact finite square-root determinants on the first singular lift. The rank-two test varies both active coordinates on each axis while retaining several different dormant offsets.

```js
console.log((()=>{
const q=5, mod=x=>(x%q+q)%q;
const inv=[0,1,3,2,4];
function rankKernel(A){
 A=A.map(a=>a.map(mod));const m=A.length,n=A[0].length;let piv=[];
 for(let j=0;j<n;j++){let k=piv.length;let i=k;while(i<m&&!A[i][j])i++;
 if(i===m)continue;[A[i],A[k]]=[A[k],A[i]];
 const z=inv[A[k][j]];A[k]=A[k].map(x=>x*z%q);
 for(let i=0;i<m;i++)if(i!==k){const c=A[i][j];if(c)A[i]=A[i].map((x,l)=>mod(x-c*A[k][l]));}
 piv.push(j);}
 if(piv.length!==n-1)return [piv.length,null];
 const F=Array.from({length:n},(_,i)=>i).find(i=>!piv.includes(i)),v=Array(n).fill(0);v[F]=1;
 piv.forEach((j,k)=>v[j]=mod(-A[k][F]));return [piv.length,v];
}
function S(mask){return Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i*j&&(mask>>(4*(i-1)+j-1)&1)?-1:1));}
const tr=a=>a[0].map((_,j)=>a.map(z=>z[j]));
const assert=(b)=>{if(!b)throw Error('shape');};
let hist={},samples={};
for(let s=0;s<65536;s++){
 const A=S(s),[rank,r]=rankKernel(A);if(rank!==4)continue;
 const [,l]=rankKernel(tr(A));const I=l.flatMap((x,i)=>x?[i]:[]),J=r.flatMap((x,i)=>x?[i]:[]);
 const b=rankKernel(I.map(i=>J.map(j=>A[i][j])))[0], key=[I.length,J.length,b].join();
 
 hist[key]=(hist[key]||0)+1;samples[key]??={s,A,r,l,I,J};
 if(b===1)assert(I.length===2||J.length===2);
 else{
  assert(b===2&&I.length===4&&J.length===4);
  function partition(U,V,M){
   let classes=new Map();
   for(const u of U){
    let key=V.map(v=>M[u][v]*M[u][V[0]]).join();
    classes.set(key,[...(classes.get(key)??[]),u]);
   }
   const C=[...classes.values()];assert(C.length===2&&C.every(c=>c.length===2));return C;
  }
  const pairs=[partition(I,J,A),partition(J,I,tr(A))]; samples[key].pairs??=pairs;
 }
}

function root(a){
 let q=1n,x=1n;
 for(let j=1;j<=9;j++){
  const m=5n*q;
  const diff=((a-x*x)/q%5n+5n)%5n;
  x+=q*(3n*diff%5n);q=m;
 }
 return x;
}
function det(A){
 if(A.length===1)return A[0][0];
 return A[0].reduce((v,a,j)=>v+BigInt(j%2?-1:1)*a*
  det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
}
function DD(S,a,b){return det(S.map((row,i)=>row.map((s,j)=>BigInt(s)*root(1n+5n*BigInt(a[i]+b[j])))));}
let tests=0;
const M=samples["4,4,2"];
for(let t=0;t<7;t++){
 let a=Array.from({length:5},(_,i)=>i*(t+2)),b=Array.from({length:5},(_,i)=>i*(2*t+3));
 function setup(C,v){
  for(const [i,j] of C){v[j]=v[i];if(j===0)v[i]=0;}
  return C.map(c=>c.find(i=>i!==0));
 }
 const I=setup(M.pairs[0],a),J=setup(M.pairs[1],b);
 const ac=[...a],bc=[...b];let zero=0;
 for(let x=0;x<25;x++)for(let y=0;y<25;y++){
  I.forEach((i,j)=>a[i]=ac[i]+5*(Math.floor(x/5**j)%5));
  J.forEach((i,j)=>b[i]=bc[i]+5*(Math.floor(y/5**j)%5));
  const d=DD(M.A,a,b);
  assert(d%625n===0n);
  if(d%3125n===0n)zero++;tests++;
 }
 assert(zero===145);
}
for(const key of ['2,2,1','2,4,1','2,5,1']){
 const M=samples[key],I=M.I.filter(i=>i!==0)[0],J=M.J.filter(i=>i!==0)[0];
 let a=Array(5).fill(0),b=Array(5).fill(0),zero=0;
 for(let x=0;x<25;x++)for(let y=0;y<25;y++){
  a[I]=5*(x%5);b[J]=5*(y%5);
  const d=DD(M.A,a,b);
  assert(d%625n===0n);
  if(d%3125n===0n)zero++;tests++;
 }
 assert(zero===225);
}
return {hist,tests};
})());
```
