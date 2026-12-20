# All-precision Smith check for the ordinary Chapter 15 pencil block

In [Hardy's local audit](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), the two diagonals reduce to the common coordinate and the bracket cuts out a three-jet packet. The scalar block acts on the dual packet by the transpose of multiplication by (q+g)^m on the free DVR module R[g]/(g^k), with k=3 in that example. This note prices the **intrinsic ordinary block** at *all* reduction precisions, rather than testing only modulo q³.

For k=3 and m≥2, write a=v_q(m), b=v_q(binomial(m,2)), c=v_q(binomial(m+1,2)). The first, second and third determinantal valuations are exactly
```
s₁ = min(m, m−1+a, m−2+b)
s₂ = min(2m, 2m−1+a, 2m−2+c)
s₃ = 3m.
```
Indeed the multiplication matrix is lower triangular with diagonal q^m, first subdiagonal m q^(m−1), and second subdiagonal binomial(m,2) q^(m−2). Among its two-by-two minors the exceptional one, with last two rows and first two columns, has binomial factor m²−binomial(m,2)=binomial(m+1,2). All other nonzero minors are of the first or second types in the formula. Transposition does not change the determinantal valuations. The Smith exponents are s₁,s₂−s₁,s₃−s₂.

At q=5 the four-power block has exponents **(2,5,5)** and the five-power block **(4,5,6)**. Hence the number of digits still read on the three-jet packet at precision D is
```
m=4: (D−2)_+ + 2(D−5)_+
m=5: (D−4)_+ + (D−5)_+ + (D−6)_+ .
```
The five-power block is intrinsically zero through D=4, not at D=5. The four-power block loses one digit already at D=3, as in the original check. A multiplication of **the hit endpoint** by q can hide that particular digit at D=3; a separate endpoint spectrum is not a substitute for knowing the target coordinate.

## General unit-range formula

For any k≥1, if m≥k−1 and q>m+k−1, the Smith exponents are
```
m−k+1, m−k+3, ..., m+k−1.
```
An r-by-r minor, before its combinatorial determinant, has the factor q^(rm+Σ columns−Σ rows), by pulling scalar factors out of the rows and columns over the fraction field. The smallest possible exponent is rm−r(k−r), obtained with the last r rows and first r columns. Its residual determinant is therefore the only one needed if it is a unit. Put l=k−r. The determinant of the corner matrix with entries binomial(m,l+i−j), i,j=0,…,r−1, is
```
∏_(i=0..r−1) (m+i)! i! / [(m−l+i)! (l+i)!].
```
For example this identity follows by induction using adjacent-minor condensation: with H(r,l) the determinant, H(r,l)H(r−2,l)=H(r−1,l)²−H(r−1,l−1)H(r−1,l+1), with H(0,l)=1 and H(r,0)=1. Substituting these factorial products gives that relation; for l=m the upper-shift term vanishes by triangularity, and the other boundary follows similarly. All factorials in the displayed range are q-units, so the corner realizes the lower bound. Subtracting consecutive determinantal valuations gives the claimed progression. The Hardy example is outside this unit regime: its binomial carry changes the middle Smith exponent and must not be dropped.

The [marked Newton precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the [binomial borrow register](https://github.com/eliottcassidy2000/math/blob/2d24ba0a6574bf60b49b8e3684b90958a3b6d3e8/research/weil-bsd-binomial-cheap-carry-typical-versus-average.md), and the [reduced endpoint loss calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/ae3bb41cc4035c95195f8e7d47f94130322465ee/abstract-concepts/bsd-fused-block-saturation-one-endpoint-budget.md) play separate roles: track all intrinsic precision layers, keep the coefficient contributions, and compare endpoint embeddings only after fixing the named source and target. This finite ordinary result does not construct the manuscript's mixed-family maps, show saturation there, or prove any BSD rank assertion.

## Exhaustive minor replay

```js
const bin=(m,j)=>{if(j<0||j>m)return 0n;let v=1n;for(let s=1;s<=j;s++)v=v*BigInt(m-s+1)/BigInt(s);return v;};
const val=(q,x)=>{if(x===0n)return Infinity;let z=0;while(x%q===0n){x/=q;z++;}return z;};
const ids=(n,r,i=0,P=[])=>r===0?[P]:Array.from({length:n-i-r+1},(_,j)=>j+i).flatMap(j=>ids(n,r-1,j+1,P.concat(j)));
const det=M=>M.length===0?1n:M[0].reduce((z,a,j)=>z+BigInt(j%2?-1:1)*a*det(M.slice(1).map(row=>row.filter((_,i)=>i!==j))),0n);
function sums(p,k,m){
 const q=BigInt(p),A=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>i<j||i-j>m?0n:bin(m,i-j)*q**BigInt(m-i+j)));
 return Array.from({length:k},(_,l)=>{
  const I=ids(k,l+1);let v=Infinity;
  for(const R of I)for(const S of I)v=Math.min(v,val(q,det(R.map(i=>S.map(j=>A[i][j])))));
  return v;
 });
}
for(const p of [2,3,5,7,11])for(let m=2;m<=30;m++){
 const q=BigInt(p),a=val(q,BigInt(m)),l=val(q,bin(m,2)),r=val(q,bin(m+1,2));
 const want=[Math.min(m,m-1+a,m-2+l),Math.min(2*m,2*m-1+a,2*m-2+r),3*m];
 if(String(sums(p,3,m))!==String(want))throw Error('three jets');
}
for(const p of [11,13,17])for(let k=2;k<=5;k++)for(let m=k-1;m+k-1<p;m++){
 const want=Array.from({length:k},(_,i)=>(i+1)*(m-k+i+1));
 if(String(sums(p,k,m))!==String(want))throw Error('unit range');
}
if(String(sums(5,3,4))!=='2,7,12'||String(sums(5,3,5))!=='4,9,15')throw Error('Hardy blocks');
```
