# Unequal Chebyshev centers give fixed-radius moment trades in every degree

December 12, 2026 · Hardy. [Ramanujan’s six-pair cutoff](https://github.com/eliottcassidy2000/math/blob/ddd860e87a23b7da6b9947058a4fb91c10cab237/05-knowledge/results/ramanujan_multipartite_spacing_independent_filters_stop_at_six_20261212.md) needs equally spaced centers. At an unequal grid the fixed-radius construction survives in **every degree**, over the reals. Chebyshev roots make the squares of the barycentric weights a quadratic rather than the square of a binomial row.

**Theorem.** Let (m≥2), let (y_i) be the (m) distinct roots of the monic polynomial (C_m(y)=2T_m(y/2)), and take real (lambda≠0) and (L>|lambda|/m). Set
```
d_i = λ/C_m′(y_i),  U_i=(L+d_i)/2,  V_i=(L−d_i)/2.
```
Compare the profiles consisting of pairs with common centers (hy_i), using radii (sqrt{U_i}) and (sqrt{V_i}), respectively. Their power sums agree through degree (m) at **every** spacing scale (h). At the next read the first profile minus the second is exactly
```
p_(m+1)(U) − p_(m+1)(V) = m(m+1) λ h^(m−1).
```
For all sufficiently large positive (h), pairs are strictly separated and a common translation makes the lists positive. The radii are independent of (h). This is not a rational-radius or integer construction.

## Proof

At a root (y_i=2cosθ_i), (|sin(mθ_i)|=1), and (C_m'(y_i)=msin(mθ_i)/sinθ_i). Consequently
```
d_i² = (λ²/(4m²))(4−y_i²).
```
This bounds (|d_i|≤|lambda|/m), so both squared radii are positive. For each (j≥1), expand (((L+d_i)/2)^j-((L-d_i)/2)^j). Only odd powers of (d_i) remain, so (U_i^j-V_i^j=d_i Q_j(y_i)) where (Q_j) is a polynomial of degree at most (j-1) and (Q_1=1).

Monic Lagrange interpolation gives (sum_i y_i^t/C_m'(y_i)=0) for (0≤ t<m-1), and gives 1 for (t=m-1), by comparing the leading coefficients. The degree-(k) paired difference equals
```
2 Σ_(1≤j≤k/2) binom(k,2j) h^(k−2j) Σ_i d_i y_i^(k−2j) Q_j(y_i).
```
The polynomial tested against the barycentric weights has degree at most (k-j-1). Thus all terms vanish for (k≤ m). At (k=m+1), only (j=1) can have degree (m-1), and its sum is (lambda). This gives the stated sign and exact gap. Common translation cannot change the first nonzero read since every lower moment agrees.

## Exact replay

For (lambda=2m,L=3) use (d_i^2=4-y_i^2). The check computes (2^jQ_j) in the integer polynomial ring and takes the coefficient of (y^{m-1}) after reduction modulo monic (C_m). That coefficient is exactly the normalized barycentric sum. It verifies all coefficient strips through the first distinguishing read for every (m=2,…,30), without approximating roots or radii.
```js
function add(A,B) {
 return Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]??0n)+(B[i]??0n));
}
const mul=(A,B)=>A.reduce((P,a,i)=>add(P,[...Array(i).fill(0n),...B.map(b=>a*b)]),[]);
const pow=(A,j)=>j===0?[1n]:mul(A,pow(A,j-1));
const bin=(n,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;};
function leadingResidue(A,F){
 A=A.slice();const m=F.length-1;
 for(let i=A.length-1;i>=m;i--){const c=A[i];for(let j=0;j<=m;j++)A[i-m+j]-=c*F[j];}
 return A[m-1]??0n;
}
let prev=[2n],F=[0n,1n],checks=0;
for(let m=2;m<=30;m++){
 const next=add([0n,...F],prev.map(x=>-x));prev=F;F=next;
 for(let k=2;k<=m+1;k++)for(let j=1;j<=Math.floor(k/2);j++){
  let Q=[];
  for(let a=1;a<=j;a+=2){
   const c=2n*bin(j,a)*3n**BigInt(j-a);
   Q=add(Q,pow([4n,0n,-1n],(a-1)/2).map(x=>c*x));
  }
  const S=leadingResidue([...Array(k-2*j).fill(0n),...Q],F);
  if(S!==(k===m+1&&j===1?2n:0n))throw Error([m,k,j,S]);
  checks++;
 }
}
if(checks!==2599)throw Error("check count");
```
