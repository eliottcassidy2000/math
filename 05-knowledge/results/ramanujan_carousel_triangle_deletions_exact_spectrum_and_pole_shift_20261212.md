# Exact spectrum of disjoint projective triangle deletions in the even carousel

2026-12-12. Extend [Euler's balance-preserving triangle deletions](https://app.slack.com/archives/C0CR5PHT4LR/p1797053452996159). These defects admit an exact three-block spectral dictionary, valid for single as well as double deletions on a projective triple. The characteristic polynomial depends on the counts of the three block types, not their order. If h triangles are erased and b=3h rows acquire extra zeros, the norm loss is ((4\pi+O(n^{-2}))b/n^2), uniformly over this family. This is not a lower bound for arbitrary fields with b deficient rows.

## The block dictionary

Start with n=2m and the signed projective chart (T_m\otimes J_2) of the antipodal carousel. Use singleton blocks of one projective slot, and some disjoint blocks of three consecutive slots. In a three-slot block delete either the triangle on sheets (+,−,+), or the two opposite triangles (+,−,+) and (−,+,−) in the physical balanced board. Each deleted triangle is a directed circulation. Let k₁,k₂ count the single and double blocks, (h=k_1+2k_2), and (k_0=m-3k_1-3k_2).

Undoing the global sign switch, each block communicates with later blocks by the rank-one all-ones matrix, and with earlier blocks by its negative. For each internal skew block D put (p(z)=\det(zI-D)) and (q(z)=p(z)\mathbf1^t(zI-D)^{-1}\mathbf1). The three types have the following exact polynomials, by 2×2 and 6×6 calculation:
```
 type              p(z)                         q(z)
 singleton         z²                           2z
 single deletion   z⁶+9z⁴+9z²                  6z⁵+14z³+6z
 double deletion   z⁶+6z⁴+9z²                  6z⁵+20z³+6z
```
The complete characteristic polynomial is
```
 ½ [ ∏blocks (p+q) + ∏blocks (p−q) ].
```
Indeed the determinant lemma factors out the individual p and leaves the transitive matrix of block interactions weighted on its rows by q/p. The principal determinants of the unweighted transitive skew matrix are 1 on even subsets and 0 on odd subsets (its even Pfaffian is 1 by alternating expansion), giving the even subset expansion. This initially holds off finitely many internal eigenvalues and then identically as a polynomial.

## Exact top equation and asymptotic gap

At (z=i\lambda) above all block norms, write (q(i\lambda)/p(i\lambda)=-i w(\lambda)). From the three rational functions:
```
 w₀=2/λ,
 w₁=(6λ⁴−14λ²+6)/(λ(λ⁴−9λ²+9)),
 w₂=(6λ⁴−20λ²+6)/(λ(λ⁴−6λ²+9)).
```
These are positive and strictly decreasing there, by the internal skew spectral resolution. Each has a nonzero projection of the all-ones vector onto its largest singular plane when that plane is nonzero (equivalently inspect the poles in the table). With at least two blocks there is a unique solution above the largest block norm of
```
  k₀ atan(w₀)+k₁ atan(w₁)+k₂ atan(w₂) = π/2.
```
This is the largest singular value: the total argument decreases continuously from above π/2 to zero, and the characteristic polynomial vanishes there before any later crossing as one moves down from infinity.

Let Λ=2 cot(π/(2m)). Relative to replacing a triple by three singletons, the two changes in the angle sum are
```
 atan(w₁)−3 atan(2/λ) = −24/λ³ + O(λ⁻⁵),
 atan(w₂)−3 atan(2/λ) = −48/λ³ + O(λ⁻⁵).
```
The loss in the angle sum at Λ is therefore (24h/\Lambda^3+O(h/\Lambda^5)). Its derivative near Λ is (-2m/\Lambda^2\,(1+O(m^{-2}))), uniformly for all allowed block counts and within O(h/m²) of Λ. These estimates bracket the root at that distance and yield
```
 Λ−||A|| = [12h/(mΛ)] (1+O(m⁻²))
          = (3π+O(m⁻²)) h/m²
          = (4π+O(n⁻²)) b/n².
```
Thus single and double blocks have the same leading cost *per erased triangle*, although their full characteristic polynomials are different. The statement is asymptotic in m; a sole triple at m=3 is read directly from its block polynomial.

In the [critical finite determinant window](ramanujan_carousel_finite_determinant_critical_pole_crossover_20261212.md), the extra displacement of the leading pole is explicit. If h/m→r, then (m^2(n/\|A\|-n/\Lambda)\to (3\pi^3/8)r). This is a numerical input for the [nonmaximizer crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797053490871329); it is a spectral-pole change, not a finite Hamilton-path claim.

## Exact controls

288 BigInt determinants check the factor formula on all three block types and their mixtures through m=12. The last numerical comparison of norms is illustrative only.

```js
function det(A){
 let M=A.map(r=>r.slice()),p=1n,s=1n;
 for(let k=0;k<M.length-1;k++){
  let j=k;while(j<M.length&&!M[j][k])j++;if(j===M.length)return 0n;
  if(j!==k){[M[j],M[k]]=[M[k],M[j]];s=-s;}
  const a=M[k][k];
  for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++)M[i][j]=(a*M[i][j]-M[i][k]*M[k][j])/p;
  for(let i=k+1;i<M.length;i++)M[i][k]=0n;p=a;
 }
 return s*M.at(-1).at(-1);
}
const specs=(z,t)=>t===0?[z*z,2n*z]:t===1?
 [z**6n+9n*z**4n+9n*z*z,6n*z**5n+14n*z**3n+6n*z]:
 [z**6n+6n*z**4n+9n*z*z,6n*z**5n+20n*z**3n+6n*z];
let checks=0;
for(let m=3;m<=12;m++)for(let k1=0;k1<=m/3;k1++)for(let k2=0;k1+k2<=m/3;k2++){
 const tags=Array(m).fill(-1),parts=Array(m-3*(k1+k2)).fill(0);
 for(let j=0;j<k1+k2;j++){tags.fill(j,3*j,3*j+3);parts.push(j<k1?1:2);}
 for(const z of [1n,2n,3n,5n]){
  const M=Array.from({length:2*m},(_,i)=>Array.from({length:2*m},(_,j)=>{
   const a=i>>1,b=j>>1;if(i===j)return z;if(a===b)return 0n;
   const u=(i&1)^(a&1),v=(j&1)^(b&1),d=tags[a];
   return d>=0&&d===tags[b]&&u===v&&(u===0||d>=k1)?0n:BigInt(Math.sign(a-b));
  }));
  const N=parts.map(t=>specs(z,t));
  const expected=(N.reduce((s,[p,q])=>s*(p+q),1n)+N.reduce((s,[p,q])=>s*(p-q),1n))/2n;
  if(det(M)!==expected)throw Error([m,k1,k2,String(z)]);checks++;
 }
}
function top(m,k1,k2){
 const lim=2/Math.tan(Math.PI/(2*m)),q=(z,a,b)=>(6*z**4-b*z*z+6)/(z*(z**4-a*z*z+9));
 let L=lim/2,U=lim;
 for(let i=0;i<60;i++){
  let z=(L+U)/2,x=(m-3*(k1+k2))*Math.atan(2/z)+k1*Math.atan(q(z,9,14))+k2*Math.atan(q(z,6,20));
  if(x>Math.PI/2)L=z;else U=z;
 }
 return lim-(L+U)/2;
}
console.log({checks,limits:[50,100,200].map(m=>[m,...[[1,0],[0,1],[5,5]].map(([x,y])=>top(m,x,y)*m*m/(x+2*y))]),target:3*Math.PI});
```
