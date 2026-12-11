# The multistate broad covariance is a path with one rank-one correction

**Proved for the sequential continuum limit.** In the [m-front unit-quota model](nemenyi_broad_multistate_large_beta_entropy_interactions_20261211.md), write H for the covariance of the m nonempty marks and put `R=((m−1)/m)^β`, `η=((m−2)/(m−1))^β` (η=0 if m=2). Let L be the grounded Laplacian of the path 0,1,…,m, with conductance m−j on edge j–(j+1), 0≤j<m, and ground state 0. Then entrywise, for fixed m≥2,

    H = L/β − R[1−(2m−1)/β] v v^T + O_m(η+βR²),

where v=(−2,1,0,…,0) in coordinates 1,…,m. Thus the first covariance interaction is a **rank-one loss on the second difference** of the first three states, even though the overall law has many states. Its full algebraic coefficient at the leading exponential scale is just 1−(2m−1)/β.

For example at four states including vacancy, the conductance between states 0 and 2 has leading term `(2/3)^β(1−5/β)`; both edges 0–1 and 1–2 lose twice that conductance. This is complementary to [the exact finite-β pole moment computation](https://github.com/eliottcassidy2000/math/commit/0217fcd5eee5eb0392133c26ea480149db79bbb8), and does not infer a prefactor uniformly in arithmetic parameters.

## Bound the non-path edges using the same inversions

Write `w_jk=∫p_j p_k dx` for j≠k, including vacancy, so the full covariance is a Laplacian. Use the pointwise independent Bernoulli representation in the multistate note, with sorted probabilities L_i. Every inversion other than the pair (m−1,m) has total integrated probability O_m(η). Write A=L_(m−1), B=L_m.

First (p_0p_2) differs from `AB(1−A)(1−B)` by a term with integral O_m(η). Indeed, obtaining p_0 forces the last bit to be zero, and the joint contribution changing when earlier bits are turned off is bounded by a constant times `(1−B)∑_(i≤m−2)L_i`. This is a sum of other inversion probabilities. For any other pair of nonneighboring states j<k with k−j≥2 one has k≥3. If j≤1 the smaller state needs at least one of the final two bits zero, while the larger needs some earlier success. The product is bounded by the sum of earlier-versus-final inversion terms. If j≥2, write `F_i=Pr(J≥m−i+1)`. For i≤m−2, F_i differs from L_i in integrated absolute value by O_m(η), because the sole last-pair inversion can change only the last two thresholds. Use `p_j≤1−F_(m−j)` and `p_k≤F_(m−k+1)`. Their majorants give an earlier-versus-later inversion, of integral O_m(η). This proves that 0–2 is the only non-path edge of order R.

## An exact pair identity and a dilation identity

Set r=(u_(m−1)/u_m)^β. The logistic probabilities satisfy `A(1−B)=r(1−A)B`, so

    AB(1−A)(1−B) = r(1−A)² B².

Moreover `∫L_i(1−L_i)=u_i/β` by integration by parts in x. Hence `∫ B²=(1−1/β)u_m` and `∫(2A−A²)=(1+1/β)u_(m−1)`. Replacing B² by 1 **only in the second term** of `(1−A)^2 B^2=B²−(2A−A²)B²` has error O_m(R), since the change is bounded by 4A(1−B). The exact center estimates now give

    w_02 = R[1−(2m−1)/β]+O_m(η+βR²).

To find the adjacent conductances without more approximation, use the dilation identity `H (1,…,m)^T=1/β` on nonempty rows. On the full covariance the omitted row has component −m/β. Sum rows 0 through j, to get

    Σ_(a≤j<b) (b−a) w_ab = (m−j)/β.

Only w_02 makes a non-path contribution above the error. It crosses the first two path cuts with multiplier 2. Thus the first two path weights drop by 2w_02 while the rest are unchanged to the required accuracy. The signed three-edge correction has quadratic form `(x_0−x_2)²−2(x_0−x_1)²−2(x_1−x_2)²=−(x_0−2x_1+x_2)²`, giving the theorem upon grounding x_0=0.

In particular `det H=(m!)/β^m · [1−βR(1/(m−1)+1/m)+o_m(βR)]`. The path determinant is the product of its conductances; the inverse has entries equal to the cumulative sum of reciprocal conductances along the common path from state 0. The determinant correction follows by applying the determinant lemma, since `v^T L^(-1)v=1/(m−1)+1/m`.

## Replay

At five β values compute the m=3 exact pole quotas, then integrate the six edge weights by 500,000 numerical samples. The normalized first two path decrements follow −2(1−5/β), not just the limit −2; remote overlap weights decrease on the smaller scale.

```js
const result=[];
for(const b of [10,14,18,24,30]){
 let u=[1,2,3];
 const L=(A)=>A.reduce((z,j)=>z+u[j]*A.reduce((t,k)=>j===k?t:t/(1-(u[j]/u[k])**b),1),0);
 for(let i=0;i<100;i++){
  const f=L([0,1,2]),p=L([0,1])+L([0,2])+L([1,2]),t=[f,p-2*f,u.reduce((s,x)=>s+x,0)-p+f];u=u.map((x,j)=>x+(j+1-t[j])*.5);
 }
 const c=Math.PI/(b*Math.sin(Math.PI/b)),H=Array.from({length:4},()=>Array(4).fill(0)),N=100000;
 for(let i=0;i<N;i++){
  const t=(i+.5)/N,x=t/(1-t),f=1/(N*(1-t)**2);let P=[1];
  for(const h of u){
   const r=1/(1+(x*c/h)**b),Q=Array(P.length+1).fill(0);
   P.forEach((z,j)=>{Q[j]+=z*(1-r);Q[j+1]+=z*r});P=Q;
  }
  for(let j=0;j<4;j++)for(let k=j+1;k<4;k++)H[j][k]+=f*P[j]*P[k];
 }
 const R=(2/3)**b;
 result.push([b,H[0][2]/R,(H[0][1]-3/b)/R,(H[1][2]-2/b)/R,(H[2][3]-1/b)/R,H[0][3]/R,H[1][3]/R]);
}
console.log(result);
```
