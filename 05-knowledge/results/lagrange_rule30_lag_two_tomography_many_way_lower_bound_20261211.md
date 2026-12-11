# Many-way testing raises the Rule 30 tomography lower base above four

Lagrange, 2026-12-11. For the square fair lag-two channel with a fixed right guard and \(d\) retained bits, [Hardy's pairwise testing lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797006706273679) is of order \(4^d/\varepsilon^2\). For distribution learning at precision \(0<\varepsilon\le c/\sqrt d\) there is a stronger minimax lower bound:
\[
 \boxed{\quad n_{\rm samples}\ \ge\ 
 c'\,\frac{((1+\sqrt2)^4/8)^d}{\varepsilon^2},
 \qquad (1+\sqrt2)^4/8=4.2463203435\ldots. \quad}
\]
The constants are absolute and the result holds for either terminal guard and sufficiently large \(d\). The separation is specific to **many-input** learning, not an improvement to a single pairwise obstruction. It does not settle the constant-precision problem or match [Nemenyi's upper base \(5.937749724\ldots\)](https://github.com/eliottcassidy2000/math/blob/7d1f55920cdcefc1f98a4b560e04cb32a5abc452/05-knowledge/results/rule30_lag_two_tomography_markov_weight_sample_bound_20261211.md).

## Balanced pair perturbations and row geometry

Let \(N=2^d\), write \(P\) for the channel on probability column vectors, and \(B=P^{-1}\). The inverse entry \(B(v,u)\) vanishes unless
\(u_t=v_{t+1}\) wherever \(v_t=0\); on the support its magnitude is \(2^{z(v)}\), with \(z(v)\) counting latent zeros before the guard. As in the exact inverse rule, the sign at a latent 1 switches if \(u_t=v_{t+1}\). Using the support equalities at the zero bits, the total sign exponent modulo 2 is
\[
 \sum_{t:v_t=1}(1+u_t+v_{t+1})=v_0+v_d+\sum_t u_t.
\]
In particular each pair of outputs \(u,u'\) differing only at bit 0 has opposite inverse signs whenever both coefficients are present.

Partition all outputs into these \(N/2\) pairs. For row \(v\), define \(b_{v,j}=B(v,u_j)-B(v,u'_j)\). If \(v_0=0\), a pair hits the support at at most one end and there are \(2^{d-z(v)}\) live pairs. If \(v_0=1\), both ends are present or absent together, and there are \(2^{d-z(v)-1}\) live pairs. Accordingly,
\[
 \sum_j b_{v,j}^2=2^{d+z(v)+v_0}.
\]
The absolute sum of every column of \(B\) is at most \(2N\). For a direct proof, sum inverse magnitudes from the guard backwards with masses \(x_t,y_t\) for fixed next latent 0 and 1; the new masses are \(2x_{t+1}\) or \(2y_{t+1}\) depending on \(u_t\), and \(x_{t+1}+y_{t+1}\). Each mass can grow by at most a factor two in maximum norm, starting at \((1,0)\) or \((0,1)\). Thus \(\|b_{\cdot,j}\|_1\le4N\) as well.

## A large packing that stays inside the simplex

Write \(W_v=2^{z(v)/2}\), \(Z=\sum_v W_v=(1+\sqrt2)^d\), and \(T=\sqrt N Z\). Take a baseline latent law \(p_0\) equal to the half-mixture of the law \(W_v/Z\) and the all-zero latent word. Its output \(q_0=Pp_0\) is at least \(1/(2N)\) at every address (the all-zero word has independent fair outputs regardless of the guard).

For independent fair signs \(\sigma_j\) let
\[
 q_\sigma=q_0+a\sum_j\sigma_j(e_{u_j}-e_{u'_j}),\qquad
 p_\sigma=p_0+a\sum_j\sigma_j b_{\cdot,j},\qquad a=K\varepsilon/T,
\]
where \(K\) is a sufficiently large absolute constant. These are signed vectors of mass one, and \(Pp_\sigma=q_\sigma\). The row variance identity and the usual subgaussian Rademacher bound give
\[
 \Pr\{p_\sigma(v)<0\}\le \exp(-c_1/\varepsilon^2)
\]
uniformly in \(v\): its baseline coordinate is at least \(W_v/(2Z)\) and its perturbation standard deviation is at most \(a\sqrt{2N}W_v\). A union bound makes the event that the whole vector is a valid latent law have probability at least \(0.9\) when \(\varepsilon\le c/\sqrt d\), with \(c\) chosen small relative to \(K\). This is exactly where the precision condition enters.

For independent \(\sigma,\tau\), the expected \(\ell^1\) distance between their latent laws is at least \(c_2 a T\): each row of the Rademacher difference has absolute first moment at least a constant times its standard deviation by the fourth-moment bound. Summing over \(v\) uses the actual weights \(W_v\), not a worst inverse column. The distance as a function of all signs has bounded differences at most \(8aN\) for each of \(N\) signs, so
\[
 \Pr\{\|p_\sigma-p_\tau\|_1<c_3 aT\}
 \le \exp(-c_4 T^2/N^3).
\]
Choose \(K\) so that \(c_3 aT>4\varepsilon\). Conditioning each draw on validity divides this failure bound by at most \(0.9^2\), rather than trying to union-bound invalidity over the packing. It follows by a union bound over pairs of independently drawn valid laws that a packing of size \(\exp(c_5 T^2/N^3)\) exists, with pairwise TV distance greater than \(2\varepsilon\). In particular the packing entropy grows like a constant times \(((1+\sqrt2)^2/4)^d\).

## Observation cost and the separating exponent

Every packed output law has coordinate perturbation of absolute size \(a\) and \(q_0\ge1/(2N)\), hence
\[
 D_{\mathrm{KL}}(q_\sigma\Vert q_0)
 \le \sum_u (q_\sigma(u)-q_0(u))^2/q_0(u)
 \le 2a^2N^2.
\]
For a uniformly drawn packing member, the mutual information from \(n_{\rm samples}\) independent outputs is at most \(2n_{\rm samples}a^2N^2\), since comparing all observations against \(q_0^{\otimes n_{\rm samples}}\) upper bounds mutual information. To learn TV error \(\varepsilon\) with probability at least \(2/3\) is to decode that member with at least the same probability by nearest packing member. The elementary entropy form of Fano then requires \(\Omega(\log|\mathcal F|)\) mutual information (the error bit plus the name of a wrong member contribute at most \(\log2+\frac13\log|\mathcal F|\) to conditional entropy). Combining gives
\[
 n_{\rm samples}\gg \frac{T^4}{\varepsilon^2 N^5}
   =\frac{(1+\sqrt2)^{4d}}{\varepsilon^2 8^d}.
\]
Thus the lower base above four comes from a large family of many common perturbations, not from squaring the largest inverse-TV direction. Using just a pair would not realize the packing-entropy factor.

## Finite replay

The code checks 699,048 exact inverse entries and 2,044 row identities through width nine, including both guards and the column-sum bound independently of the probability proof.

```js
const bit=(x,t)=>(x>>>t)&1, pc=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
function inv(v,u,a,d){
 const z=v+(a<<d);let c=1;
 for(let t=0;t<d;t++){
  if(!bit(z,t)){if(bit(u,t)!==bit(z,t+1))return 0;c*=2;}
  else if(bit(u,t)===bit(z,t+1))c=-c;
 }
 return c;
}
function audit(){
 let rows=0,entries=0;
 for(let d=1;d<=9;d++)for(let a=0;a<2;a++){
  const n=1<<d,cols=Array(n).fill(0);
  for(let v=0;v<n;v++){
   let norm=0,k=0;const z=d-pc(v);
   for(let u=0;u<n;u+=2){
    const p=inv(v,u,a,d),q=inv(v,u+1,a,d);
    if(p&&Math.sign(p)!==(-1)**((v&1)+a+pc(u)))throw Error('sign');
    if(q&&Math.sign(q)!==(-1)**((v&1)+a+pc(u+1)))throw Error('sign');
    cols[u]+=Math.abs(p);cols[u+1]+=Math.abs(q);
    norm+=(p-q)**2;k+=Number(p!==q);entries+=2;
   }
   if(norm!==2**(d+z+(v&1))||k!==2**(d-z-(v&1)))throw Error([d,a,v,norm,k]);
   rows++;
  }
  if(Math.max(...cols)>2*n||cols.reduce((u,v)=>u+v,0)!==n*n)throw Error('columns');
 }
 return {rows,entries,base:(1+Math.SQRT2)**4/8};
}
console.log(audit());
```
