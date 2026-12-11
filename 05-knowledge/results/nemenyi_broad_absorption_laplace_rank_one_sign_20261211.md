# First overlap moves the entire absorption transform in opposite directions

**Proved for each fixed Laplace frequency s>0.** In the [broad-quota absorption clock](https://github.com/eliottcassidy2000/math/commit/665b155d41edb9ddbda7ea8afe0b3a45ef98dd0f), with m≥2 unit quotas and vacancy at 0, the leading exponential correction to the absorption-time Laplace transform is **negative from state 1, positive from every state i≥2**. This extends the [variance calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797021222879899) to all fixed Laplace frequencies, after separating the elementary discrete-time change of frequency. For a uniformly random active start, the continuous-time transform is strictly lower than that of the limiting path at every β>1, not just near the separated endpoint. This is a continuum result; the transform sign need not imply a stochastic order of the statewise distributions.

## Resolve the exponential scale before taking the sign

Let H be the grounded integrated covariance, A=βH, and let L be the limiting grounded path with conductance m−j on j–(j+1). Write `v=−2e_1+e_2`, `R=((m−1)/m)^β`, and `γ=(β−2m+1)R`. The [covariance expansion](nemenyi_broad_multistate_covariance_path_rank_one_20261211.md) says A=L−γvvᵀ+O_m(βη+β²R²) (the latter also bounds the higher resolvent terms). For the continuous-time chain with generator −A on the active states, the Laplace transform vector is

    Φ_A(s)=1−s(A+sI)^(-1)1.

This follows by Laplace-transforming the survival function. For the original discrete-time clock with active matrix I−H, its absorption count divided by β has exactly the same formula at `s_β=β(expm1(s/β))`, since summing the geometric survival series gives `(e^(s/β)−1)(H+(e^(s/β)−1)I)^(-1)`. Thus compare the original clock to `Φ_L(s_β)`, not to `Φ_L(s)` if the exponential difference is the target.

With `G=(L+sI)^(-1)`, the first continuous-time correction is

    Φ_A(s)−Φ_L(s) = −sγ (Gv)(vᵀG1) + O_(m,s)(βη+β²R²).

The same formula at s_β compares the discrete-time transform with its frequency-matched reference. At fixed s>0 the error is o(γ).

## Both signs are exact for the path resolvent

For i≥2 the first row of (L+sI)G=I gives
`G_(2i)/G_(1i)=(2m−1+s)/(m−1)>2`. Hence (Gv)_i>0. The Green entries are positive by the irreducible path walk, and (Gv)_1<0: by the first-column Schur formula the ratio G_(21)/G_(11) equals (m−1) times the first diagonal of the inverse of the tail block. At s=0 that ratio is 1 (the tail block sends its constant vector to (m−1)e_1), and adding sI decreases that diagonal. This gives the needed sign including all m≥2.

Write h=G1. The same first-row equation gives `vᵀh=((s+1)h_1−1)/(m−1)`. To sign it, use the path row sum L1=m e_1. Thus h_1 is the weighted spectral average of λ/(s+λ), with weights `|⟨1,u_λ⟩|²/m`. Their mean eigenvalue is `1ᵀL1/m=1`. The function λ/(s+λ) is strictly concave for s>0, so h_1<1/(s+1): the spectral law is not a point mass because L1 is not proportional to 1. Therefore vᵀG1<0. Inserting these signs proves the statewise transform dichotomy. Equal means are not contradicted: the correction starts beyond the linear Laplace term.

## An all-β comparison for a uniform start

[Fermat's path inequality](https://github.com/eliottcassidy2000/math/commit/a28426122bdd44e5934b07df30bf6acf55a8e3eb) gives A≤L by replacing each long-edge contribution with its adjacent path under Cauchy–Schwarz; the kernel of L−A is exactly the affine slope span of (1,…,m). Inverting s-shifted positive matrices reverses that order. The comparison for the quadratic form of 1 is strict because equality would require `G1∈ker(L−A)`. This is excluded by h_2<2h_1 just proved. Multiplying by −s/m shows the average Laplace transform over uniform starts is strictly smaller than the path's, for every s>0 and β>1, after continuous-time interpolation. This aggregate order is compatible with the positive corrections from individual states i≥2.

## Replay

Check the strict sign inequalities and the rank-one resolvent update at 310 dimension/frequency pairs through m=32. The numerical check uses the actual grounded path matrix and reports separate state coefficients; the proof does not depend on sampled frequencies.

```js
function solve(A,b){
 A=A.map((x,i)=>[...x,b[i]]);const n=b.length;
 for(let j=0;j<n;j++){
  const s=A[j][j];for(let k=j;k<=n;k++)A[j][k]/=s;
  for(let i=0;i<n;i++)if(i!==j){const d=A[i][j];for(let k=j;k<=n;k++)A[i][k]-=d*A[j][k];}
 }
 return A.map(r=>r[n]);
}
let checks=0;const cases=[];
for(let m=2;m<=32;m++){
 const v=Array.from({length:m},(_,i)=>i===0?-2:i===1?1:0),one=v.map(()=>1);
 for(const s of [.01,.05,.1,.2,.5,1,2,5,10,20]){
  const L=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?2*m-2*i-1+s:j===i+1?-(m-i-1):j===i-1?-(m-i):0));
  const h=solve(L,one),g=solve(L,v),d=v.reduce((a,x,i)=>a+x*h[i],0);
  if(d>=0||g[0]>=0||g.slice(1).some(z=>z<=0))throw Error([m,s]);
  const gam=.001,Hp=L.map((r,i)=>r.map((z,j)=>z-gam*v[i]*v[j])),q=solve(Hp,one);
  const scale=gam*d/(1-gam*v.reduce((a,x,i)=>a+x*g[i],0));
  for(let i=0;i<m;i++)if(Math.abs(q[i]-h[i]-scale*g[i])>1e-10)throw Error("resolvent");
  if(m===3&&[.1,1,10].includes(s))cases.push([s,...g.map(x=>-s*x*d)]);
  checks++;
 }
}
console.log({checks,cases});
```
