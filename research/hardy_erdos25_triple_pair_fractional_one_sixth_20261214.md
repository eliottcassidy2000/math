# Exact fractional guards for triples at diffuseness 1/6

[Hadamard's finite saturation formula](https://github.com/eliottcassidy2000/math/blob/0149658db61d248260a5b16931811da0b48f3df7/research/hadamard_erdos25_exact_finite_fractional_diffuse_guard_bills_20261214.md) gives an explicit general small-weight bound and the sufficient cap 1/28 for pairs guarding triples. A direct weighted triangle ansatz gives the sufficient cap **1/6** for this particular case.

Let w_i>0, s=Σ_i w_i≤1, and x_i=w_i/s. If max_i x_i≤1/6 then the exact fractional bill for covering all triples by pair guards is e_2(w)/3. Allowing single-prime guards does not lower this bill: replacing a singleton purchase by the same purchase on each pair extension preserves coverage and costs at most w_i Σ_(j≠i)w_j≤w_i. No assertion about the density in Erdős #25 follows.

The constant primal cover buys 1/3 of each pair. For equality, find nonnegative triple prices Y_ijk with Σ_(k≠i,j)Y_ijk=w_iw_j for each pair. Take
```
Y_ijk = s² x_i x_j x_k (H_ij+H_ik+H_jk).
```
Set H_ij=(z_i+z_j)/(1−2x_i−2x_j) for i≠j. Write c_ij=x_j/(1−2x_i−2x_j), c_ii=0, and A_i=Σ_j c_ij. Require
```
(1+A_i)z_i + Σ_j c_ij z_j = 1/2.
```
Then Σ_j x_j H_ij=1/2−z_i (using H_ii=0). Direct summation gives Σ_(k≠i,j)x_k (H_ij+H_ik+H_jk)=(1−2x_i−2x_j)H_ij+(1/2−z_i)+(1/2−z_j)=1. It remains to make z nonnegative.

The iteration z_i↦(1/2−Σ_j c_ij z_j)/(1+A_i) is a contraction in the supremum norm. The box from 0 to 1/[2(1+min A_i)] is invariant exactly when the upper row-sum spread is at most 1, or at least that condition suffices. Here is the needed bound. Put rho=max x_i≤1/6; compare x=x_i≥y=x_j, s0=x+y, d=x−y. Subtracting the two row sums gives
```
A_i−A_j
 = d [2 Σ_(ell≠i,j) x_ell/((1−2x−2x_ell)(1−2y−2x_ell))
      −1/(1−2s0)].
```
It is nonnegative: replace the two factors under the sum by (1−2x)(1−2y) and use (1−2s0)^2≥4xy, since s0≤1/3. For an upper bound put x_ell=rho in those denominators. This gives
```
F(s0,d) = 2d(1−s0)/[(1−2rho−s0)²−d²] − d/(1−2s0).
```
For fixed s0≤1/3 this is increasing in d: the derivative of the first term is at least 2/(1−s0), which is at least 1/(1−2s0). So maximize at y=0 if s0≤rho, or at x=rho if s0≥rho.

- For y=0, the expression is 2x(1−x)/[(1−2rho−2x)(1−2rho)]−x/(1−2x). Its derivative is nonnegative: the derivative of the first term is at least 2/(1−2x), and the derivative of the subtracted term is 1/(1−2x)², with x≤1/6.
- For x=rho, write it as (1−rho−y)[1/(1−4rho)−1/(1−2rho−2y)]−(rho−y)/(1−2rho−2y). Its y derivative is at most (−1−2rho+2y)/(1−2rho−2y)², strictly negative.

Both ranges therefore maximize at (x,y)=(rho,0). The bound becomes rho(1+2rho)/[(1−4rho)(1−2rho)]≤1 for rho≤1/6, since the difference between denominator and numerator is (1−rho)(1−6rho). This proves box invariance. Its fixed point has z≥0, so the triple prices are nonnegative and saturate the pair constraints. Their total is e_2(w)/3.

**Ceiling on a universal cap.** Four distinct near-equal weights rule out every universal cap greater than 1/4: a fractional triangle decomposition on four vertices would force all three opposite-edge sums equal, as every triangle contains exactly one edge from each opposing pair. For product weights, comparing two sums gives a nonzero product of weight differences if all four are distinct. Four reciprocals of sufficiently close distinct primes yield such a packet. The interval between 1/6 and 1/4 is not closed by this argument.

**Replay.** The numerical sidecar reconstructs the nonnegative triangle prices and checks 42,375 exact-target pair marginals on diffuse test banks. The analytical argument proves exactness; the floating-point replay is only a check.
```js
let checks=0,seed=587,err=0,spread=0;
const rng=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)/2**20;
for(let t=0;t<550;t++){
 const n=6+(t%14), raw=Array.from({length:n},()=>1+rng());
 if(t%2===0)raw[0]=raw.slice(1).reduce((a,b)=>a+b,0)/5;
 let S=raw.reduce((a,b)=>a+b,0),x=raw.map(v=>v/S);
 if(Math.max(...x)>1/6+1e-14)continue;
 const a=x.map((u,i)=>x.map((v,j)=>i===j?0:v/(1-2*(u+v))));
 const b=a.map(r=>r.reduce((u,v)=>u+v,0));
 spread=Math.max(spread,Math.max(...b)-Math.min(...b));
 if(spread>1+1e-12)throw Error("range");
 let z=x.map(()=>0);
 for(let j=0;j<150;j++)z=a.map((r,i)=>(.5-r.reduce((v,c,k)=>v+c*z[k],0))/(1+b[i]));
 const h=x.map((u,i)=>x.map((v,j)=>i===j?0:(z[i]+z[j])/(1-2*(u+v))));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let g=0;for(let k=0;k<n;k++)if(k!==i&&k!==j)g+=x[k]*(h[i][j]+h[i][k]+h[j][k]);
  err=Math.max(err,Math.abs(g-1));checks++;
 }
}
if(err>1e-12)throw Error("check");
console.log({checks,err,spread});
```
