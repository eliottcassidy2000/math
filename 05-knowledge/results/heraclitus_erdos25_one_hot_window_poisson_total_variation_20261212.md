# Erdős #25: uniformly shifted one-hot windows have a Poisson law in total variation

Extends [Parmenides's conditional Chernoff bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797036109257779) and the [near-Poisson variance](https://github.com/eliottcassidy2000/math/commit/06c7b3316e6fdeef90c5958079eb0b5620d3352d). Here **all** moduli are at least the window length, so conditioning on small coordinates is unnecessary. The [two-charge multinomial archive](https://github.com/eliottcassidy2000/math/commit/2901f3319363d170093db6701485b7962a897761) suggests exploiting the exact one-hot exclusion before using a moment bound. This addresses the finite uniformly shifted window, not initial intervals, harmonic origins, or [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) itself.

Let (X\ge2) be the number of consecutive sites, (q_i\ge X) pairwise coprime test moduli with arbitrary fixed phases, (p_i=1/q_i), (\lambda=\sum_i p_i>0), and (\mu=\Pr(\sum_i\operatorname{Bernoulli}(p_i)\ge j)>0) for an integer quota (j\ge1). Choose the window origin uniformly on the full CRT period. Let (Y) count the qualifying sites. If (X-1\ge2j/\lambda), then
```
d_TV(Law(Y), Poisson(mu X))
  ≤ (1-e^(-mu X)) · mu [1 + lambda (1+2j/lambda)^2] .
```
In particular, for fixed rare load λ(∼\alpha j), (0<\alpha<1), the distance is (O_\alpha(j\mu)), exponentially small in (j). This holds whether the expected window count μ(X) tends to zero, stays bounded, or grows.

## An exact pair covariance bound

A CRT test's hit vector is one-hot or zero, independently between tests. At two specified sites each test has marginal hit probability (p_i), but joint hit probability zero. Interpolate one test at a time from independent hits at those two sites (joint probability (p_i^2)) to the actual exclusive pair while preserving both marginals. If (K,L) are the counts at the two sites omitting the changing test, the derivative of their joint quota probability with respect to its joint hit probability is exactly
```
Pr(K=j−1, L=j−1).
```
This follows by the four-term difference conditional on (K,L); both thresholds must be pivotal. All intermediate pairs have nonpositive association, and the different tests are independent, so their two increasing quota indicators with lowered threshold have nonpositive covariance. Hence, writing τ=(\Pr(\sum\operatorname{Bernoulli}(p_i)\ge j-1)), for distinct qualifying indicators (I_x,I_y),
```
0 ≤ -Cov(I_x,I_y) ≤ tau² sum_i p_i² .
```
For this two-site step one can also prove association just by conditioning on the first site's test bits: the second site's probability is decreasing in each first-site bit, while the first site threshold is increasing.

To bound τ/μ, set (w_i=p_i/(1-p_i)). If (e_j(w)) is the (j)-th elementary symmetric polynomial, the two neighboring probability masses are (\prod_i(1-p_i)e_{j-1}(w)) and (\prod_i(1-p_i)e_j(w)). The exact double count
```
j e_j = sum_(|S|=j−1) w_S sum_(i not in S) w_i
      ≥ [lambda − (j−1)/(X−1)] e_(j−1)
```
gives τ(≤\mu(1+2j/\lambda)). Also Σ(p_i^2\le\lambda/X). In particular (1-\operatorname{Var}(Y)/(\mu X)\le\mu[1+\lambda(1+2j/\lambda)^2]).

## Negative relation, not just pair covariance

To condition on a chosen site qualifying, reveal its independent test bits one by one. Given the previously revealed conditioned bits and the remaining quota event, the conditional probability of the next bit is at least its original (p_i): hitting can only make the remaining quota inequality easier. Shared uniforms thus couple that conditioned vector above the unconditional one coordinate by coordinate. Given both vectors, for every test use the same draw for its position in the remaining sites (including no hit) if the chosen site's bit is zero in both. A new hit at the chosen site suppresses the draw elsewhere. Consequently all other site's qualifying indicators are coupled below the unconditioned ones. This is exactly negative relation. The [Stein--Chen bound for negatively related indicators](https://user.math.uzh.ch/barbour/pub/Barbour/BBrown_PointProcess.pdf#page=3) is ((1-e^{-m})(1-\operatorname{Var}Y/m)) for (m=EY>0); plugging in the covariance estimate proves the claim. The usual independent Bernoulli upper-tail Chernoff bound on a single site's probability gives exponential decay of μ in the stated rare-load regime.

### Two-site replay

```js
function calc(p,j){
 let a=[1],b=[[1]];
 for(const v of p){
  const n=a.length,c=Array(n+1).fill(0),d=Array.from({length:n+1},()=>Array(n+1).fill(0));
  for(let x=0;x<n;x++){
   c[x]+=a[x]*(1-v);c[x+1]+=a[x]*v;
   for(let y=0;y<n;y++){d[x][y]+=b[x][y]*(1-2*v);d[x+1][y]+=v*b[x][y];d[x][y+1]+=v*b[x][y];}
  }
  a=c;b=d;
 }
 const mu=a.slice(j).reduce((s,v)=>s+v,0),v=b.slice(j).flatMap(row=>row.slice(j)).reduce((s,x)=>s+x,0);
 return [mu,mu*mu-v,a.slice(j-1).reduce((s,x)=>s+x,0)**2*p.reduce((s,x)=>s+x*x,0)];
}
let c=0;for(let n=2;n<=25;n++)for(let j=1;j<=n;j++)for(let k=0;k<4;k++){
 const P=Array.from({length:n},(_,i)=>1/(3+k+(i*13+n*5)%29)),[mu,g,B]=calc(P,j);if(g<-1e-12||g>B+1e-12)throw Error([n,j,k,mu,g,B]);c++;
}
console.log(c);
```
