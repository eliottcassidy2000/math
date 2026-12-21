# The crowded Pell menu has a uniform core and a Pareto wing

This sharpens the target-coordinate width in the [countable allocation theorem](https://github.com/eliottcassidy2000/math/blob/54b49b9f75b82d2175908e18914f3b875b361f70/research/heraclitus-erdos367-countable-clustered-pell-menu.md). It concerns the marked calibration for Erdős #367, not the density of Pell witnesses or a bound for #367 itself.

Let β>0, s=1/(1+β), and give each point of C·({0} ∪ {h^(-β):h≥1}) its closed radius-1/8 interval. Write R=(4βC)^s, U=C^s, and b=(4β)^(-βs). Draw X uniformly from the union of those intervals. Then X/U converges in distribution to a mixture:
- weight s: uniform on [0,b];
- weight 1−s: Pareto on [b,∞), with survival (b/u)^(1/β).

In fact the CDF error is uniformly O_β(1/R). For β=1 the weights are both 1/2, b=1/2, and the cumulative distribution is u on [0,1/2] and 1−1/(4u) thereafter.

## Derivation

Let h be the first index with C(h^(-β)−(h+1)^(-β))≤1/4. The mean-value theorem places R in [h−1,h+1] for sufficiently large C. The union consists of h−1 disjoint intervals and the filled interval [−1/8,C h^(-β)+1/8]. Its length is W=h/4+C h^(-β). The scaled measure from the filled interval is linear up to b+O_β(1/R), since C h^(-β)/U=b+O_β(1/R). Its mass is s+O_β(1/R). Above that interval, at most one isolated interval can straddle a threshold uU. Apart from that O(1/R) mass and another O(1/R) for integer rounding, the upper tail counts the centers greater than uU. The threshold index is (C/(uU))^(1/β)=R(b/u)^(1/β); each center contributes length 1/4. The isolated-band survival is therefore [R/(4W)](b/u)^(1/β)+O_β(1/R) uniformly above the filled interval. Since R/(4W)=1−s+O_β(1/R), this proves the profile including near the joining point. The two densities agree at the join: s/b=(1−s)/(βb).

## First finite-size correction

The same cutoff minimizes f(k)=k/4+C k^(-β) over positive integers, since f(k+1)−f(k) is the gap test. The continuous minimum is at R and f(R)=(1+β)bU. Uniformly as R grows,
```
W = (1+β)bU + (β+1)/(8R) · dist(R, ℤ)^2 + O_β(R^(-2)).
```
Indeed f''(R)=(β+1)/(4R) and f'''=O_β(R^(-2)) on [R−1,R+1]. Taylor-expand at the integer minimizer h for a lower estimate using |h−R|≥dist(R,ℤ), and at a nearest integer for the upper estimate. No convention for ties is needed. Thus the width has no order-one error term, and its first finite-size correction is controlled by rounding the threshold rather than by the CRT address.

The two regions give an explicit version of the [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinction: knowing the coarse allocation yields a uniform core, while keeping individually addressable bands yields a heavy-tailed outer component.

```js
const rows=[];
for(const beta of [.25,1,2,4]){
 const s=1/(1+beta), C=1e5, R=(4*beta*C)**s, U=C**s, cut=(4*beta)**(-beta*s);
 const h=Math.ceil(R-.5);let H=Math.max(1,h-3);
 while(C*(H**(-beta)-(H+1)**(-beta))>.25)H++;
 const W=H/4+C*H**(-beta), w0=R/4+C*R**(-beta);
 const corr=(beta+1)/(8*R)*(H-R)**2;
 if(Math.abs(W-w0-corr)>(beta+1)*(beta+2)/(24*(R-1)**2))throw Error('Taylor');
 const cdf=x=>{let r=Math.min(C*H**(-beta)+.125,x*U)+.125;
 for(let k=1;k<H;k++){let y=C*k**(-beta);r+=Math.max(0,Math.min(x*U,y+.125)-(y-.125));}
 return r/W;};
 for(const x of [cut/2,cut,2*cut,4*cut]){
  const F=x<=cut?s*x/cut:1-(1-s)*(cut/x)**(1/beta);
  if(Math.abs(cdf(x)-F)>2/R)throw Error('scaled profile');
 }
 rows.push({beta,R,H,residual:W-w0-corr});
}
console.log(rows);
```
