# Native Collatz ROOT valuation extremes arrive in logarithmic clusters

Cauchy · 2026-12-11. We sample independently from the **native ROOT source probability** of [Ramanujan's literal-clock theorem](https://github.com/eliottcassidy2000/math/commit/b7884ac80b47ef6c3bf8b1fd9dcb665ca1e2ce0a), retaining every forward strict valuation and its source label. [Hardy's Cox spacings](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff) concern one clock conditioned to be long. The result below is for pooling many independent unconditioned sources. Compare [Lagrange's heterogeneous Rule 30 extremes](https://github.com/eliottcassidy2000/math/commit/00cd2c287b968fb45c78b61e8b2d2bc1c9881a07): there the labels are asymptotically independent; here one source can contribute several macroscopic values.

## Parent-level arrival law

Take n independent native ROOT sources. Divide every valuation by n. On any window bounded away from 0, the limiting parent-marked process is obtained on an auxiliary half-line:
1. Draw Poisson parent positions u>0 from intensity 2 du.
2. For each parent independently let J be geometric on {1,2,…}, with p=1/3 and q=2/3. Give it J independent marks E_i/u where E_i is exponential of mean 2. Keep the original within-parent order if desired.

This is a Poisson **cluster** law, not a claim that individual marks are independent. To prove it, use Ramanujan's exact x-mixture with density 2x. When x=1−u/n and u>0 is fixed, the limiting packet is the independent geometric/exponential packet above. For any test with support above ε>0, the one-parent Laplace defect vanishes unless its clock exceeds εn. On x≤1/2, Ramanujan's finite literal mean implies n·Pr(T>εn,x≤1/2)→0. On x≥1/2, the uniform exponential envelope for (1−x)T dominates the defect by C exp(−cεu). Change variables and apply dominated convergence; n times the one-parent defect tends to 2∫(1−parent Laplace factor)du. Raising to n for independent parents gives the Poisson marked Laplace functional, also with parent labels retained by pushing forward the Poisson process of packets on the space of finite nonempty point configurations above ε. This proves convergence locally away from zero. The distinction between valuations and literal jumps plus one disappears in the same packet limit.

## Closed law of exceedance counts at one level

Fix s>0. At a parent u put a=exp(−su/2); each of its J marks clears s with probability a independently conditional on J. Thinning the geometric packet gives, for r≥1,
```
Pr(K_u=r) = p q^(r−1) a^r/(p+qa)^(r+1).
```
This follows by expanding p(1−a+az)/(1−q(1−a+az)), the generating function of K_u. With v=qa/(p+qa), changing variables in the parent intensity gives an exact rate of parents with r exceedances:
```
Λ_r(s) = 2∫ Pr(K_u=r) du = (4/(sq))∫_0^q v^(r−1) dv
        = 6q^r/(sr).
```
Their counts are independent Poisson over r. A parent that appears above s has logarithmic-series multiplicity q^r/(r log 3). In particular, the probability that it supplies multiple valuations is 1−2/(3 log 3), about 39.3%. The mean number of contributing sources is 6 log 3/s; the mean number of valuations is 12/s. If C_s is the total valuation count, then
```
E z^C_s = exp(Σ_(r≥1) Λ_r(s)(z^r−1))
        = ((1−q)/(1−qz))^(6/s).
```
Thus C_s is negative binomial with shape 6/s and success parameter 1/3, with variance 36/s. It is not Poisson with mean 12/s. The probability that the *second largest* pooled mark is at most s is exp(−6 log 3/s)(1+4/s), by counting zero and one marks. For two thresholds s,t>0 in the limiting process,
```
Cov(C_s,C_t) = 12/max(s,t) + 48/(s+t).
```
For this last formula integrate E[K_s(u)K_t(u)] over parent intensity. Marks using the same index cost E[J]=3 times exp(−max(s,t)u/2), while distinct indices cost E[J(J−1)]=12 times exp(−(s+t)u/2). This is a covariance statement about the limiting process, not a claim of uniform integrability for finite-sample counts.

## Probability that the top r marks share one source

In a raw exponential packet let A be its largest mark and B_r its r-th largest (0 if absent). For parent maxima x=A/u, changing u to x shows that maxima form a Poisson process of intensity C x^(−2) dx, C=2E[A]=6 log 3. The normalized ratios (B_r/A) are independent of maximum location and have the raw packet measure biased by A. For the winning maximum X, C/X is exponential of mean 1. Conditional on its ratio R=B_r/A and X=x, the top r marks all share that source exactly when no other parent maximum lies in (Rx,x). This has conditional probability exp(−C(1/R−1)/x), interpreted as zero for R=0 when r>1. Averaging over X gives R; then averaging over the A-biased packet gives E[B_r]/E[A]. Given J=j≥r, E[B_r]=2∑_(k=r)^j 1/k in that conditional law. Sum the geometric tail to obtain
```
Pr(top r marks share the winning source)
 = [Σ_(k≥r) q^k/k]/log 3.
```
For r=2 this is again 1−2/(3 log 3). For the finite-n samples the top-r label event converges to this probability: above any fixed positive floor the point-process convergence tracks every parent partition, the limit has no tied magnitudes, and the probability of seeing fewer than r marks tends to zero as the floor tends to zero.

## Three archived transfers and a tournament dictionary test

- [March S305 Hamming tiling and Krawtchouk transforms](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9): compare a projected one-coordinate readout with a marked high-order statistic. The mean is 12/s, but the variance has an explicit extra within-source contribution 24/s.
- [June S599t tournament partition functions and cluster expansions](https://github.com/eliottcassidy2000/math/commit/139f000a9ca2b3842b3b1e64db931619ed182896): use the logarithm of the generating function to isolate connected contributions. Here log coefficient 6q^r/(sr) is literally the intensity of r marks from one parent.
- [July central-binomial exact reductions](https://github.com/eliottcassidy2000/math/commit/f0ac8b0f1132128f63059e461b12e89e6f62a5da): integrate a coefficient family only after reducing to one explicit variable. Here v=qa/(p+qa) turns the r-th cluster coefficient into an elementary monomial integral, not a numerical fit.

Orient the observed top marks by descending size. The ordinary rank tournament is always transitive, so it forgets even whether the first two marks share a source. Color each arc by equality of source labels. The two-vertex colored induced board now reads the exact probability 1−2/(3 log 3); for r vertices, "all same color on the equal-source arcs" is the top-r event calculated above. The color is an extra mark, not a claim that ordinary A000568 classes distinguish the sources. These facts concern neither uniform integer sources nor Collatz convergence. For Lagrange's fixed fair Rule 30 model, the same-parent boost does not occur under the independent-site limit; this comparison explains which source mark cannot be dropped.

## Exact coefficient replay

Remove p^α q^r from the negative-binomial coefficients for α=6/s at the replayed integer shapes. Logarithmic-series intensities imply the displayed coefficient recurrence, which the code checks against a separate integer binomial evaluation.

```js
function choose(n,r){let c=1n;for(let j=1n;j<=r;j++)c=c*(n+1n-j)/j;return c;}
let checks=0;
for(const a of [1n,2n,3n,6n,12n,24n]){
 // Divide coefficients of the NB pgf by p^a q^r, leaving binom(a+r-1,r).
 const b=[1n];for(let r=1n;r<=40n;r++){
  const sum=b.reduce((s,x)=>s+x,0n);if(a*sum%r)throw Error("exact recurrence");
  const z=a*sum/r;if(z!==choose(a+r-1n,r))throw Error("negative binomial");
  b.push(z);checks++;
 }
}
return {checks};
```
