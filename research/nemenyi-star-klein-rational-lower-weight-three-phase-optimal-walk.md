# Three-phase fastest-walk law on the Klein panel, including guaranteed rational completions

2026-12-22. The [uniform Klein graph](https://github.com/eliottcassidy2000/math/blob/e5239ee93b3e89ef0d288bd8c42197e3a2f68818/research/nemenyi-star-independent-twist-rank11-klein-quadric-local-panel.md) and [geometric continuation target](https://github.com/eliottcassidy2000/math/blob/59f8a3be270450ff8069d028beddd278b0d8e1b9/research/nemenyi-star-klein-continuation-weighted-optimal-gap.md) are different limits of one exact theorem. Use [the guaranteed rational completion family](https://github.com/eliottcassidy2000/math/blob/19abb0bb4c1b97c92d1f52ce635c85114ee14ab4/research/shannon-star-two-step-rational-torsion-shadow-lagrangian-completion-lower-law.md) with rank11 socle t0=5,6,7, hence Lag(t0−3)=15,135,2295. On the known local graph this gives optimal absolute spectral gap **124377/636484 = 0.195412610529…**. This target samples the certified rational subfamily; actual additional rational final choices remain uncounted.

## Phase theorem
Let a,b,c be positive total stationary masses on the 15 portals A, 4080 inactive clique vertices B, 140 exterior vertices C. All A vertices must have equal individual mass, all C vertices equal individual mass; B masses may differ. Put s=a/b,t=c/a. For 0<s≤1/100 and 0<t≤10 exact optimum has three phases, with SLEM R=1−gap:
- **Free balanced:** t≤s. p=1/(1+t), q=1/(1+s), R²=t/((1+s)(1+t)).
- **Saturated balanced:** s≤t≤T(s)=(1+2s)/(4−s). p=(1−s)/(1−st), q=(1−t)/(1−st), R²=[t(1−3s+st)+s²]/(1−st)².
- **Saturated positive:** t≥T(s). p=(2+s)/(1+(4+s)t), q=(1+2t)/(1+(4+s)t), R=1−(1+s+st)/(1+(4+s)t).

Here p is C→A, q A→B. At phase boundaries the formulas agree. This region contains all three actual targets. All claims concern the local panel only, not the unenumerated exterior low-socle spaces.

### Quotient lower bound
Compression of a reversible transition matrix to the three shore constants in its stationary inner product has matrix
    [1−sq,sq,0; q,1−q−tp,tp; 0,p,1−p],
with 0≤p≤1, 0≤q≤1−tp. The two nontrivial roots have sum 2−(1+s)q−(1+t)p and product 1−(1+s)q−(1+t)p+(1+s+st)pq.
For fixed p, increasing q subtracts a positive semidefinite rank-one edge Laplacian. The best q balances the absolute magnitudes if possible (root sum zero), otherwise take the upper feasible q. Without feasibility constraints on q the balancing curve gives R²=1−(1+s+st)p(2−(1+t)p)/(1+s), minimized at p*=1/(1+t), q*=1/(1+s). These are feasible iff t≤s, proving the first phase.

For t>s but t≤T(s), balance is feasible iff p≥p0=(1−s)/(1−st)>p*. The radius increases on that interval. Before p0, optimal q=1−tp and the positive nontrivial root dominates. On this affine boundary the largest nontrivial eigenvalue is convex. Its global minimum along the extended real boundary occurs at the midpoint-potential allocation p_m=(2+s)/(1+(4+s)t), q_m=(1+2t)/(1+(4+s)t): fixed test f=0,1,2 on B,A,C gives an energy independent of p and at p_m is an eigenvector with largest nontrivial eigenvalue 1−g_m, g_m=(1+s+st)/(1+(4+s)t). Indeed the other root is −g_m, strictly smaller even if the extended matrix is not stochastic. Thus the convex eigenvalue is nonincreasing up to p_m. The inequality p_m≥p0 is precisely 1+2s−(4−s)t≥0. This proves the optimal balancing point in phase two.

For t≥T(s), the same midpoint potential gives unconditional gap upper bound g_m: its stationary-centered variance in unnormalized masses is a+4c−(a+2c)^2/(a+b+c), energy≤a. The midpoint allocation is now stochastic and g_m≤1/2, so its quotient SLEM is 1−g_m. This proves phase three.

### Fine-mode attainment
Implement the quotient using C→A uniformly across the three points of its line, reverse by detailed balance. Send A→B in proportion to B weights, B→A uniformly; residual internal mass is a weighted heat bath on B, uniform heat bath on A (if any), and uniform heat bath on each C K4. All supported moves are actual edges/holds. B zero-sum and within-bundle zero-sum modes vanish. Line incidence kernel modes have eigenvalue 1−p. The fourteen nonconstant point-line mode pairs have roots of
    λ²−(1−p)λ−(2/7)t p²=0.
This uses NN^T=6I+J and equal C and A weights. It remains to show their positive root is below R; its negative root has lesser magnitude. In phase one, R²≥t/1.01², (1−p)R≤t√t≤0.1t, and (2/7)t p²≤2t/7, so the polynomial is positive at R. In phase two, T(s)<.26, R²≥.97t, R<.52 and 1−p≤s≤t; hence the polynomial at R is ≥(.97−.52−2/7)t>0. In phase three, write D=1+(4+s)t, K=1+s+st, P=2+s. Multiplying the polynomial at R by D² gives (4t−s)(1−st)−(2/7)t(2+s)², positive for .25≤t≤10 and s≤.01 since st≤.1. Thus all hidden modes are below the bound, not just the three-shore compression.

## Actual guaranteed rational case
a=2025, b=617760, c=2100. Therefore s=.003277972…, t=1.037037… lies in the saturated-positive phase. p=.3888691625, q=.5967282760, quotient roots 1−g and −g with g=124377/636484. Largest complementary eigenvalue .6772856383 < .8045873895. For comparison the uniform case is in this same phase (gap .027053788…), geometric-continuation case is in saturated-balanced (gap .927375498…). The three measures are not interchangeable.

## Three remote archive mechanisms
- [June lonely-runner binding-speed and perfect-short reduction](https://github.com/eliottcassidy2000/math/commit/1e79315c5717f838cdb5cff62d884c5b2f135f80) places exact constraints at the switching boundary, rather than imposing an unproved global minimax equalization. Here equality and its failure are separated by the two explicit phase curves.
- [March normalized wiggly tournament residual](https://github.com/eliottcassidy2000/math/commit/772130c742801f6e1e7a2ec2edd9a3216f9a9ea0) separates row mass from symmetric normalized edge structure; the shared adjacency here supports radically different stationary targets and optimal allocations.
- [March no-good-deletion three-cycle bottleneck census](https://github.com/eliottcassidy2000/math/commit/44a571b93c82274800e8953ac149daaa748f0333) finds all sampled exceptional n=9 tournaments split into three disjoint cyclic blocks. The useful mechanism is identifying the actual bottleneck partition before optimizing or deleting; here the portal partition is proved from incidence rather than inferred from the sample (no tournament equivalence asserted).

## Replay
```js
let bad=0,maxRatio=0;
for(let i=1;i<=100;i++){
  let s=i/10000;
  for(let j=1;j<=2000;j++){
    let t=j/200,T=(1+2*s)/(4-s),p,q,R;
    if(t<=s){p=1/(1+t);q=1/(1+s);R=Math.sqrt(t/((1+s)*(1+t)))}
    else if(t<T){p=(1-s)/(1-s*t);q=1-t*p;R=Math.sqrt(1-(1+s+s*t)*p*q)}
    else{p=(2+s)/(1+(4+s)*t);q=(1+2*t)/(1+(4+s)*t);R=1-(1+s+s*t)/(1+(4+s)*t)}
    let z=(1-p+Math.sqrt((1-p)**2+8/7*t*p*p))/2;
    maxRatio=Math.max(maxRatio,z/R);
    if(z>R+1e-9||q+t*p>1+1e-9||p>1+1e-9)bad++
  }
}
return {bad,maxRatio};
```
200,000 parameter checks, zero failures, max hidden/root ratio 0.98482367835 on grid; the inequalities above establish the full continuous region.
