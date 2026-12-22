# Fastest continuation-weighted reversible walk on the Klein panel

2026-12-22. Combine the [rank11 incidence panel](https://github.com/eliottcassidy2000/math/blob/e5239ee93b3e89ef0d288bd8c42197e3a2f68818/research/nemenyi-star-independent-twist-rank11-klein-quadric-local-panel.md) with the [exact geometric continuation weights](https://github.com/eliottcassidy2000/math/blob/e8e3047fa65beaee3f7b6ccb93495a7839bcfc83/research/heraclitus-erdos-star-top-projection-continuation-nullity-law.md). Uniform target had optimal gap 0.027053788...; the continuation-weighted target has exact optimal absolute gap **0.927375498459...**, over 34 times larger. This is a weighted sampling theorem on the known local graph, not a count of rational final choices.

Individual weights w5=25837.5 (exterior), w6=45717277.5 (active and ordinary inactive), w7=699195247357.5 (31 rare inactive). Marked incidence gives all 15 active hyperplanes socle6. Let a=15 w6, b=4049 w6+31 w7, c=140 w5, s=a/b, t=c/a. Define
    p0=(1−s)/(1−st), q0=1−t p0,
    R=sqrt(1−(1+s+st)p0 q0).
Then optimal absolute gap is 1−R. Numerically p0=.9999687952, q0=.9947253536, R=.07262450154.

## Upper bound on the achievable gap
Compress any reversible P to constants on the three sets B (inactive), A (active), C (exterior), in the weighted inner product. The induced stochastic matrix is
    [1−sq, sq, 0;
     q, 1−q−tp, tp;
     0,p,1−p].
Feasible p∈[0,1], q∈[0,1−tp]. The two nontrivial eigenvalues have trace T=2−(1+s)q−(1+t)p, product D=1−(1+s)q−(1+t)p+(1+s+st)pq. Compression cannot increase the spectral gap. Each variable increases a positive semidefinite rank-one edge Laplacian, so for fixed p the optimal q balances the two magnitudes (T=0) when feasible; otherwise take q=1−tp. The balancing curve is feasible iff p≥p0. On that curve the radius squared is 1−(1+s+st)p(2−(1+t)p)/(1+s); it is increasing for p≥p0 because t>s gives p0>1/(1+t).

On the boundary q=1−tp for p≤p0, T≥0, so the objective is the largest nontrivial eigenvalue of a self-adjoint affine family, hence convex. At p0 the positive eigenvector, with C-value 1, has A-value fA=(R−1+p0)/p0 and B-value fB=sq0 fA/(R−1+sq0). Direct bounds from the exact rational inputs give 0.07<fA<0.08 and −0.00001<fB<0. Thus its derivative along that boundary is proportional to −c[(1−fA)^2−(fA−fB)^2], strictly negative. The supporting Rayleigh line at p0 proves the objective is strictly larger to its left. This establishes the exact optimal quotient and hence the global lower bound R on spectral radius.

## Attainment without assuming equitable fine modes
For each C vertex, send probability p0/3 to each of its three A neighbors. Set reverse probabilities by detailed balance, so total A→C is tp0; send probability q0 from each A vertex to B in proportion to individual B weights. Every B vertex sends total sq0 to A uniformly. Residual B mass is assigned to the full weighted heat bath on B; residual C mass is uniform within its K4 including the current vertex. No A-A transitions or holds. The chain is reversible, with exact continuation weights. The block-constant modes are 1,±R.

The B mean-zero modes and C bundle-internal mean-zero modes vanish. On the 35 line constants the 20-dimensional incidence kernel has eigenvalue 1−p0. The other 14 nonconstant point/line pairs have eigenvalues solving λ²−(1−p0)λ−(2/7)t p0²=0: the point-line incidence singular value sqrt6 and four lifts give the coefficient, using w5/w6=3t/28. Their magnitudes are below 0.04, strictly below R>0.07. This exhausts all 4235 dimensions. Thus the weighted optimum is attained, and drastically faster than the uniform target even though the majority of geometric continuation mass sits on a tiny subset of the clique.

## Three archival mechanisms
- [March wiggly row-sum and detailed balance](https://github.com/eliottcassidy2000/math/commit/b0bc5be0c3eff57bbdd6535ea750bc4e454746ad): separate physical move support from the stationary fiber count; here marked continuation mass replaces literal tiling multiplicity.
- [June LRC conductance-blind far-pair resonance](https://github.com/eliottcassidy2000/math/commit/841ab1d94942388ab796808fec49f1faa54e02df): same coarse conductance need not control hidden modes, so the full incidence complement is tested via NN^T, rather than asserting the quotient is sufficient.
- [March flip-chain Walsh spectrum](https://github.com/eliottcassidy2000/math/commit/ff1b389f6ff3ae8f73959ebc6c631bfbb01276ee): decompose hidden modes by actual invariant subspaces before comparing their rates. The present 14 two-dimensional modes are incidence singular modes, not individual arc Walsh eigenvectors.

## Arithmetic replay
```js
const w5=25837.5,w6=45717277.5,w7=699195247357.5;
const a=15*w6,b=4049*w6+31*w7,c=140*w5,s=a/b,t=c/a;
const p=(1-s)/(1-s*t), q=1-t*p, R=Math.sqrt(1-(1+s+s*t)*p*q);
const fA=(R-1+p)/p, fB=s*q*fA/(R-1+s*q);
const std=(1-p+Math.sqrt((1-p)**2+4*(2/7)*t*p*p))/2;
if(!(s<t&&p>1/(1+t)&&fA>.07&&fA<.08&&fB<0&&fB>-.00001&&std<.04&&R>.07&&1-p<R))throw Error("bounds");
return {a,b,c,s,t,p,q,R,gap:1-R,std,fA,fB};
```
All displayed decimal inequalities have wide margins and can also be checked by squaring rational bounds. The result is independent of unenumerated rank11 spaces: additional vertices could alter the stationary distribution and optimal flow.
