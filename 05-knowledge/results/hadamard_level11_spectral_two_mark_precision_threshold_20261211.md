# The spectral cutoff for two asynchronous Tate marks is the sum of their precisions

December 11, 2026. Combine the [spectral coefficient-depth posterior](lagrange_level11_spectral_middle_lattice_extinction_law_20261211.md), the [root-pair orbit law](https://github.com/eliottcassidy2000/math/commit/57b3d7f982027a30e276a6a44faa073146c08dba), and the [two-depth readout](hadamard_level11_asynchronous_joint_critical_false_positives_20261211.md). In the deep determinant sector, fix a nonsquare spectral discriminant residue \(D\) of valuation \(t\), at precision greater than \(t\). At marked endpoint depths \(1\le n\le m\), there is a positive prime-density fraction with candidates at *both* endpoints exactly when
\[
                             n+m\le t.
\]
This is a false-positive event throughout: a nonsquare discriminant has no infinite branches. The bound detects a sum of the two marks rather than just the larger of them.

Write \(d=\min(v_5(b),v_5(e),v_5(c))\) in the divided middle quadratic. Under the fixed spectral conditioning, the exact joint probability is
\[
       \Pr(d\ge m)+\frac16\Pr(n\le d<m,\ d\le t-m).
\]
If \(d\ge m\), both tests see the zero polynomial. If \(d<n\), both read the primitive reduction, which cannot have two different directions for a nonsplit spectrum: distinct simple projective roots would both lift by Hensel. For \(n\le d<m\), the shallow endpoint is full and the deeper one reads the unique primitive double direction if the residual discriminant has positive valuation. If \(t=2d\) is nonsquare there is no primitive root and this case never contributes. At \(t>2d\), that direction is uniform among the six directions. Indeed \(d\ge1\) here, so after division the prior on primitive coefficients is invariant under the projective integral change of basis; fixing \(D\) preserves the invariance. The deeper root exists exactly through depth \(m=t-d\), by the spectral extinction law from completing the square. This proves the formula.

Either surviving case needs \(t\ge n+m\). Conversely for \(n<m\) and \(t\ge n+m\), the posterior atom \(d=n\) has positive mass, and \(t>2n\). For \(n=m\), the posterior atom \(d=n\) also has positive mass when \(t\ge2n\), including a nonsquare unit after division in the boundary case \(t=2n\); the zero polynomial at that measured depth is enough.

## Boundary layer and split contrast

If \(t=n+m+\ell\) with \(\ell\ge0\) fixed and \(m-n\to\infty,\ n\to\infty\), the contributing interval is \(n\le d\le n+\ell\), with no \(d\ge m\) possible. The coefficient-depth posterior there is asymptotic to \((12/7)5^{-d}\) uniformly over the fixed-length interval. Therefore
\[
             \Pr(L_nR_m>0)\sim
          \frac{5}{14}\,5^{-n}\big(1-5^{-(\ell+1)}\big).
\]
On the surviving event the depth surplus \(d-n\) has a truncated geometric law with weights proportional to \(5^{-j}\), \(0\le j\le\ell\). Each event in this calculation fixes finite test precisions, so uses the actual prime-density model before taking the asymptotic limit.

For a fixed square spectral residue of even valuation \(t\ge2\), write \(h=t/2\). The corresponding probability is
\[
 \Pr(d\ge m)
 +\tfrac16\Pr(n\le d<m,\ d<h)
 +\tfrac13\Pr(n\le d<m,\ d=h)
 +\tfrac1{15}\Pr(d<n,\ d=h).
\]
At depth \(d<h\) both true branches share the same first direction, while at \(d=h\) they occupy a uniform unordered pair out of 15. A single mark catches this pair with probability \(1/3\); two named marks catch it with probability \(1/15\). The formulas deliberately distinguish spectral splitting from the actual marked directions.

## Exact finite census in the deep determinant sector

~~~js

function census(M,D,n,m,wantN,wantD){
 const p=5, N=5**n, K=5**m;let total=0,both=0;
 for(let e=0;e<M;e+=p)for(let b=0;b<M;b++)for(let c=0;c<M;c++){
   if((e*e+4*b*c-D)%M)continue;total++;
   let L=false,R=false;
   for(let y=0;y<N;y+=p)if((b*y*y+e*y-c)%N===0){L=true;break;}
   if(!L)continue;
   for(let y=0;y<K;y+=p)if((b+e*y-c*y*y)%K===0){R=true;break;}
   if(R)both++;
 }
 if(both*wantD!==total*wantN)throw Error([M,D,n,m,total,both]);
 return [M,D,n,m,total,both];
}
console.log([census(125,50,1,1,1,3),census(625,125,1,2,1,16),census(625,125,2,2,0,1)]);

~~~
