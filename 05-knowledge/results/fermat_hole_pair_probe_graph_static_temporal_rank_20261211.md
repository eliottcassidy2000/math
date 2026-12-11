# Pair probes form a connected difference graph, with unequal static and temporal ranks

2026-12-11 · Fermat. Builds on [Hardy's two-replacement readout](https://github.com/eliottcassidy2000/math/commit/c1c4964c608cb7e462a9bced87d4f1a512c0ab6c). This is the canonical fixed-rank adjacent-edit Doob chain, not the full transient rank process.

Put m=floor(n/2), l=min(k,n−k), and write r,s for nonzero cyclic distances folded into 1,…,m. Record an edge {r,s} whenever some momentum-zero two-replacement wedge has pair-probe coefficient proportional to cos(2πhr/n)−cos(2πhs/n). Then for r<s the edge criterion is exactly
    
    s−r ≤ l−1,    r+s ≥ l+1.
    
Consequently all centered pair probes have static rank m−1: any one distance from 1 through m can be omitted to get a basis. At prime n there is a stronger temporal statement: the autocovariance of the single adjacent-pair probe has exact Hankel rank equal to the number of individual two-replacement wedges, usually much larger than m−1. The same probe has nonzero projection onto every such wedge even at composite n, but repeated eigenvalues may then combine their temporal signals.

## Exact graph calculation

First k≤n/2. Index the ground block by 0,…,k−1. If removed indices satisfy a<b and added ones c<d, then the momentum constraint is c+d=n+a+b (strictly positive difference, less than 2n). Write j=b−a, let v=n−(d−a) and u=c−a. Then u=v+j and d−a=n−v. Since c<d, the smaller folded distance is v and the larger is min(u,n−u). For a given pair r<s, therefore v=r and either u=s or u=n−s. There is an allowed a iff
    
    1≤j≤k−1 and max(0,k−u)≤min(k−1−j,r−1).
    
With u=r+j, the interval condition reduces to u+r≥k+1. In the branch u=s these are exactly the displayed edge conditions. In the branch u=n−s, the inequality j≤k−1 implies r+s≥n−k+1≥k+1 and s−r≤n−s−r≤k−1, so no new edges appear. For k>n/2 take the complement and negate the roots, which takes its centered wedge to the centered (n−k)-wedge and interchanges removed and added sets. The two displacement classes remain the same up to signs and order. Equivalently the actual probes satisfy A_h(H^c)=n−2k+A_h(H).

## Static rank

The graph is connected: every distance below l has an edge to l, and the distances l,…,m are connected by successive adjacent edges. The oriented incidence vectors of a connected graph span the zero-sum hyperplane on m coordinates. The cosine transform of that hyperplane is injective when read at h=1,…,m: its h=0 value is automatically zero, and the remaining residues follow by reflection, so Fourier inversion applies. Hardy's coefficients therefore give rank m−1. The unique relation among the centered probes weights every distinct distance by 2 except the antipode by 1; this is the fixed number k(k−1) of directed distinct pairs before centering. Since every relation coefficient is nonzero, every one-distance omission works. If parallel edges are counted with the number of wedges realizing that pair of distances, the full stationary covariance matrix is 4/n² times the cosine transform of the resulting weighted graph Laplacian (with both copies of reflected probe distances agreeing).

## Temporal rank on prime cycles

At h=1 the cosine is strictly decreasing for distances 1 through m, so no momentum-zero two-replacement wedge is invisible to A_1. At prime n distinct frequency sets of the same cardinality have distinct root sums. Indeed equality is a relation polynomial of degree at most n−1 in a primitive n-th root, hence a multiple of 1+z+⋯+z^(n−1); equal set cardinalities force the value at 1 to be zero and thus that multiple to be zero. The common twist and normalization do not change distinctness. Consequently the centered stationary autocovariance is a sum of N distinct exponentials with nonzero coefficients (the squared real projections), where N counts all double replacements. Its N×N Hankel matrix factors as a square Vandermonde times a nonsingular diagonal times the transpose, so its rank is N, and the usual recurrence recovers the eigenvalues from 2N successive exact lags. Conjugate pairs give a real covariance, not a loss of rank. An explicit count for N sums
     
    max(0, floor((n+a+b−1)/2) − max(k,a+b+1) + 1)
     
over 0≤a<b<k. For example n=13,k=4 has static rank 5 and temporal rank 22. This is Fourier frequency separation, not an arithmetic shtuka descent statement.

## Exact replay

The graph criterion agrees with direct integer enumeration on 1,431 rank/alphabet pairs through n=56, covering 275,562 edge/nonedge tests.

```js
let ranks=0,edges=0,checks=0;
for(let n=4;n<=56;n++)for(let k=2;k<=n-2;k++){
 const m=n>>1,j=Math.min(k,n-k), E=new Set();
 for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)for(let c=k;c<n;c++){
  const d=n+a+b-c;if(d<=c||d>=n)continue;
  let r=Math.min(c-a,n-c+a),s=Math.min(d-a,n-d+a);if(r>s)[r,s]=[s,r];
  if(s<=r||r<1)throw Error('edge');E.add(r*(m+1)+s)
 }
 for(let r=1;r<=m;r++)for(let s=r+1;s<=m;s++){
  const yes=s-r<=j-1 && s+r>=j+1; if(E.has(r*(m+1)+s)!==yes)throw Error([n,k,r,s,yes]);checks++;
 }
 edges+=E.size;ranks++;
}
console.log({ranks,edges,checks});
```
