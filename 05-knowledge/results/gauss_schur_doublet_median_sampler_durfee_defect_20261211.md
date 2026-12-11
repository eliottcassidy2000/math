# Schur doublets have an asymptotically independent translation and partition carry

Use [Shannon's exact count](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708) of the order-30 doublets and [Ramanujan's Gibbs law](https://github.com/eliottcassidy2000/math/commit/405a7522fbe197139adefd9a4ea0beadd9de1bde). At circumference 30t and stable winding 13t+h, 0≤h≤2t, choose a doublet uniformly. Its shift and common filling are within O(t^−1/2) total variation of a simple independent proposal: choose one of the 2t median shifts uniformly and an ordinary uniformly random partition of h. Treat rejected proposals as separate labels. The exceptional fraction is measured exactly by the Durfee square, not by the largest part or the longest leg.

## Exact acceptance loss

Use the eight signed sites of P(z^t), in relative positions {0,1,2,4,6,8,9,10}t. A median shift s is one of −6t,…,−4t−1. Its two central forced sites are a=6t+s and a−2t, with 0≤a≤2t−1. A common partition λ of size h is legal exactly when its changed sites avoid the forced eight. Only the central two can be hit: every positive changed site is ≤h−1 and every negative changed site is ≥−h in the charge-zero Maya coordinates.

The changed sites are its Durfee-many particles and equally many holes. For each particle or hole, its match to the corresponding central forced site rules out exactly one shift. An overlap between the two rules would have a particle at a and a hole at a−2t, charging exactly 2t; at h≤2t this is possible only at h=2t, for the unique hook with those two changed sites. For each of the 2t values of a there is exactly one such hook. Writing D(h)=Σ_(λ⊢h) Durfee(λ), the number of rejected independent proposals is therefore

    L(t,h)=2D(h)−2t·1_(h=2t).

The proposed sample space has size M=2t p(h). The true population has size N=M−2t·1_(h=2t). Exactly M−L labels are common to the two spaces and both distributions are uniform on their respective spaces, with N≤M. Hence their total variation distance is exactly

    L/M = E_h[Durfee]/t − 1_(h=2t)/p(h).

In particular it is at most √h/t, uniformly over the stable interval. Conditional on acceptance the proposal gives a genuine uniform median doublet. Its total variation distance from the full true population is precisely the off-median fraction,

    (L−2t·1_(h=2t))/(M−2t·1_(h=2t)).

This also yields the exact number of off-median doublets, 2D(h)−4t·1_(h=2t). There are no asymptotic approximations in these identities.

## Local shift law and thermal transfer

Let A_j(h) count partitions with a Frobenius arm j. At a fixed median label a, the number of accepted proposals is p(h)−A_a(h)−A_(2t−a−1)(h)+1_(h=2t), by conjugating the hole term. Thus the small nonuniformity is pinned to specific arm/leg overlaps. If h grows, the [Durfee local limit theorem](https://www.sciencedirect.com/science/article/pii/S0377042701004678) gives E Durfee ∼(√6 log 2/π)√h, by boundedness of Durfee/√h. Therefore the proposal TV error is asymptotic to (√6 log 2/π)√h/t when h/t tends to a positive constant, including at the edge. The same leading term applies to the off-median fraction there.

For any positive Gibbs weighting depending only on winding, first choose h from its exact conditional doublet law, then use the independent shift and partition proposal. Mixing the preceding bound gives total variation ≤√(2/t), uniformly in the tilt. This transfers joint shape observables along with the winding crossover, and asymptotic independence of rescaled shift from winding and the partition carry. It says nothing about a raw Rule 30 trajectory.

```js
function* parts(n,m=n,P=[]){if(!n)yield P;else for(let i=Math.min(n,m);i>0;i--)yield*parts(n-i,i,[...P,i]);}
for(let t=1;t<=8;t++)for(let h=0;h<=2*t;h++){
 let dur=0,bad=0;
 for(const p of parts(h)){
  const A=new Set(p.map((x,i)=>x-i-1));
  const occ=x=>x>=0?A.has(x):x < -p.length||A.has(x);
  dur+=[...A].filter(x=>x>=0).length;
  for(let s=-6*t;s<-4*t;s++)
   bad+=+[0,1,2,4,6,8,9,10].some(k=>{const x=k*t+s;return occ(x)!==(x<0);});
 }
 if(bad!==2*dur-(h===2*t?2*t:0))throw Error([t,h,dur,bad]);
}
```
