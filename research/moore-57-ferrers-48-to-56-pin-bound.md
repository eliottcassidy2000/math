# A hypothetical degree-57 Moore guard would need 48 to 56 pins

The [Petersen/Hoffman–Singleton lasting pin cost](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md) rises from two to six. For a hypothetical degree-57 diameter-two Moore graph, every mixed repair needs **at least 48 pins**, and **56 moved pins suffice**. No graph enumeration, vertex-transitivity assumption, or existence claim is used.

The guard criterion only needs the following directions, as in the [hereditary balance proof](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md): a surviving induced hexagon can be exposed by future unchanged pins, and a surviving forest gives lasting balance. Since the original graph has girth five, all hexagons are induced.

## A hexagon-free remainder has at most 917 vertices

Write m for its order and a for its mean degree. Nonbacktracking paths of length three from a fixed vertex have distinct endpoints: two distinct such paths with the same endpoints and disjoint interiors form a hexagon, while intersecting interiors give a triangle or square. Those paths also cannot end back at the root or at one of its neighbors. Thus if the minimum degree is at least two, then

    m >= 1+a+a(a-1)^2.                                             (1)

For the irregular path count, start on a uniform directed edge, make two moves by choosing uniformly among continuations not backtracking, and take entropy. Uniform oriented-edge measure is stationary, and the logarithm of the number of resulting paths is at least log(ma)+2 E log(deg(V)-1), with the endpoint V sampled by degree. Jensen for x log(x-1), convex for x>=2, makes the expectation at least log(a-1). This is the short nonreturning-walk argument of [Alon–Hoory–Linial](https://www.math.tau.ac.il/~nogaa/PDFS/ahl1.pdf), applied here without assuming pentagons absent.

For the adjacency matrix A of the Moore graph, A^2=56I−A+J, so the eigenvalues off the constant space are 7 and −8. Subtract the constant component from the indicator of the remainder and apply the Rayleigh lower bound. This gives a>=65m/3250−8=m/50−8. For m>=918 this lower bound is >10. At m=918, the right-hand side of (1) at a=m/50−8 is >918. The derivative with respect to m is (3a^2−4a+2)/50>1 thereafter, so no larger m can work. The minimum-degree hypothesis for this argument holds in all cases used below.

## The overlaps actually make the obstruction stronger

With budget B, let k moved (independent) vertices delete their closed neighborhoods and let s=B−k unchanged vertices delete additional sites. A surviving vertex can see at most one neighbor in each moved star: two would form a square with the center. It can likewise lose at most one neighbor per unchanged pin. Hence its degree is at least delta=57−B.

For each vertex w outside the moved set, let t_w count its moved neighbors. Define D=sum_(t_w>0)(t_w−1). The moved stars overlap pairwise, since moved vertices are nonadjacent and have a unique common neighbor. Adding the k stars one by one gives D>=k−1. A vertex w with t_w>=2 has at least delta surviving neighbors. Exactly t_w of its neighbors are moved. None of those t_w centers can block any of its other neighbors, since that would form a triangle. Each of the other k−t_w centers blocks at most one neighbor of w, by uniqueness of a common neighbor, and the unchanged pins delete at most s more. This proves the bound.

Each survivor has exactly k incidences with the moved neighborhoods among its neighbors, one per center by the diameter-two property. A neighbor w with t_w>1 was counted t_w times even though it is only one deletion. Summing these returned degrees across surviving vertices yields

    a >= delta + delta*D/m.

With B<=47 one may pad to B=47 by unchanged pins, or use the same bounds with fewer. Equation (1) requires m<=917. To delete at least 2333 vertices needs k>=41 even with the crude union bound 58k+s<=57k+47. Hence D>=40, delta>=10, and a>=10+400/917. The right-hand side of (1) is then >940, a contradiction. Accordingly 47 pins never suffice.

## The pencil gives an upper witness

At a root v, move every neighbor but one, say u. The moved vertices are pairwise nonadjacent. The remaining vertices are u and the 56 vertices on its branch at distance two from v: a vertex in a branch has a unique neighbor in the first layer, and no edges within its own branch. They form a star, so 56 moves suffice. In this *same rooted pencil*, omitting two centers instead of one leaves their branches joined by a perfect matching, because a vertex has exactly one neighbor on each other branch (girth five gives at most one and degree gives equality). The two surviving centers and any two matched pairs give a hexagon. Omitting additional centers retains this obstruction. Thus 56 is sharp among moved-only subpencils, not necessarily among arbitrary mixed placements.


## Follow-up: 51–56, with an all-moved requirement at 51

Keep the valid short-path inequality (1): pentagons are legal, so a girth-seven shortcut would be invalid. Incorporate [Shannon's charge bound](https://github.com/eliottcassidy2000/math/blob/e0c198d084351e23856cca3fdc01e9bc6bcf4e81/research/moore-guard-overlap-credit-degree57-lower-bound.md) on unchanged reads: charge at most min(57s,sm), so the corrected degree lower bound is the maximum of m/50−8, delta, and 57−k−min(57s,sm)/m+delta D/m.

A rooted concentration cap narrows the entire search. If k0 moved pins lie among the neighbors of any root and q=B−k0 remain, at least two omitted branch centers survive, since q other pins can each delete at most one center and B<=55. Each of those two branches can lose at most one leaf per extra pin (a move on that branch would delete its center; a move elsewhere can hit only one leaf in the branch). If q<=27, at least two of the 56 cross-matching edges survive, giving a hexagon. Hence k0<=B−28 in every neighborhood. When this argument uses q<=27 the root is already deleted, so it cannot itself serve as an extra pin.

Let t be the largest common-neighbor block of moved vertices. Counting pairs gives D>=ceil(k(k−1)/t). As in [Weil's overlap-gap argument](https://github.com/eliottcassidy2000/math/blob/058e737851d1fb5519b5a13a41dbf2e57c3c6108/research/weil-moore-57-pin-lower-bound-51-overlap.md), a largest block contributes t−1 directly, and every pair linking that block to its complement is charged separately: another block meets the largest in at most one vertex, so its contribution t_w−1 pays for all these cross pairs. Hence D>=t(k−t)+t−1. Minimize the maximum of the two bounds over 2<=t<=B−28. Using the spectral 917 cap, the resulting pentagon-safe screen excludes B=50, and at B=51 admits only 51 moves with residual order 673–917. These are arithmetic candidates, not constructions. The following exact replay pads smaller budgets with useful unchanged pins, and skips k<2 because even the elementary union bound cannot then approach 917.

```js
for(const B of [50,51]){
 const survivors=[],T=B-28,d=57,n=3250;
 for(let k=2;k<=B;k++){
   const s=B-k,bits=[];
   for(let t=2;t<=Math.min(k,T);t++)bits.push(Math.max(t*(k-t)+t-1,Math.ceil(k*(k-1)/t)));
   const Dmin=Math.min(...bits);
   for(let m=1;m<=917;m++){
     const D=k*58+s-n+m;
     if(D<Dmin)continue;
     const denom=50n*BigInt(m);
     const a=BigInt(Math.max((m-400)*m,50*(d-B)*m,
       50*((d-k)*m-Math.min(d*s,s*m)+(d-B)*D)));
     if(denom**3n+a*denom**2n+a*(a-denom)**2n<=BigInt(m)*denom**3n)
       survivors.push([k,m]);
   }
 }
 console.log(B,survivors.length,survivors[0],survivors.at(-1));
}
```
