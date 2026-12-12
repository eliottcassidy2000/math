# The dyadic hexagonal shadow loses exactly half its required cyclotomic factors

[Shannon's geometric rigidity](https://github.com/eliottcassidy2000/math/commit/5ce84d61aaac1aab026a5eacaa70a60d9a212ef5) rules out fixed tags at the optimal slope for core cutoffs divisible by four. In the dyadic case there is an independent arithmetic proof with an exact factor census.

Fix ℓ=2^s, and let S_ℓ=Δ_ℓ−Δ_(ℓ−1) be the 3ℓ²-site shadow from [the two-core proof](https://github.com/eliottcassidy2000/math/commit/e2cae7901960b3470e64d95120c5727e33a7c317). For a projection (x,y)↦ax+by, remove the common 2-power from the tags. The projected shadow polynomial has precisely the cyclotomic factors of orders 2,4,…,2^s among all nontrivial 2-power orders. A tile of size 3ℓ² needs at least 2s such orders, twice as many. Thus any fixed admissible tag pair at dyadic P≥8 has strictly worse slope.

## Laurent polynomial recursion

Write F_m(X,Y)=Σ_((x,y)∈S_m) X^x Y^y. The points of S_m have each of x,y,x+y between −m+1 and m. Splitting by the parity pair (x,y) shows that S_(2m) consists of disjoint copies

    2S_m,    2S_m−e₁,    2S_m−e₂,    −2S_m+e₁+e₂.

Consequently on the unit circle

    F_(2m)(X,Y) = (1+X⁻¹+Y⁻¹) F_m(X²,Y²) + XY conjugate(F_m(X²,Y²)).

Assume X,Y have joint order 2^t (at least one is primitive at that order). If F_m(X²,Y²) is nonzero, vanishing forces |1+X⁻¹+Y⁻¹|=1. Indeed the two summands must have the same magnitude. Writing X=e^(iα),Y=e^(iβ), the magnitude squared minus one is 8cos(α/2)cos(β/2)cos((α−β)/2). Thus one of X,Y,Y/X is −1. Permuting the homogeneous weights (1,X,Y) lets us take Y=−1. This changes F by only a nonzero scalar and a reparameterization: the formal three-coordinate address sum of every shadow vector is one.

For t≥2 in that exceptional case, X has order 2^t. Set z=X². The recursion vanishes iff F_m(z,1)=zF_m(z⁻¹,1). The coefficient of z^j in F_m(z,1) is 2m−|j| for −m+1≤j≤m, and zero otherwise. Subtracting its reflection about j=1/2 gives exactly

    F_m(z,1) − zF_m(z⁻¹,1) = z^(1−m)(1−z^m)^2/(1−z).

So Y=−1 creates a zero only when 2^(t−1) divides m. At t=1 all nontrivial signs give zero as soon as ℓ is even, since the four parity fibers have the same size. The base F₁=1+X+Y has no zero on 2-power roots; three equal-length terms could cancel only by forming an equilateral triangle. Induction now gives vanishing exactly when t≤s. A common 2-power in the tags just shifts those factors up the tower.

## Why full packing would need more factors

For fixed tags, [the cycle-mean characterization](https://github.com/eliottcassidy2000/math/commit/34a177539b3f31a1d98fce3e5f2ab659fee3d6d3) makes the optimal center density periodic. If it were 1/(3ℓ²), the same centers would tile with the projected shadow, since all shadow differences are forbidden center differences. For a period L the Fourier product of the two masks vanishes at each nontrivial root of unity of order dividing L. In particular each of the v₂(L) distinct cyclotomic polynomials Φ_(2^j) must divide one or other mask. Each costs a factor of two on evaluating at 1, since the distinct monic factors divide integrally. The center mask has cardinality L/(3ℓ²), and can pay for at most v₂(L)−2s such orders. So the shadow must pay for at least 2s. Its exact census gives only s.

This proves strict loss for each fixed pair, not a uniform positive gap over all fixed pairs. In fact projections (x,y)↦x+(W+3)y at ℓ=2 and W a multiple of six have periodic lattice packings of slope at most 12+36/W: keep W columns of the index-12 lattice and repeat every six rows. The strips do not overlap under projection. Thus 12 is the infimum of the fixed-tag slopes even though no single fixed pair attains it.

The replay tests the exact root vanishing criterion by residue multiplicities on 2,550 dyadic instances.

```js
const tri=k=>Array.from({length:k+1},(_,i)=>Array.from({length:k-i+1},(_,j)=>[i,j])).flat();
function shadow(l){
 const M=new Map();
 for(const [x,y] of tri(l))for(const [u,v] of tri(l-1))M.set([x-u,y-v].join(),[x-u,y-v]);
 return [...M.values()];
}
let tests=0;
for(let s=0;s<=4;s++){
 const l=1<<s,S=shadow(l);
 if(S.length!==3*l*l)throw Error('size');
 for(let t=1;t<=8;t++){
  const q=1<<t,half=q/2;
  for(let b=0;b<q;b++){
   const C=new Uint16Array(q);
   for(const [x,y] of S)C[(x+b*y)&(q-1)]++;
   const zero=C.slice(0,half).every((z,i)=>z===C[i+half]);
   if(zero!==(t<=s))throw Error({s,t,b,zero});
   tests++;
  }
 }
}
console.log({tests});
```
