# The full square-root hub profile for overlapping query banks

[Euler's edge-trimming criterion](https://github.com/eliottcassidy2000/math/blob/0308c8a4c9985b3a36a7a1ecfb621d6a1e1e471e/research/euler-overlapping-selector-poisson-after-trimming-hubs.md) allows some large degrees when they own few physical pairs. There is a separate vertex-trimming rule, and for star forests an exact law even when many edge-owning hubs survive both rules. Work in the [same near-full shared selector model](https://github.com/eliottcassidy2000/math/blob/a6d3469dd251ed77655103656c6072f051e61e77/research/gilbreath-overlapping-selector-availability-poisson-and-hubs.md). Let r/√N→λ>0 and sample the r missing intervals uniformly. The longer suffix obstructions still have probability o(1), so count missing edges in the distinct physical pair graph.

## Vertex trimming, even when it removes linearly many pairs

If a set H meets every edge changed between two graphs on the same physical intervals, their missing-edge counts under the same fixed-size sample differ only if some member of H is missing. The total variation distance is therefore at most min(1,r|H|/N). Combine this with the edge-trimming bound by taking the smaller estimate when both are available. In particular o(√N) exceptional vertices can be discarded even if they own a positive fraction of all pairs. A path with an added universal hub retains the path Poisson limit although its edge density tends to 2 rather than 1. This also shows that a first moment need not pass to the limit.

## A compound Poisson law for arbitrary star degrees

Suppose the pair graph is a disjoint union of stars (isolated vertices are allowed), whose leaf counts are d_j. Form the finite edge-weighted measure
\[
\nu_N=\frac{1}{N}\sum_j d_j\,\delta_{d_j/\sqrt N}
\]
on the compactified half-line [0,∞]. Suppose it converges weakly to ν. If X counts missing pairs, its limiting probability generating function, for 0≤z≤1, is
\[
\exp\left[-\lambda\int_{[0,\infty]}
  \frac{1-e^{-\lambda(1-z)x}}{x}\,d\nu(x)\right],
\]
with kernel value λ(1−z) at x=0 and 0 at x=∞. Thus edge mass at zero contributes ordinary Poisson singles, mass at a finite nonzero x contributes batches, and mass at infinity contributes no event to the weak limit, even though it contributes to the exact expectation before taking the limit. Taking z=0 gives the bank's survival probability.

This is a compound Poisson law: the rate of size-k batches is the integral of λe^(−λx)(λx)^k/(k!x) over finite positive x, with the extra contribution λ²ν({0}) for k=1. Its limit mean is λ²ν([0,∞)), with infinity *excluded*. The fixed-size sample has expected edge count tending to λ²ν([0,∞]), including infinity.

### Proof

First omit each vertex independently with probability p~λ/√N. In a star, if the center is missing, its contribution is Binomial(d_j,p); otherwise zero. Its generating-function factor is 1−p[1−(1−p(1−z))^(d_j)]. Put a_j=p[1−(1−p(1−z))^(d_j)]. Then |a_j|≤p and Σa_j≤p²Σd_j≤p²N=O(1). Consequently the error on replacing the log product by −Σa_j is bounded by O(pΣa_j)=o(1).

Writing x=d_j/√N, that sum is √N p times the integral against ν_N of (1−exp(−b_N x))/x, where b_N=−√N log(1−p(1−z))→λ(1−z). The kernel extends continuously to both ends of [0,∞] and converges uniformly (it is 1-Lipschitz in b_N). This proves the displayed limit in the independent model.

For the exact-size model, bracket it by independent deletion with mean counts r±N^(3/8). These random counts have standard deviation O(N^(1/4)); with probability tending to one they lie on their required sides of r. Construct all missing sets on the same uniform permutation, taking the initial segment of the desired length. Since z^X is nonincreasing in the missing set for z∈[0,1], the two independent generating-function limits squeeze the fixed-size limit, and both use the same λ. The limit is continuous at z=1 and is the generating function of the indicated compound Poisson distribution.

The critical equal-star example has ν=δ_1 and gives survival exp[−λ(1−e^−λ)]. Uniformly small stars with limiting edge mass c give exp(−cλ²). A single star with N−1 leaves has ν=δ_∞, survival tends to one, but its exact expected missing-pair count tends to λ².

## Exact finite check

For a star with d leaves the bivariate coefficient polynomial is (1+y)^d+y(1+yz)^d: the powers of y and z record missing vertices and missing pairs, respectively. Multiply these polynomials and take the coefficient of y^r, divided by binom(N,r). The checker compares this recurrence against direct omission enumeration for 42,240 masks of heterogeneous forests.

```js
const audit = ()=>{
function c(n,k){if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function audit(d){const N=d.reduce((s,x)=>s+x+1,0), es=[];let off=0, rows=[[1n]];
 for(const m of d){for(let j=1;j<=m;j++)es.push([off,off+j]);off+=m+1;
 const b=Array.from({length:off+1},()=>Array(N+1).fill(0n));
 for(let i=0;i<rows.length;i++)for(let j=0;j<rows[i].length;j++)if(rows[i][j])for(let t=0;t<=m;t++){const z=rows[i][j]*c(m,t);b[i+t][j]+=z;b[i+t+1][j+t]+=z;}rows=b;
 }
 const ck=Array.from({length:N+1},()=>Array(N+1).fill(0n));
 for(let x=0;x<1<<N;x++){let m=0;for(let y=x;y;y&=y-1)m++;
 const h=es.filter(([i,j])=>(x>>i&1)&&(x>>j&1)).length;ck[m][h]++;}
 if(String(ck)!==String(rows))throw Error(d);return 1<<N;
}
return [[0,1,2,3],[3,3,3],[1,1,1,1,1,1],[0,0,5],[2,4,6]].reduce((n,d)=>n+audit(d),0);
};
if(audit()!==42240)throw Error('forest tally');
```

Archive links: [named-margin Smith chunks](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) transport mass by a physical size profile; [mixed Pascal masks](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) keep the location of the first change separate from an admissibility count; [critical-tilt wheel switching](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) motivates checking the discrete quota directly rather than equating it to an independent law. This is an optional-query model, not a prime-gap distribution.
