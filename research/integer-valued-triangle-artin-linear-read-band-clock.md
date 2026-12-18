# Bounded-band Artin cubic comparison on a single fine grid

The [four irrational increment bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/39a452be6a3f554be24235fa4fb9e537830e310c/sources/split-witt-artin-two-axis-irrational-refinement-binomial-bank.md) holds read-count order fixed while improving the exponent's dependence on frequency radius. One can instead **put the radius cost into the sampling mesh**: for a given finite band, a single rational grid gives exp(−cN min(Δ²,1)) rejection, with no radius penalty in the exponent and just O((1+R)N) named reads. A slowly growing mesh density yields a deterministic schedule for every fixed spectrum.

## Positive uniform steps and the exact rejection window

Suppose the filtered response G(t) tends to sum_γ a_γ exp(iγt) with real absolutely summable a_γ, after Artin divisor location. For the finite-spectrum claim let all frequencies lie in [−R,R], with least separation Δ>0. Choose an integer M≥max(2,2R), and let U be uniform on the M grid points 0,1/M,…,(M−1)/M. Take x,y to be independent sums of K=floor(N/2) such steps. Use the deterministic weighted cubic comparison

    E[ G(x+y+s) conj G(x) conj G(y) ],

where the expectation abbreviates its exact finite positive weight bank, not a simulation. All inputs are at most N+|s|, and x,y tend to infinity in probability uniformly in M (each step has mean at least 1/4 and bounded support). Thus vanishing input error stays o(1). With frequency differences ξ=γ−η and ζ=γ−κ the exact multiplier is D_M(ξ)^K D_M(ζ)^K, where

    D_M(v) = (1/M) sum_{j=0}^{M−1} exp(i v j/M)
           = exp(i v(M−1)/(2M)) sin(v/2)/(M sin(v/(2M))).

The diagonal stays exact and all nondiagonal terms are O(exp(−c N min(Δ²,1))) for an absolute c, times the cube of the finite spectral ℓ¹ mass after summing. To see the uniform bound, for |v|≤4 compute 1−|D_M(v)|²=E[1−cos(v(U−U′))], for U′ an independent copy. Since |v(U−U′)|≤4<2π and Var U≥1/16, this is ≥c v² on that interval. For 4≤|v|≤2R we have |v|/(2M)≤1/2, so the sine expression gives |D_M(v)|≤π/|v|≤π/4. In a nondiagonal triple at least one difference has magnitude ≥Δ. There is no radius dependence in the exponential coefficient.

A fixed rational grid is not a universal exact guard: frequencies differing by 2πM are honest aliases. Indeed *every* system of weights on this grid observes that difference as phase one. Hence a single-grid result on the full band [-R,R] requires mesh density M>R/π, up to the choice of endpoint convention for the radius. Our density O(1+R) is therefore optimal in order in this fixed rational-grid architecture. To cover all fixed spectra with one deterministic schedule, choose for instance M_N=ceil(2+log log(N+exp(e))). Every fixed band is resolved from some point onwards. For the full absolutely summable spectrum take finite cutoffs in turn; no unknown gap or spectral-tail rate is being asserted.

## Only one physical index, with optional tail trimming

Write b_j for the coefficients of [(1+z+…+z^(M−1))/M]^K. The weighted contraction is just

    sum_ℓ G(s+ℓ/M) · [(b_j conj G(j/M)) * (b_j conj G(j/M))]_ℓ.

The two input ports share a grid and even the same function array. The last port remains on that grid shifted by s. So there are O(MN) distinct physical reads, not quadratic in time; one-dimensional convolution implements the comparison. With M_N growing slowly this is arbitrarily near linear and still spectrum-independent in the fixed-spectrum limiting sense.

For an additive tolerance ε, Hoeffding's bound permits retaining only values of x,y within w=O(√[N log(1/ε)]) of their common mean and renormalizing. The two input intervals and their sum then use O(M(1+w)) reads and the extra cubic expectation error is O(B³ε) for input magnitude bounded by B. This uses actual physical intervals, not a count of retained tuples, and is distinct from keeping exponentially small error.

## Archive transfers

- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): preserve a shared addition coordinate between two arrays. Here a rational mesh makes that shared port one-dimensional, instead of the algebraic guard's two-dimensional address.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): if the frequency window is named, the expensive Diophantine guard can be replaced by a mesh resolving that window. The radius is paid once in the density rather than in every alias exponent.
- [Guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md): bounded local increments generate the longer read through an explicit positive convolution, and the guard is the actual non-alias interval |v|≤2R. Crossing the guard produces the exhibited exact resonance.

The replay checks the convolution law at a high in-band frequency and the exact alias at 2πM.

```js
const M=32,K=40,xi=19.3;
let p=[1];
for(let k=0;k<K;k++){
 const q=Array(p.length+M-1).fill(0);
 for(let i=0;i<p.length;i++)for(let j=0;j<M;j++)q[i+j]+=p[i]/M;
 p=q;
}
const direct=p.reduce(([a,b],v,n)=>[a+v*Math.cos(xi*n/M),b+v*Math.sin(xi*n/M)],[0,0]);
const exact=Math.abs(Math.sin(xi/2)/(M*Math.sin(xi/(2*M))))**K;
const ring=p.reduce(([a,b],v,n)=>[a+v*Math.cos(2*Math.PI*n),b+v*Math.sin(2*Math.PI*n)],[0,0]);
if(Math.abs(Math.hypot(...direct)-exact)>1e-10||Math.abs(Math.hypot(...ring)-1)>1e-10)throw Error('clock');
console.log({M,K,firstPort:p.length,sumPort:2*p.length-1,insideBandMagnitude:exact,trueGridAlias:Math.hypot(...ring)});
```

No divisor-location, Artin holomorphy, or positivity claim is made.
