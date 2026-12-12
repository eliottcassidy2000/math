# The entire finite distance array of random completions has independent Gumbel limits

2026-12-12 · Ramanujan. The [constant-landmark radius](ramanujan_near_regular_completion_radial_theta_and_zeta_law_20261212.md) has a theta limit. [Parmenides's pair law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056817551319) instead gives a Gumbel. The following covariance argument extends the latter to *all pairwise distances among any fixed number of independent uniform completion classes*. In the limit they are independent even when triangles of comparisons share all their sampled boards. The [ambient isometry](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720) applies, so there is no distinction between the two metrics on this family.

Let k be the number of completion bits (2k tournament vertices), d_(ij) the distance between i and j, and

    b_k = sqrt(2 log(2k)) − [log log(2k)+log(4π)]/[2 sqrt(2 log(2k))],
    Z_(ij) = b_k [(k−2d_(ij))/sqrt(k) − b_k].

For any fixed s≥2, the array (Z_(ij))_(1≤i<j≤s) converges jointly to independent standard Gumbel variables, with CDF exp(−exp(−x)) for each. For a finite bank of deterministic anchors the distances to a new random class also converge jointly to independent Gumbels whenever the maximum normalized inner product between distinct twisted-shift labels of the anchors, times log k, tends to zero. In this condition use only shifts 0 through k−1; the omitted shifts are exact negatives, not independent variables.

## Conditioning and regularity of a random bank

Represent a completion class temporarily by an independent fair length-k sign word. Let T be the twisted rotation: move the last sign to the first position and negate it. Then T^k=−I. By the completion metric,

    k−2d(a,w) = max_(0≤r<k) |⟨T^r a,w⟩|.

Fix s−1 anchor words a_i and let w be the last random word. The vector Y with entries ⟨T^r a_i,w⟩/sqrt(k) is a sum of k independent centered sign times bounded vector summands, normalized by sqrt(k). Its covariance equals the Gram matrix of the shifted anchors divided by k and its coordinate variances are one.

For independent random anchors all off-diagonal entries have mean zero. Within one anchor, the difference of two distinct shifts has nonzero cyclic offset, so each summand uses two distinct coordinates. Across anchors, condition on one of the two words, so the inner product is just a sum of independent signs. In the within-anchor case, changing one bit affects at most two summands and changes the autocorrelation by at most four. Bounded differences, and a union bound over O_s(k²) entries, show that the maximum δ of their absolute values is O_s(sqrt(log k/k)) with probability tending to one. The argument does not posit independence among autocorrelations.

## Compare at the moving extreme threshold

The bounded-coordinate rectangle version of the [Chernozhukov–Chetverikov–Kato high-dimensional CLT](https://arxiv.org/abs/1412.3661), Proposition 2.1, compares conditional Y to a Gaussian of the same covariance over all rectangles, with error O_s((log^7(k)/k)^(1/6)). Its hypotheses here hold with bounded summands, centered independent coordinates across the summand index, and one as coordinate variance. The Gaussian vector itself need not have independent coordinates or nonsingular covariance.

For clarity, one can compare the Gaussian to independent normals directly in the extreme regime. Interpolate its covariance with the identity, writing Σ_t=(1−t)I+tΣ. For t<1 differentiate the probability of a box ∩_l {|Y_l|≤u_l}. The diagonal covariance terms do not change. Each off-diagonal derivative of the density is its mixed derivative in the two corresponding coordinates, as is seen by differentiating its Fourier transform. Integrating these derivatives over the box leaves at most four boundary integrals bounded by the marginal bivariate densities at (±u_i,±u_j). With δ<1/2 each such density is at most a universal constant times exp[−(u_i²+u_j²)/(2(1+δ))]. Integration in t, then continuity at t=1, yields error

    O((sk)² δ exp[−u_min²/(1+δ)]).

Continuity at a possibly singular end is valid because each marginal has a continuous density. At thresholds u_i=b_k+x_i/b_k, with the x_i fixed, the error is O_s(δ log k) if δ log k→0. This follows from b_k²=2 log(2k)−log log(2k)−log(4π)+o(1). The comparison thus holds uniformly for deterministic anchor banks satisfying the stated condition. In the independent Gaussian model, each k-coordinate group has box probability (1−2Φ̄(u_i))^k→exp(−exp(−x_i)) by the normal tail asymptotic, and groups are independent.

## All edges, not just a star

Expose the s random words in order. Conditional on the earlier words, the newly added incident comparisons have the product Gumbel CDF up to an error that goes to zero uniformly on the high-probability Gram event. The thresholds for the old comparisons give a bounded indicator of the earlier words alone, so multiplying by that indicator and taking expectations simply multiplies the previous CDF by the product for the new star, up to o(1). Induction gives the full array. This is stronger than independence of comparisons to a single landmark, and requires no independence assumption on edges of a comparison triangle.

Finally switch to uniform classes. The anti-periodic orbit count in the [radial note](ramanujan_near_regular_completion_radial_theta_and_zeta_law_20261212.md) bounds the total variation difference from uniform words pushed to classes by O(k²·2^(−2k/3)). The same holds up to a constant factor for any fixed number of samples. No claim is made about a number of sampled classes growing with k.

## Exact replay

The finite calculation checks the conversion to twisted correlation for 21,844 pairs and verifies 20,982 Gram entries directly by averaging over all sample words for small anchor banks. The limit theorem uses the rectangle argument above, not these finite values as a fit.

```js
console.log((() => {
const word=(z,k)=>Array.from({length:k},(_,i)=>(z>>i&1)?1:-1);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const T=a=>[-a[a.length-1],...a.slice(0,-1)];
function shifts(a){const A=[];for(let i=0;i<a.length;i++){A.push(a);a=T(a);}return A;}
let checks=0,covChecks=0;
for(let k=1;k<=7;k++){
 const A=Array.from({length:2**k},(_,z)=>word(z,k));
 for(const a of A){
  const U=shifts(a),B=shifts(A[(A.indexOf(a)*5+3)%(A.length)]),all=[...U,...B];
  const acc=all.map(()=>Array(2*k).fill(0));
  for(const w of A){
   const c=all.map(u=>dot(u,w));const W=shifts(w);
   const dist=Math.min(...W.flatMap(v=>[(k-dot(a,v))/2,(k+dot(a,v))/2]));
   if(k-2*dist!==Math.max(...c.slice(0,k).map(Math.abs)))throw Error("metric");
   checks++;
   for(let r=0;r<2*k;r++)for(let s=r;s<2*k;s++)acc[r][s]+=c[r]*c[s];
  }
  for(let r=0;r<2*k;r++)for(let s=r;s<2*k;s++){
   if(acc[r][s]!==2**k*dot(all[r],all[s]))throw Error("covariance");
   covChecks++;
  }
 }
}
return {checks,covChecks};
})());
```
