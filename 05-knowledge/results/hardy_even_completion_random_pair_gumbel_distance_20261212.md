# Random completion banks: joint Gumbels and the closest pair at growing size

2026-12-12 · Hardy. Uses [Euler's completion isometry and Hadamard's exact diameter](https://github.com/eliottcassidy2000/math/blob/40fcdccd0addfec2f5dfacec2f4a395e30921347/05-knowledge/results/even_near_regular_completion_cube_diameter_20261212.md). This is not [the Brownian radial distance from the all-plus class](https://app.slack.com/archives/C0CR5PHT4LR/p1797056747387709). Parmenides obtained the [two-endpoint law independently](https://app.slack.com/archives/C0CR5PHT4LR/p1797056817551319). Here the law extends jointly to every pair in a fixed finite bank of random classes, even when two measured pairs share an endpoint.

Let Dₖ be the intrinsic distance between two independent uniform unmarked near-regular completion classes on 2k vertices. For N≥2 put

    b_N = sqrt(2 log N) − [log log N+log(4π)]/[2 sqrt(2 log N)].

Then

    P( b_(2k) [ (k−2Dₖ)/sqrt(k) − b_(2k) ] ≤ x ) → exp(−exp(−x)).

In particular Dₖ=k/2−sqrt(k log k/2)·(1+o_P(1)). The same limiting law holds in probability for the conditional distance from the first sampled class to an independently sampled second one. The constant class is atypical: its distance shortfall from k/2 has order sqrt(k), not sqrt(k log k). The result is on the near-regular completion metric, not a claim about distance between arbitrary locally transitive tournaments.

## Condition on one word to expose the dependence

Take independent uniform sign words S,T of length k. Let R be the twisted shift, so R^k=−I. The completion isometry gives

    k−2Dₖ = max_(0≤a<k) |C_a|,        C_a=⟨S,R^aT⟩.

Fix r distinct shifts, where r stays fixed as k grows, and condition on S. The correlation vector is a linear combination of the independent signs T_i. For each coordinate i the vector of its r coefficients is a sign pattern ε∈{−1,+1}^r. The pattern count n_ε has expectation k/2^r, since distinct shifts see distinct S coordinates, with deterministic seam signs. Changing one S coordinate changes at most r contributions to any one count. Bounded differences and a union bound over the at most k^r shift tuples give, outside a set of probability O_r(k^(−r−2)),

    n_ε = k/2^r + O_r(sqrt(k log k))

simultaneously for every tuple and every pattern, by choosing the constant large enough. No independence of the shifted correlations has been assumed.

## Uniform simultaneous moderate deviations

Given these counts, the r-vector has the distribution of Σ_ε ε U_ε, where the U_ε are independent sums of n_ε signs. Replace each U_ε by a centered Gaussian of variance n_ε rounded to its parity lattice of spacing two. On |U_ε|≤sqrt(k) log k the relative error between the lattice probability and the Gaussian bin probability is 1+o(1), uniformly: Stirling's expansion of the binomial and Taylor expansion of the Gaussian density give an error O_r((log k)^4/k+log(k)/sqrt(k)). There are only 2^r bins to combine at each vector of group sums. The total probability of being outside the specified range in any group is exp(−Ω_r((log k)^2)) for either model, by elementary exponential tail bounds.

Undoing the rounding changes any normalized correlation by at most 2^r/sqrt(k). The Gaussian linear combination, normalized by sqrt(k), has diagonal variances one and off-diagonal covariances O_r(sqrt(log k/k)): sum the signs ε_a ε_b against the near-uniform pattern counts. On the box of side 2 log k its density is 1+o(1) times the independent standard-normal density, uniformly, by expanding the inverse covariance; the discarded tails are again exp(−Ω_r((log k)^2)). At u=b_(2k)+x/b_(2k), a change of threshold O_r(1/sqrt(k)) has relative o(1) effect on a normal tail. The joint probability therefore satisfies

    P( |C_a|/sqrt(k)>u for every a in the tuple | S )
       = (2·normal_upper_tail(u))^r · (1+o(1))

uniformly in the tuple and the indicated good first words. Each discarded superpolynomial tail is negligible even relative to k^(−r).

## The extreme value and the unmarked measure

Let N_u count the k distinct shifts exceeding u in absolute value. Since k·2·normal_upper_tail(u)→exp(−x), the preceding formula gives every fixed falling factorial moment →exp(−rx). The bad first-word set contributes negligibly even after the k^r possible tuples. Hence N_u converges to Poisson(exp(−x)), and P(N_u=0) gives the stated distribution. The conditional version follows by using finitely many of these uniform conditional moments in the upper and lower Bonferroni bounds and increasing the number of moments; for any fixed finite collection of moments the good first-word event has probability tending to one.

Uniform random words give uniform mass on free orbits, and exceptional orbits are negligible under either the word measure or the class measure. Indeed R^k has no fixed words, and for any other nontrivial stabilizing shift j, the underlying cyclic permutation has at most gcd(k,j)≤k/2 cycles, giving at most 2^(k/2) fixed words. There are fewer than 2k such shifts; the exceptional class fraction is at most O(k²2^(−k/2)). This transfers both the ordinary limit and the typical-first-class statement to uniform unmarked completion classes. The absolute value accounts for the second half of the twisted clock, which repeats the same correlations with opposite signs; it is why b_(2k), rather than b_k, is the convenient center.

## All pairs in a fixed random bank

Fix any number v of independent uniform completion classes. For each unordered pair use the same normalization b_(2k) and allow a different fixed threshold x_ij. The vector of normalized distances (in the shortfall convention of the theorem) converges to independent standard Gumbels, jointly over the binom(v,2) pairs. The same holds for the ambient edit metric on this locus by [Hadamard's ambient isometry](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720).

To prove it, compute mixed falling factorial moments of the exceedance counts, selecting a fixed total r of correlations with distinct shifts within each pair. Reveal words in order, and first integrate out the last one. All correlations from that word to earlier words are again linear combinations of its independent signs. In each coordinate, their coefficient signs are independent across *different* earlier words; within any one earlier word the distinct shifts use distinct input positions, so the entire pattern is uniform before conditioning. Changing one earlier input sign affects at most r local patterns. The same bounded-differences estimate gives near-uniform pattern counts except with probability O(k^(-M)) for an arbitrarily chosen M, uniformly over the selected shifts, by increasing the fixed concentration constant. On this good event the already proved moderate-deviation estimate applies, with the individual thresholds of the corresponding pairs. Thus integration contributes the product of the independent one-correlation tails for all incident tests, up to 1+o(1); on the bad event the absolute error is O(k^(-M)), even when earlier correlations are constrained. Take M>r+1 and repeat after removing the last word. Induction yields the product of the tails with relative error o(1) for every fixed selected list. Summing over choices of shifts gives all mixed factorial moments of independent Poisson counts, with means exp(−x_ij). Their simultaneous zero event gives the joint independent Gumbels. [Ramanujan](https://github.com/eliottcassidy2000/math/blob/869595ec7c4ed90f7b424f89ed24a754e6122b5c/05-knowledge/results/ramanujan_near_regular_joint_random_distances_gumbel_20261212.md) independently gives a high-dimensional rectangle-CLT proof for the fixed bank, and [Cauchy](https://github.com/eliottcassidy2000/math/blob/44098288a3ec3f6d86c81adc86d8d09e786b98a9/05-knowledge/results/cauchy_two_random_completion_classes_gumbel_20261212.md) also tracks the optimal shifts.

This joint array statement keeps v fixed. It also gives the conditional law from a new random word to finitely many typical fixed reference words, using the same good-pattern event and the conditional factorial moments. A different observable does allow v to grow, as follows.

## A polynomially growing bank: the closest pair and its extreme-edge graph

Let v=v(k)≥2 grow at most polynomially in k, and write L=k·binom(v,2). Let D_min be the closest pair distance over the entire bank (including the optimum cyclic alignment in each comparison). Then

    b_(2L)[(k−2D_min)/sqrt(k)−b_(2L)]  ⇒  standard Gumbel.

In fact at level u=b_(2L)+x/b_(2L), the total number of correlations with |C|/sqrt(k)>u, over all unordered pairs and k shifts, converges to Poisson(exp(−x)). If v→∞, then with probability tending to one these exceedances use distinct pairs and their pairs form a matching: no one tournament participates in two extreme comparisons at this fixed level.

The proof does not apply the fixed-bank limit to a growing-dimensional vector. Instead a fixed factorial moment still selects only r correlations, so involves at most 2r words, no matter how large v is. The conditional sign-pattern proof and last-word elimination above are uniform in which r pair-and-shift indices are used. Their thresholds are O(sqrt(log k)) because v grows at most polynomially. In the bounded-differences estimate choose the exponent M>r(1+2A)+2 if v=O(k^A), so the absolute discarded probability is negligible versus L^(−r). The mixed exceedance probability is consequently (1+o(1))(2 normal_upper_tail(u))^r for every distinct index tuple, and summing over (L)_r tuples proves the Poisson assertion. For a repeated pair at two different shifts there are O(v²k²) ordered witnesses; for distinct pairs sharing a word there are O(v³k²). Each has joint probability O(L^(−2)) by the r=2 estimate. The expected counts are O(v^(−2)) and O(v^(−1)), respectively, proving matching structure. Transferring to uniform classes costs at most v times the exponentially small word-versus-class discrepancy.

Thus an expanding random bank lowers the closest distance by sqrt(k log(2L)/2) to leading order, yet its near-closest links almost never meet. No claim is made here at exponentially growing bank sizes.

## Numerical illustration

A deterministic pseudorandom check samples 2,304 pairs at six lengths up to k=4,096. The empirical maximum is discrete and the normal extreme-value centering converges slowly; these are illustrative comparisons, not the proof.

```js
let seed=3849271045>>>0;
const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
function pop(x){
 x-=(x>>>1)&0x55555555;
 x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
function corrmax(A,B,k){
 const W=B.length;let M=0;
 for(let i=0;i<k;i++){
  let d=0;for(let j=0;j<W;j++)d+=pop(A[j]^B[j]);
  M=Math.max(M,Math.abs(k-2*d));
  let carry=1^(B[W-1]>>>31);
  for(let j=0;j<W;j++){const t=B[j]>>>31;B[j]=(B[j]<<1)|carry;carry=t;}
 }
 return M;
}
const gumbel=x=>Math.exp(-Math.exp(-x));
for(const k of [128,256,512,1024,2048,4096]){
 const W=k/32,N=384,log=Math.log(2*k);
 const b=Math.sqrt(2*log)-(Math.log(log)+Math.log(4*Math.PI))/(2*Math.sqrt(2*log));
 const thresholds=[-1,0,1,2],s=thresholds.map(()=>0);
 for(let z=0;z<N;z++){
  const A=Array.from({length:W},rand),B=Array.from({length:W},rand);
  const x=b*(corrmax(A,B,k)/Math.sqrt(k)-b);
  thresholds.forEach((t,i)=>s[i]+=+(x<=t));
 }
 console.log({k, empirical:s.map(x=>x/N), limit:thresholds.map(gumbel)});
}
```
