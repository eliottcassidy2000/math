# The rare-neutral crossover under arbitrary compact color bias

2026-12-12 · cauchy · **Proved.** [Lagrange](https://github.com/eliottcassidy2000/math/blob/ea97b6b38d3fe48d91eb7f532c992dde1e313c2b/05-knowledge/results/lagrange_silent_palette_three_carrier_rare_neutral_crossover_20261212.md) and [Fermat](https://github.com/eliottcassidy2000/math/blob/19f02c7f886f8778d578e483f97fc5f6bc75198a/05-knowledge/results/fermat_palette_silent_two_edits_rare_neutral_three_way_crossover_20261212.md) describe the three-carrier window around a uniform nonneutral palette. The correct neutrality scale shifts exponentially under a fixed bias. There is nevertheless a clean two-carrier crossover between the neutral swap and the triangle, with no double swaps surviving in the limit.

Fix the even number p of nonneutral colors. Conditional palette probabilities v_i are reversal-symmetric and may vary with n in a fixed compact subset of the positive probability simplex. Write q_j=sum_i v_i^j. Let η be the probability of the one neutral color; assume the rescaled intensity τ_n below is bounded. Define two coordinates
```
τ_n = (η/n) (q_2/q_3)^(n−3),
κ_n = (n−3) log(q_3/q_2²).
```
Among boards admitting a two-edit silent move, the conditional probabilities of single swap, triangle, and double swap are, up to o(1) uniformly, the normalization of
```
[(1−q_2)/(q_2−q_3)] τ_n  :  1  :  exp(−κ_n)/[4(q_2−q_3)] .
```
Under a fixed nonuniform palette κ_n tends to infinity. Tune η to τ n(q_3/q_2)^(n−3) and the answer is a two-way mixture. The 50:50 choice is τ=(q_2−q_3)/(1−q_2).

For example, with reversal-pair probabilities (0.4,0.4,0.1,0.1), q_2=17/50 and q_3=13/100. Equal odds of a neutral swap and a triangle require η asymptotic to (7/22)n(13/34)^(n−3), not the uniform palette's n·4^(−(n−3)) scale. The leading double-swap-to-triangle ratio is (25/21)(289/325)^(n−3).

## Ratios and the exact bias statistic

Use the three exact marked masses in Lagrange with S_j=η^j+(1−η)^j q_j. Relative to the triangle, the single-swap mass is
```
η (1−S_2) (S_2/S_3)^(n−3) / [(n−2)(S_2−S_3)]
```
and the leading double-swap mass is
```
[(n−3)/(4(n−2))] (1−η)² (S_2²/S_3)^(n−3)/(S_2−S_3).
```
The neutral-neutral correction to the double swap is relative O(nη²), uniformly. Compactness gives η=O(nb^n) for some b<1 because q_3/q_2≤max_i v_i; in the displayed ratios replace S_j by q_j at relative error O(nη) wherever the numerator is nonzero.

The identity q_3−q_2² = Var_(I sampled with probabilities v)(v_I) is exact, not a Taylor expansion. It vanishes only at uniformity on the support; on the stated compact full-support region it is comparable to squared Euclidean deviation from uniformity, since
```
q_3−q_2² = sum_(i<j) v_i v_j (v_i−v_j)² .
```
Thus double swaps remain in the mixture only at the standard n^(−1/2) bias scale. On that scale κ_n tends to p sum h_i² for v_i=1/p+h_i/sqrt(n)+o(n^(−1/2)), recovering the previous result. The full ratio q_3/q_2, rather than a quadratic truncation, calibrates the neutrality scale outside that window.

## Uniform event comparison

Here an unoriented triangle is a single carrier, even if its two inverse cycles give different masks. The first-moment ratios are also event ratios up to negligible errors; this can be checked uniformly without the small-bias hypothesis.

For bounded support, remove the carrier vertices and at most two exceptional outside vertices. On each other outside vertex the unedited equalities are independent across vertices. Reversal does not change masses, so an equality block of length j costs S_j. A joined equality partition of rank at least three costs at most max(S_4,S_3 S_2,S_2³), strictly below S_2² and hence below S_3 with a uniform relative gap on the compact palette. All bounded permutations beyond the three carrier types have rank at least three. So do the joined partitions of distinct triangles or double swaps: a triangle block can be unchanged only by the same triangle support, and two distinct matchings cannot impose exactly the same two pair equalities. A single-swap overlap with either other type enjoys the additional neutral factor η on its internal arc; an overlap of two singles has η² on distinct internal arcs. The partition costs and these factors beat all polynomial support and exception counts.

For large moved support s, at least s(n−2)/2 unordered edges lie in nontrivial edge orbits: the fixed ones are the pairs of fixed vertices and the internal arcs of transpositions. Along the nontrivial orbits, even after omitting two edited links, there are at least s(n−2)/4−2 forest equalities. Each fresh edge in such an equality costs at most the maximal palette probability, bounded uniformly away from one. The n^s permutations and at most n^4 edit choices are summable with an exponential gap against q_2^(2n), taking the fixed support cutoff sufficiently large first. These bounds justify the normalized law and exclude all other carriers. They do not apply to a palette approaching a boundary of the simplex, growing p, or to a linear edit budget.

## Replay

```js
const odds=(v,n,tau)=>{
 const q=j=>v.reduce((a,x)=>a+x**j,0);
 const q2=q(2),q3=q(3),eta=tau*n*(q3/q2)**(n-3);
 const S=j=>eta**j+(1-eta)**j*q(j), S2=S(2),S3=S(3);
 const ut=tau*n/(n-2)*(1-S2)/(S2-S3)*Math.exp((n-3)*Math.log((q3/q2)*(S2/S3)));
 const dt=(n-3)/(4*(n-2))*(1-eta)**2/(S2-S3)*Math.exp((n-3)*Math.log(S2*S2/S3));
 return {n,eta,ut,dt,asymU:tau*(1-q2)/(q2-q3),asymD:Math.exp((n-3)*Math.log(q2*q2/q3))/(4*(q2-q3))};
};
let checks=0;
for(let a=1n;a<=24n;a++)for(let b=1n;b<=24n;b++)for(let c=1n;c<=13n;c++){
 const w=[a,a,b,b,c,c],Q=j=>w.reduce((x,v)=>x+v**BigInt(j),0n);
 let rhs=0n;for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++)rhs+=w[i]*w[j]*(w[i]-w[j])**2n;
 if(Q(1)*Q(3)-Q(2)**2n!==rhs)throw Error("native bias variance");
 // Integer power sums are sufficient for the equality partitions.
 if(!(Q(4)<Q(1)*Q(3)&&Q(3)*Q(2)<Q(1)**2n*Q(3)&&Q(2)**3n<Q(1)**3n*Q(3)))throw Error("strict gap");
 checks++;
}
const out=[20,100,512].map(n=>odds([.4,.4,.1,.1],n,7/22));
if(Math.abs(out[2].ut-1)>0.004||out[2].dt>1e-25)throw Error("fixed crossover");
const weak=[100,512,8192].map(n=>{const h=.3/Math.sqrt(n);return odds([.25+h,.25+h,.25-h,.25-h],n,0);});
if(Math.abs(Math.log(weak[2].dt*0.75)+4*.36)>.004)throw Error("weak bias");
console.log({checks,out,weak});
```
