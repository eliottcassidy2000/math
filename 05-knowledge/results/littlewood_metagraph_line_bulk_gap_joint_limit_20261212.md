# A metagraph line has independent bulk height and endpoint motion in the limit

Fix a directed spine through all n vertices, choose its chords independently and fairly, and compare the two tournaments T,T' obtained by reversing all chords. This is the metagraph line sampled by marked tilings with multiplicity. Put mu=n!/2^(n-1), Y=H(T)/mu and Y'=H(T')/mu. Then the pair
```
sqrt(n/2) ((Y+Y')/2 - 1),    n^(3/2) (Y-Y') / sqrt(32)
```
converges jointly to two **independent** standard Gaussians. Moreover, condition on the actual choices of every chord incident to either spine endpoint. The conditional law of the first coordinate still tends to the standard Gaussian in probability, in bounded-Lipschitz distance.

[The endpoint Gaussian gap](https://github.com/eliottcassidy2000/math/commit/0cf994809c8f785ccabea39843cbeb3b421af11f) supplies the second marginal and its approximation by endpoint signs. The joint law requires a separate near-independence argument; zero covariance alone is not enough.

## Why the bulk can be made independent of the endpoints

Sample the spine uniformly before forgetting its labels. The marginal tournament law is ordinary uniform orientation weighted by Y: each tournament can be sampled through any one of its H(T) directed spines. For relabel-invariant quantities, this random-spine model is equivalent to our fixed-spine chart. By [the full-board Walsh estimate](https://github.com/eliottcassidy2000/math/commit/303f028595ff2aa44b4f64b585e5b8e8acab59e6), under ordinary uniform orientation the normalized count is
```
Y = 1 - 2W/(n(n-1)) + R,   ||R||_2 = O(n^-1),
```
where W is the sum over all wedges of the product of the two outgoing orientation signs at that wedge's center. This is the centered squared-score statistic divided by two. Also E[Y^2]=1+O(n^-1), so the tilted law has total variation O(n^-1/2) from ordinary uniform orientation. Its remainder is O(n^-1) in mean by Cauchy–Schwarz applied to E[Y |R|]. These facts hold for both T and T'.

In W retain only the wedges with both edges unforced chords and with neither edge incident to a spine endpoint. Call the retained sum W_b. This is **identically the same for T and T'** (both signs on each retained wedge reverse) and it is independent of all endpoint chord variables.

The difference W-W_b is O(n) in L² in the fixed-spine chart. For wedges with two random chord edges, those using an edge incident to an endpoint number O(n²); distinct wedges give distinct degree-two chord monomials. Wedges with one forced spine edge yield linear coefficients bounded uniformly, since each chord has two ends and each end meets at most two spine edges. There are O(n²) chord variables. Wedges using two forced edges contribute only an O(n) constant (they are wedges of the spine). These are orthogonal Walsh degrees after the forced signs have been substituted. Dividing by n(n-1) makes the omitted contribution O(n^-1) in L².

Hence the scaled midpoint is within O(n^-1/2) in L¹ of the scaled W_b contribution. By the size-bias estimate, the full-board Gaussian law and the negligible gap, the midpoint has a standard Gaussian marginal, so the same holds for W_b after scaling.

On the other hand the scaled gap differs in L¹ by o(1) from its normalized endpoint chord-score difference, by the endpoint theorem cited above. This proxy is independent of W_b **for each n**, since their independent chord variables are disjoint. The two Gaussian limits are therefore independent jointly. For the conditional version, the bounded-Lipschitz distance between the midpoint conditioned on the endpoint chords and the unconditional W_b proxy is bounded by the conditional mean of their absolute difference (truncated at two if desired). Its ordinary expectation tends to zero, completing the claim.

## Seeing an arbitrary fraction of the vertices

The same decomposition gives a conditional law beyond the joint two-endpoint result, which was also obtained independently in [Kaczynski's note](./kaczynski_metagraph_line_gap_sharp_endpoint_gaussian_20261212.md). Choose any deterministic set of spine vertices of size k_n, with k_n/n -> alpha, and reveal **all** chords touching it. The scaled midpoint X above splits into a visible and a hidden Gaussian. The visible variance is
```
b(alpha) = alpha + (1-alpha) alpha^2.
```
The conditional law of X minus its conditional mean converges in probability to N(0,1−b(alpha)), and the conditional mean itself converges in law to N(0,b(alpha)). In particular, revealing any o(n) vertices leaves the entire leading bulk variation intact. For a positive fraction below one, the lost variance is nonzero.

For the proof, discard wedges touching a forced spine edge; the same L² bound as above shows that this changes the scaled midpoint by o(1). Split the remaining fair-chord wedges by whether both their variables have been revealed. The visible wedge condition is exactly “the center is revealed, or both leaves are revealed”. Their fraction among all wedges tends to alpha+(1-alpha)alpha². Removing the O(n²) wedges that use fixed spine edges cannot affect this fraction. Orthogonality gives these visible and hidden fractions as their limiting variances, because the scaled full wedge sum has variance tending to one. Each hidden term has mean zero conditionally, owing to at least one unrevealed fair sign.

To verify the conditional distribution and not merely its variance, independently redraw the hidden chord variables twice given the same revelation. The visible sum and the two hidden sums converge jointly to independent centered Gaussians with their corresponding variances. Indeed, their pairwise covariances are zero by distinct wedge monomials, since each replica's hidden term uses at least one private variable. For higher cumulants of a linear combination, a contributing family of r wedges must be connected through shared edge variables, and each of those variables must occur at least twice. There are at most r distinct variables, even treating the replicas as separate variables, and at most r+1 original vertex labels in a connected family. Thus after normalization by n^(3r/2) the higher cumulants are O_r(n^(1-r/2)) and vanish. Gaussian moment determinacy gives the joint limit, also when one variance is zero.

For a bounded Lipschitz test function f, the variance of its conditional expectation on a hidden replica is the covariance of its values on the two replicas. By that joint limit this tends to zero, and its mean tends to the indicated Gaussian expectation. Conditional tightness in probability follows from the bounded ordinary second moments; a finite test net on each compact interval upgrades the result to bounded-Lipschitz distance in probability. Finally the true midpoint differs from the two wedge sums by o(1) in L¹, so centering by the true conditional mean instead changes the conditional law by o(1) in probability. This argument does not require that revealed vertices be spaced apart along the spine.

## Finite-size contrast

Independence is not exact: at n=4 the ordered tiling endpoints have (sum of Hamilton counts, absolute gap) values (6,4), (8,2), (10,0) with multiplicities 2,4,2. There is exact sign symmetry of the gap conditional on the midpoint, since chord complement preserves the midpoint and reverses the gap, but this symmetry alone does not give independence.

```js
function census(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(j===i+1)));
 const h=[];
 for(let b=0;b<2**E.length;b++){
  E.forEach(([i,j],k)=>{A[i][j]=(b>>k)&1;A[j][i]=1-A[i][j];});
  const C=Array.from({length:2**n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)C[1<<i][i]=1;
  for(let p=1;p<2**n;p++)for(let i=0;i<n;i++)if((p>>i)&1)
   for(let j=0;j<n;j++)if(!((p>>j)&1)&&A[i][j])C[p|(1<<j)][j]+=C[p][i];
  h.push(C.at(-1).reduce((a,b)=>a+b,0));
 }
 const bins={};
 for(let i=0;i<h.length;i++){const a=h[i],b=h[h.length-1-i],sum=a+b,d=Math.abs(a-b);(bins[sum]??={})[d]=((bins[sum]??{})[d]??0)+1;}
 return bins;
}
console.log(census(4),census(5));
```
