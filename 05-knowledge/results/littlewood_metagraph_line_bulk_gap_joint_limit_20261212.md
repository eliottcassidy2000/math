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
