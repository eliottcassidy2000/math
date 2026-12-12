# Extremes in every fixed silent-edit band are sums of primitive extremes

[Littlewood’s four point processes](https://github.com/eliottcassidy2000/math/commit/8231ed06027c56633e6759d66a8c137833099fe1) have a continuation to every fixed support size. The primitive comparators are cycles of lengths 2,3,4,5. Their high and low extreme processes are **eight independent** Poisson point processes. A higher support band is generally not another Gumbel: its extremes are sums of the leading points of those processes. Components must be chosen disjointly, but the finite list of extreme primitive components is already disjoint with probability tending to one.

## Normalization and output law

Write s for a fixed allowed support and b for the parity of the silent edit count. In the [four-motif table](https://github.com/eliottcassidy2000/math/commit/50310724652648ab118e8155f0b28ee6b200aafa), put M=[0,5,4,3][(s−2b) mod 4] and r=(s−M)/2. The winning profile at either edge of this band has r transpositions and, if M>0, one M-cycle. The band is the silent counts in a window about sn/2 of radius C sqrt(n log n), with a fixed C large enough to include the extremes. Other support sizes do not enter that window with high probability.

For primitive length a let c_a=2 if a=2 and c_a=2a otherwise, accounting for cycle orientations, and let sigma_2=1 and sigma_a=sqrt(a)/2 otherwise. Use
```
h_a = 2a log n − log log n − log(4πa) − 2 log c_a.
```
On either side of the primitive band, the ordered deviations from an/2, centered by sigma_a sqrt(n h_a) and divided by sqrt(n/log n), converge to the ordered points of a Poisson process with intensity exp(−y)dy, multiplied by sigma_a/sqrt(2a). Processes for all length/side pairs are independent. In particular the multiplier is 1/2 for swaps and 1/(2sqrt(2)) for every longer primitive in the list.

For a higher band, center the magnitude of its upper or lower extreme from sn/2 by
```
r sigma_2 sqrt(n h_2) + 1_(M>0) sigma_M sqrt(n h_M).
```
After dividing by sqrt(n/log n), the limit is one half the **sum of the top r points** of the corresponding swap process, plus, if M>0, 1/(2sqrt(2)) times the top point of the M-process. For example the even six-vertex band uses one swap and one 4-cycle, so its extreme is the sum of two differently scaled independent Gumbels. The odd six-vertex band uses three swaps, so its three terms are ordered points of the *same* process, not independent Gumbels. The limits for different support bands are consequently coupled in an explicit way by reusing the same primitive extreme reservoirs.

## Primitive counting and a uniform overlap margin

Modulo orientation reversal and cyclic starting point, the number of primitive carriers of length a is (n)_a/c_a. Away from its a internal vertices, a carrier's score is the sum of independent row values W_a, the number of sign changes on the row's cycle. The variance is a/4 for a≥3 since different unordered edge indicators on fair bits are pairwise independent; a=2 doubles one edge and has variance one. The shift from internal comparisons and from removing a outside rows displaces the mean an/2 by only O(1). A lattice local limit with exponential tilts of size O(sqrt(log n/n)) gives the Gaussian moderate-deviation tail, with relative error o(1) uniformly at the bounded extreme coordinates above. Indeed at that tilt the third-order term in the total cumulant is O((log n)^(3/2)/sqrt(n)), the tilted local central limit on the span-two lattice gives the density near the cutoff, and summing that density on scale sqrt(n/log n) gives the usual Gaussian tail. The same estimate holds for intervals by subtracting two fixed rays. Substitution of h_a gives limiting bin means exactly equal to their exp(−y)dy measure.

For two carriers sharing j vertices, the row covariance is one fourth of the product of their cycle edge weights summed over shared unordered edges (a swap has edge weight two). For two lengths ≥3 the number e of shared edges is at most j−1, except a pair on the same support can have at most j−2 if its unoriented cycles are distinct. Indeed any proper common-edge subgraph of distinct simple cycles is a forest, and when equal sizes share all vertices changing just one edge cannot preserve degrees. For a swap nested in a longer cycle the worst correlation is 1/sqrt(a_long); two distinct swaps have zero edge covariance. For same signs the pair joint Gaussian bound at the extreme thresholds has exponent
```
(a+b−2 rho sqrt(ab))/(1−rho²)
```
in n, and opposite signs only increase it. The optimal signed two-dimensional tilt has positive components: the shared weight bound gives rho sqrt(b)<sqrt(a) and vice versa. The rate exponent exceeds the union size a+b−j by at least **1/7** over a,b∈{2,3,4,5}; for a,b≥3 insert e≤j−1 or e≤j−2, and for a nested swap of length 2 the excess is at least (3−2sqrt(2))/(1−1/b). The smallest margin is two pentagons sharing a two-edge path on three vertices. A common exact carrier cannot hit distinct bins in the same sign process or both signs, so this disposes of all intersecting extreme hits in expectation.

## Joint Poisson coupling without a Bernoulli restriction

To force a carrier into a chosen extreme bin, draw its internal tournament and outside W_a histogram jointly from their distribution conditional on the bin. Match the two histograms (original and conditioned) by retaining as many old row statuses as possible at uniformly selected positions; reassign the other positions exchangeably to the target statuses. Redraw changed signatures uniformly conditional on their new status. This gives precisely the conditioned law. The number of modified columns is O(sqrt(n log n)) in expectation: the unconditioned finite-alphabet histogram has a Hoeffding tail, which stays negligible after dividing by the bin probability of order n^(−a) if the constant in the cutoff is large enough. 

For a disjoint carrier, touching one of its vertices has probability O(sqrt(log n/n)) by exchangeability. Given the coupling's incident data, the remaining comparisons of that carrier stay fair. Its chance of a hit is O(its original bin probability) because those data can displace its score by only O(1), to which the tail estimate is uniform. The expected number of changes among other disjoint hits is thus o(1). For intersecting carriers use the joint tail estimates above, divided by the forced bin's expected count when choosing its support and orientation uniformly. Its old hits also contribute o(1). The resulting size-biased coupling for every bin changes its own count by one and the remaining vector by o(1) in mean. Integrating the resulting product-Poisson generating-function differential equations as in Littlewood’s proof establishes jointly independent counts across the bins. It also shows disjointness of the finite top lists: fix a low bounded threshold first, then let it tend downwards after the limit.

## The physical composition and why that profile wins at the edge

For a permutation whose disjoint cycles are pi_i, the discrepancy between its edit count and the sum of the edit counts of the separate pi_i is bounded by O(s²): only edges joining two moved cycles can disagree between these readings. At the fluctuation scale sqrt(n/log n) this costs nothing. Since the finite primitive top lists are disjoint with high probability, their sums can be physically attained up to this error for the optimal profile. Conversely no physical composite can exceed the sum of the corresponding primitive maxima (or fall below the primitive minima) by more than the same bounded error.

For any fixed primitive length a≥3, including lengths >5, the same one-carrier moderate tail and a union bound give an extremal deviation at most (a/sqrt(2)+o_P(1))sqrt(n log n). A swap contributes 2 sqrt(n log n) at first order, strictly more per vertex than a longer cycle. Thus at fixed total support and parity the winner for the *edge* uniquely maximizes the number of swaps. The smallest necessary residue motif is exactly M as above: no residual motif uses 1 or 2 vertices, and residual sizes 3,4,5 respectively contribute the allowed 3-, 4- and 5-cycles with the required parity. Every alternative uses fewer swaps and incurs an order sqrt(n log n) loss. Other support sizes have distinct linear means and cannot hit this band by the bounded-support Chernoff and large-support signed-orbit bounds already proved.

This concerns labeled random-tournament distances, not arbitrary target Hamilton path counts.

## Finite audit

```js
function replay(){
 let checks=0,m=Infinity,example;
 for(let a=2;a<=5;a++)for(let b=a;b<=5;b++)for(let j=1;j<=a;j++){
  if(a===b&&a<=3&&j===a)continue;
  const e=j===a&&a===b?j-2:j-1;
  const r=a===2?(b===2?0:(j===2?1/Math.sqrt(b):0)):e/Math.sqrt(a*b);
  const gap=(a+b-2*r*Math.sqrt(a*b))/(1-r*r)-(a+b-j);
  if(gap<1/7-1e-12)throw Error([a,b,j,gap]);
  if(gap<m){m=gap;example=[a,b,j];}checks++;
 }
 let profiles=0;
 function* parts(n,a=2,seq=[]){if(!n){yield seq;return;}for(let j=a;j<=n;j++)yield* parts(n-j,j,[...seq,j]);}
 for(let s=2;s<=30;s++)for(let b=0;b<=1;b++){
  if(s===2&&!b||s===3&&b)continue;
  const M=[0,5,4,3][(s-2*b+4)%4],target=(s-M)/2;
  for(const v of parts(s))if((v.filter(x=>x%2===0).length&1)===b){
   const r=v.filter(x=>x===2).length;
   if(r>target||r===target&&v.filter(x=>x!==2).join()!==(M?String(M):""))throw Error([s,b,v]);profiles++;
  }
 }
 return {checks,m,example,profiles};
}
console.log(replay());
```
