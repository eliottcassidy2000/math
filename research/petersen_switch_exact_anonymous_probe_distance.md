# Petersen's hidden switch: exact anonymous-probe distance

Start with the atlas [first stalled two-step peel](https://github.com/eliottcassidy2000/abstract-structures/blob/92f193a9ad46a9131b888dec931c6b2e8a02f802/abstract-concepts/erased-strongly-regular-neighborhoods-petersen-switch.md). In its exceptional Petersen case there are six named surviving sites, identified with the six edges of a tetrahedron. The two completions assign the erased-neighbor pair of a site to the corresponding edge, or to its opposite edge. The survivor graph is the three opposite-edge pairs. The named two-step Gram matrix cannot separate the completions.

**Exact separation theorem.** Give the six sites nonnegative weights. For each erased vertex, accumulate the weights of its surviving neighbors. Read only the unordered multiset of four totals; erased vertices stay anonymous. Write (a,b,c) for the weight differences in the three opposite-edge pairs (using the orders 12−34, 13−24, 14−23). Then:

* One read distinguishes the two completions iff each of the three differences is nonzero.
* Their unordered bottleneck distance (minimum over matchings, maximum entrywise difference) is exactly min(|a|,|b|,|c|).
* For binary weights there are exactly eight distinguishing probes. The supports are the four stars and four triangles. Thus three sites are necessary and sufficient, and **every** distinguishing binary probe uses exactly three.
* For arbitrary independent additive error at most e per total, integer weights of total mass 3(floor(2e)+1) are necessary and sufficient for a single guaranteed read when the returned values may be real. This counts total weight, not queries. For integer e, repeat each selected site 2e+1 times.
* Among multiaffine intersection counts, order three is the first to distinguish: an intersecting triple of sites reads one common erased neighbor for a star and zero for a triangle. The third-overlap table restricted to one choice per opposite pair is the three-bit parity table (up to an overall flip).

**Proof.** Let s be the sum of all six weights. In the first completion the four erased totals are half of s plus the four signed sums
```
 a+b+c, a−b−c, −a+b−c, −a−b+c
```
divided by two (equivalently each total is (s+signed sum)/2). In the other completion each total d is replaced by s−d. The centered third power sum of the first completion is 3abc; odd power sums change sign in the second. This gives the first claim when abc is nonzero. If one difference vanishes, the displayed four signed sums are closed under negation, proving the converse.

Permuting a,b,c or changing an even number of their signs leaves the centered multiset unchanged; changing an odd number swaps the two completions. For bottleneck distance it is therefore enough to assume a≥b≥c≥0. The four displayed sums are then already in descending order; the outer and inner pair sums of the actual centered totals are c and −c. Match sorted totals to sorted totals in the other completion: each absolute difference is c. No crossing matching can improve the bottleneck: if x≤x' and y≤y', replacing crossed matches by ordered matches cannot increase the larger discrepancy. The two error neighborhoods intersect exactly when this matching distance is at most 2e (coordinatewise midpoints give a common report). A nonnegative integral pair with difference of magnitude at least floor(2e)+1 costs at least that much mass, attained by putting the mass on one member and zero on the other.

For binary weights the three pairs must all contain one selected site. In K4 such selections yield precisely the stars and triangles, the two parity classes, since the three selected edges intersect pairwise. This also describes the full third-overlap table: any triple containing an opposite pair has zero common erased neighbors in both completions. All order-one and order-two observations are fixed by the named Gram matrix. 

**Archive cross-checks and limits.** The [Chan–Pak two-observable fiber census](https://github.com/eliottcassidy2000/math/blob/29307d45cbe2ca8e1f61bcda1fa954e2bb5c74d0/05-knowledge/results/chanpak_waves_20261113/scripts/w36_pair_spectrum_analyze.py) suggests asking for a new statistic inside a fixed readout fiber; here the entire lower-order Gram fiber is resolved by a cubic. In contrast with the [lonely-runner active pair-sum test](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md), pair information really does fail here, even though pairs suffice to generate candidates in that different problem. The [exact tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) likewise preserves named incidence counts before normalization; in the present model even *keeping* those labels does not resolve order two. The [quadratic square-sum subdivision](https://github.com/eliottcassidy2000/math/blob/d005abae724c3244858b802db3173fd337977480/research/square_sum_one_subdivision_quadratic_prime_scale_20261214.md) can realize either incidence graph, but its named endpoint counts do not by themselves supply an anonymous third-order read. No result on the #151 host threshold or an open Erdős problem is claimed.

**Finite independent check.** Each of six weights ranges over 0,…,4: 15,625 assignments. The cubic and distance identity hold in every case, including all 64 binary probes.
```js
const E=[[0,1],[2,3],[0,2],[1,3],[0,3],[1,2]];
let good=0;
for(let k=0;k<5**6;k++){
 let x=k,w=E.map(()=>{const z=x%5;x=(x-z)/5;return z});
 let s=w.reduce((a,b)=>a+b,0),d=[0,0,0,0];
 E.forEach(([i,j],u)=>{d[i]+=w[u];d[j]+=w[u]});
 d.sort((a,b)=>a-b);
 const v=[0,2,4].map(i=>w[i]-w[i+1]);
 const t=d.reduce((a,b)=>a+(2*b-s)**3,0);
 const delta=Math.max(...d.map((u,i)=>Math.abs(u+d[3-i]-s)));
 if(t!==24*v.reduce((a,b)=>a*b,1)||delta!==Math.min(...v.map(Math.abs)))throw Error(w);
 if(delta&&Math.max(...w)<=1)good++;
}
if(good!==8)throw Error(good);
```
