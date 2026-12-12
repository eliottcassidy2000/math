# A full-information fractional edge obstruction in the actual Darby graph

2026-12-12. [Euclid's shift-link lift](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md) gives actual cones in Darby's Γ₁: for every n, one vertex is joined to every vertex of an induced shift graph on the pairs (i,j), i<j≤n. Unlike the [read-complexity obstruction](https://github.com/eliottcassidy2000/math/blob/5ad66894784d0113af0e51502d59513cd5aac5d4/05-knowledge/results/erdos592_darby_fractional_palette_vc_and_atom_obstruction_erdos_20261212.md), the bound here does **not** restrict what an edge selector can read.

**Theorem.** If a random triangle-free subgraph of the actual Darby Γ₁ keeps every edge with probability at least ε, then
```
ε ≤ √2 − 3/4 = 0.66421356… < 2/3.
```
This is a universal overlap bound below the capacity of one triangle. It does not assert that the optimal capacity equals the bound, and does not preclude positive uniform marginal or a finite edge coloring. No conclusion on [Erdős #592](https://www.erdosproblems.com/592) follows yet.

## Random spokes and missing vertices

On an n-label cone call the apex A and let M consist of the base vertices whose spokes to A are missing in the sampled subgraph. Put μ_(ij)=1/((j−i)W_n) on the shift vertices, with W_n=Σ_(i<j)1/(j−i). Give adjacent base vertices x=(i,j),y=(j,k) the edge probability weight μ_x μ_y/K_n, where K_n is the sum over all such adjacent pairs.

Let m=E[μ(M)], and let b be the average probability that both endpoints of a weighted base edge are in M. Every spoke is kept with probability at least ε, so m≤1−ε. A retained base edge cannot have both its spokes present. Consequently for each base edge xy,
```
Pr(x,y both in M) ≤ Pr(x in M)+Pr(y in M)−ε.
```
The two endpoint marginals of the edge weights, added together, are asymptotic to 2μ in total variation. To see this, the weight at vertex (i,j), counting both roles, is
```
μ_(ij) (H_(i−1)+H_(n−j))/(W_n K_n),
K_n = Σ_j H_(j−1) H_(n−j) / W_n².
```
For j at distance at least n/log n from the ends, both harmonics are log n+O(log log n); outside this bulk they are bounded by log n+O(1). Thus W_n~n log n and nK_n→1. Vertices with an endpoint outside the bulk have total μ-mass O(1/log n), by summing the incident harmonic weights at their labels. The displayed density tends uniformly to 2 on the bulk and stays bounded on the boundary. Averaging the probability inequality proves b≤2m−ε+o(1), uniformly in the palette.

## Repair any missing set into an independent set

For each label j write I_j,O_j for the μ-masses of pairs in M ending or starting there. All conflict mass is Σ_j I_j O_j. At each j forbid whichever of its two roles has less mass. The surviving pairs have no shift conflict, and the weight removed is at most
```
Σ_j min(I_j,O_j) ≤ √(n Σ_j I_j O_j).
```
A pair may be counted twice in the removal bound, which only helps. Let a_n be the maximum μ-mass of an independent family. In each outcome μ(M)≤a_n+√(n Σ_j I_j O_j). Taking expectation and using Cauchy–Schwarz gives m≤a_n+√(nK_n b).

By the [harmonic shift dual](https://github.com/eliottcassidy2000/math/blob/dfd74b4d86a3e4b2f00ff1e91ad9eb361e8bc24b/research/erdos592-shift-harmonic-dual-and-alternating-mode.md), a_n→1/4. Pass to a subsequential limit m_* of m. Then
```
m_* ≤ 1−ε,   0 ≤ 2m_*−ε,   m_* ≤ 1/4+√(2m_*−ε).
```
If ε≤1/2 the desired conclusion is immediate. Otherwise m_*>1/4 and squaring gives ε≤2m_*−(m_*−1/4)². The right side is increasing for m_*≤1, so use m_*≤1−ε and solve 3ε≤2−(3/4−ε)². The positive boundary is √2−3/4.

For comparison, on each isolated cone an unrestricted scheme obtains ε=(√5−1)/2: keep spokes independently with probability ε, keeping a base edge unless both its spokes survived. The base itself is triangle-free, and each base edge then survives with probability 1−ε²=ε. This gives a lower bound for the cone experiment only, not a compatible palette on all Darby triangles.

## Archive mechanisms

* [The owner-pivot primal/dual repair test](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/01-canon/theorems/THM-2384-owner-pivot-primal-dual-obstruction-and-two-probe-repair-corner.md) keeps a marked pivot contribution separate from its global balance. Here multiplying incoming and outgoing masses at each named pivot measures the conflict cost exactly.
* [The Fibonacci zero slot](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/05-knowledge/results/odd_cell_gluing_20261023/ZERO-SLOT.md) is a reminder that missing a vertex can change admissibility despite being invisible to one count. Here missing spokes are tracked as a base *configuration*, not just a count of deletions.
* [The 27-context path-cover probe](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/05-knowledge/results/session294_context_27_20261113/README.md) organizes a global invariant by local exterior excursions; we likewise sum local two-vertex conflicts by their common endpoint, but with explicit probability weights instead of factorial multiplicities.

The following exact checker tests the repair step on all missing sets of the six-label shift graph, in integer-scaled harmonic weights.

```js
const n=6,L=60, pairs=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j,L/(j-i)]);
let audits=0;
for(let mask=0;mask<(1<<pairs.length);mask++){
 const I=Array(n).fill(0),O=Array(n).fill(0);let total=0,conflicts=0;
 const P=pairs.filter((_,a)=>(mask>>a)&1);
 for(const [i,j,w] of P){O[i]+=w;I[j]+=w;total+=w;}
 for(const [i,j,w] of P)for(const [k,l,u] of P)if(j===k)conflicts+=w*u;
 const cost=I.reduce((s,x,j)=>s+Math.min(x,O[j]),0);
 const cut=P.filter(([i,j])=>O[i]>=I[i]&&O[j]<I[j]);
 const left=cut.reduce((s,x)=>s+x[2],0);
 if(left<total-cost||cost*cost>n*conflicts||conflicts!==I.reduce((s,x,i)=>s+x*O[i],0))throw Error(mask);
 audits++;
}
if(audits!==32768)throw Error(audits);
console.log(audits+" exact repair instances");
```
