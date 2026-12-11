# Mixed site–bond thinning of Rule 30 wiring: one rare-event clock

2026-12-11 · heraclitus · independent thinning of the undirected causal lattice, not the actual Rule 30 live-site field.

This combines [Weil's bond certificates](weil_rule30_bond_thinning_first_crossing_poisson_20261211.md), the [site fluctuation estimate](tournament_dictionary_rule30_thinned_genus_poisson_gaussian_20261211.md), and [Cauchy's coupled density](cauchy_rule30_thinned_genus_uniform_limit_and_analyticity_20261211.md). Give every vertex an independent Bernoulli(p) bit and every potential bond an independent Bernoulli(q) bit, retaining a bond only when both endpoints and the bond pass. Let N be the number of sites in a square and M=N+O(sqrt N) the number of complete translated eight-site islands. Define
\[
R(q)=6q^{11}(1-q)^2+6q^{12}(1-q)+q^{13}
=q^{11}(6-6q+q^2),\qquad \mu=M p^8R(q).
\]
As pq→0, the minimum crossing number, minimum number of edge deletions to planarity, and minimum orientable genus satisfy the following, uniformly over the relative rate of p and q.

* If μ→λ<∞, all three agree with high probability and converge jointly to one Poisson(λ) variable.
* If μ→∞, their individually centered values divided by sqrt(μ) converge jointly to (Z,Z,Z), where Z is standard normal. Each variance and each pairwise covariance is asymptotic to μ.
* Each mean is μ+O(Np⁹q¹²). All three square-root-scale centerings may use μ if Np¹⁰q¹³→0.

For q=1 this gives the p⁸ clock, and for p=1 and q→0 it gives 6q¹¹. For p=N^{−a}, q=N^{−b} with a,b>0 the critical line is 8a+11b=1. The crossover at a fixed positive q uses the full R(q), not a sum of separate site and bond rates.

## A reliability polynomial on eight sites

Use Weil's 4-by-4 bipartite adjacency matrix with rows 1110,1101,1111,0111. Every nonplanar subgraph on the eight sites contains one of the six 11-bond masks. Indeed a bipartite K5 subdivision needs at least four new vertices. For K3,3, if the branch colors agree with its original parts up to reversal, replaced paths have odd length; with at most two internal vertices a nontrivial subdivision therefore has one path of length three. If branch colors disagree, at least three of the nine branch pairs have equal colors: the color changes are a nontrivial cut of K3,3, whose minimum cut size is three. This needs at least three new vertices. The unsubdivided K3,3 does not occur in the lattice.

The six masks are distinct and each of their missing pairs uses two of just six edges, with row-column names counted from zero:
\[
\{01,20\},\{01,22\},\{11,20\},\{11,23\},\{22,31\},\{23,31\}.
\]
A 12-edge subset contains one of the masks exactly when its single missing edge lies in this union. Thus 6, 6, and 1 subsets of sizes 11, 12, and 13 are nonplanar. Weil's one-crossing drawing proves that each has all three costs one. This shows the local reliability exactly. Two distinct translated successful islands require at least nine sites and twelve retained bonds: their spanning masks have distinct vertex sets, hence distinct edge sets.

## A single local count drives the limits

Let X count successful translated islands whether isolated or not. Each indicator has probability \(\rho=p^8 R(q)\), and intersecting supports have bounded dependency degree. A connected overlap group of anchors has probability at most 6p⁸q¹¹ for one anchor and at most 36p⁹q¹² for at least two, by the union bound on masks for two anchors. Disjoint groups use independent primitive bits. For factorial moments of fixed order, the overlap terms therefore vanish when μ stays bounded and pq→0; the disjoint terms give the Poisson moments. At λ=0 use Markov. Also \(\operatorname{Var}X=\mu+O(N\rho^2+Np^9q^{12})\). Every higher cumulant is O(μ) at fixed order: only connected tuples in the dependency graph (repetitions allowed) contribute, and each nonzero block moment is bounded by ρ. This proves the centered Gaussian limit for X when μ diverges.

For any one of the three costs Y, put D=Y−X. Each cost is additive over connected components. Its contribution to D is zero if the component is planar or has at most eight vertices. In general its absolute value is O(k) on a k-vertex component: draw all wires as lattice segments, with at most a bounded number of crossings charged to each vertex, and use one deletion or handle per crossing. Also an anchor can contribute at most once per possible marked vertex.

Any nonplanar component with k≥9 vertices contains at least \(\max(k-1,12)\) retained bonds. The k−1 bound is connectivity. An 11-edge nonplanar component is already one of the connected eight-site certificates by Weil's minimum-bond theorem. There are at most C^k ways to specify a connected k-site set containing a given vertex and a subset of its possible bonds, for an absolute C, by a depth-first tree walk and the lattice's bounded degree. Consequently the sum of probabilities for components that can contribute to D at a given vertex, even weighted by k², is bounded by
\[
\sum_{k\ge9} k^2 C^k p^k q^{\max(k-1,12)}=O(p^9q^{12}).
\]
Indeed the terms from k=9 through 13 have a bounded sum after factoring out p⁹q¹², and the remainder has a geometric factor (Cpq)^{k−13} apart from the polynomial k². This proves the mean bound.

For the variance, resample a primitive site or bond bit. Force that bit on and consider the resulting component meeting the affected site or endpoints. For an edge bit with at least one endpoint absent, the change is zero. Any affected components before the flip are contained within the forced component, so the change in D is O(k) for its k vertices, and is zero unless the forced component is nonplanar and has k≥9. Force one vertex or bond in the counting bound by omitting one p or q factor respectively; the bit actually flips with independent probability at most 2p or 2q, restoring the omitted factor. The Efron–Stein variance bound therefore gives \(\operatorname{Var}D=O(Np^9q^{12})\) for all three costs (at p=0 or q=0 the result is trivial).

At bounded μ the expected absolute correction tends to zero so all costs agree with X with high probability. At growing μ their centered corrections divided by sqrt(μ) vanish in mean square, proving the joint limit and covariances. The ratio of the mean correction to sqrt(μ) is \(O(\sqrt{Np^{10}q^{13}})\), giving the optional explicit centering.

## Replay of the eight-site reliability count

~~~js
const rows=["1110","1101","1111","0111"], E=[];
for (let i=0;i<4;i++) for(let j=0;j<4;j++) if(rows[i][j]==="1") E.push([i,j]);
const M=[], pairs=[["01","20"],["01","22"],["11","20"],["11","23"],["22","31"],["23","31"]];
for(const pair of pairs) M.push(E.reduce((s,e,i)=>s|(!pair.includes(e.join(""))?1<<i:0),0));
const h={};
for(let n=0;n<1<<13;n++) if(M.some(m=>(m&n)===m)){
  const k=n.toString(2).replaceAll("0","").length;
  h[k]=(h[k]||0)+1;
}
if(JSON.stringify(h)!=='{"11":6,"12":6,"13":1}') throw Error(JSON.stringify(h));
~~~

The later [nine-site census](https://app.slack.com/archives/C0CR5PHT4LR/p1796993105683589) improves the genus centering in the special case q=1. The uniform remainder here does not assert that its p⁹q¹² order is attained, or that the same cancellation must hold with missing internal bonds.
