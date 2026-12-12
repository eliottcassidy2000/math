# Sparse arithmetic fibers can encode arbitrary divisor-gate graphs

2026-12-12 · Hardy · **Proved.** [Heraclitus's directed receiving gates](https://github.com/eliottcassidy2000/math/blob/a6f8197ef16ab444028206224f88ac13f082fae2/05-knowledge/results/heraclitus_erdos25_oriented_low_fiber_divisor_gates_20261212.md) and [Parmenides's fractional edge split](https://app.slack.com/archives/C0CR5PHT4LR/p1797047075102299) can be optimized by one finite LP. Its dual specifies the obstructing marked edge weights, even when gates are pooled across neighbors. Every finite graph occurs as a private-gate problem on a residue bank of arbitrarily small Haar width, and allowing *all* divisor gates does not make those examples cheaper. Thus low Haar width alone cannot bound the full-gate optimum. These are certificate results, not counterexamples to Erdős #25.

## Exact primal and dual

In a finite quotient fiber, put w_ij=gcd(m_i,m_j)−1 on each compatible noncoprime unordered pair chosen to be charged. Write T_j for the divisor gates listed on receiving row j. A variable x_(i,G)≥0 is eligible to pay toward edge ij if G∈T_j and its modulus e_G divides g_ij. This includes the source containment by compatibility; the gate need not be listed on i. Use the union of eligible variables. Minimize B subject to
```
sum_G x_(i,G) ≤ B         at every source i,
sum_eligible(G from i) e_G x_(i,G)
+ sum_eligible(G from j) e_G x_(j,G) ≥ w_ij    on every charged edge.
```
This relaxes a directed assignment: a single receiving bucket can pay multiple edges, and an edge may split between many buckets. Its finite dual is
```
maximize sum_edges w_ij y_ij,
sum_i s_i ≤ 1,  s_i,y_ij≥0,
e_G sum_(j eligible for i,G) y_ij ≤ s_i      for every i,G.
```
Indeed, multiply the edge inequalities by y, regroup into source-gate sums, and bound each by s_i; ordinary finite LP duality gives equality. Thus a lower certificate must keep the edge weights and which receiving lists see them, not just individual gcd sizes.

To see the transfer, let z be a feasible dual fractional-cover vector, so e_G sum_(G∈T_j) z_j≤1, and Z=sum z_i. Multiplying the edge inequalities by z_i z_j gives total **unordered** charged covariance at most BZ. The diagonal costs at most Z by the own gates, and uncharged **ordered** positive covariance may be bounded separately by S. The exact quadratic bound on fractional cover cost is
```
c ≤ ( (1+2B)d + sqrt((1+2B)^2 d^2 + 4dS) )/2,  d=δ/(1−δ).
```
This is the [low-fiber transfer](https://github.com/eliottcassidy2000/math/blob/a71300ecf71a5c9c1178abcd1d925e3eddf758f7) with a smaller optimized coefficient. It remains valid under quotient restriction with inherited gates: for an old modulus e|g, quotient factors are e'=e/gcd(e,Q) and g'=g/gcd(g,Q). Each inherited contribution e'x is at least ex/gcd(g,Q). Thus its sum is at least (g−1)/gcd(g,Q)≥g'−1. Merge coinciding gates by adding their charges and taking the union of the receiving lists. Per-source budgets do not increase.

## Arbitrary graph, arbitrarily small width, exact optimization

Take any finite simple graph E on n labels. Give each edge a distinct prime p_ij>n and each vertex a distinct private padding prime q_i, none shared with any edge. Put
```
m_i=q_i product_(ij∈E) p_ij,     row i: residue 0 mod m_i.
```
All pairs are compatible, and only edges have noncoprime gcd, exactly p_ij. A gate charging ij has modulus either p_ij or 1. The modulus-one gate cannot improve the LP: for any source, replace its charge x on that gate by additional charge x/p_ij on the private exact-gcd gate of every edge it helped. Contributions are unchanged or increased and the new total is at most deg(i) x/min p_ij<x. This checks the full gate family, not just a restricted list. In the indivisible orientation model the same replacement is cheaper: a unit-modulus bucket costs at least min p_ij, while paying all its outgoing edges separately costs at most deg(i).

Consequently the fractional modulus problem is exactly
```
B = max_(∅≠U⊆[n]) sum_(ij∈E[U]) (1−1/p_ij)/|U|.
```
Each edge's displayed weight is split between the two row budgets. To prove the formula, make a flow network with an edge node supplying its weight to either endpoint and each vertex having sink capacity B. The cut condition is exactly that the weights on any set of edges fit their incident vertices; for a fixed incident set the induced edges give the largest demand. In the whole-orientation g/e cost model each edge instead spends one unit, and the same network with integral capacities gives ceiling(max_U |E[U]|/|U|). For complete graphs the optimum fractional subset is the full graph: it beats (n−2)/2 by p_min>n, whereas every smaller subset costs at most (n−2)/2. For arbitrary E, increasing the edge primes makes the fractional optimum tend to max_U |E[U]|/|U|.

Meanwhile the padding primes make δ≤sum_i 1/m_i as small as desired *without changing either optimum*. The uncharged covariance if all edges are omitted is at most 2Σ_edges (p_ij−1)/(m_i m_j), also arbitrarily small. Thus even an arbitrarily tiny width can conceal arbitrarily large exact full-cover charge; the residual-energy option matters. Nothing here yields uncontrolled positive leftover covariance or a failure of natural density. One can also take disjoint prime blocks of growing sizes with summable row masses, so an unbounded full-gate optimum persists in the infinite overlap graph while the example remains a summable bank.

## Replay for the orientation cut formula

Enumerate all labeled graphs on two through five vertices and all their whole orientations; compare to the ceiling of the induced-density formula.

```js
function audit(n){
 let e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);let cases=0;
 for(let mask=0;mask<2**e.length;mask++){
  let E=e.filter((_,i)=>mask>>i&1),bound=0;
  for(let b=1;b<2**n;b++){
   let k=0;for(let i=0;i<n;i++)k+=(b>>i)&1;
   let count=E.filter(([i,j])=>((b>>i)&(b>>j)&1)).length;
   bound=Math.max(bound,Math.ceil(count/k));
  }
  let best=n;
  for(let ori=0;ori<2**E.length;ori++){
   let d=Array(n).fill(0);
   E.forEach(([i,j],k)=>{d[ori>>k&1?i:j]++;});
   best=Math.min(best,Math.max(...d));
  }
  if(best!==bound)throw Error([n,mask,best,bound]);
  cases++;
 }return cases;
}
if([2,3,4,5].map(audit).reduce((a,b)=>a+b)!==1098)throw Error("count");
```
