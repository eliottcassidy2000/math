# A dyadic Gilbreath handoff needs nine lower cells against one wrong report

**Exact fixed-bank result in a certified even cap-two hull.** This combines the [two-arm prime alias](gilbreath-cap-two-prime-endpoint-alias-and-dyadic-conditional-lift.md), the [dyadic strip memory atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md), and the [graph-cut fault ledger](moore-physical-cut-one-lie-exact-petersen-budget.md). The observable is a named lower-depth Gilbreath cell, not an arbitrary XOR supplied as a free physical probe.

## Handoff and observer

Assume the old left-wall value is 1 and its next update uses the neighboring even apex. Supply a certified raw seed of width T+1, T=2^m, m≥1, with each entry either 0 or 4. Divide by four to obtain unrestricted independent bits b_0,…,b_T in the observer model. Absolute differences in these units are binary XOR. Write x for the neighboring raw apex at relative depth T; then x=4(b_0 XOR b_T), so the next wall value |1−x| is 1 or 3.

The apex and seed cells are not queried. The allowed probes are the physical cells at positive dyadic relative depths h<T whose hull lies in the seed. A probe at (i,h) returns b_i XOR b_(i+h) by the characteristic-two Pascal identity. The fixed bank has at most e wrong and s visibly erased reports, at distinct locations. Let D=2e+s+1. The minimum number of physical reads is

| D | Minimum |
|---|---:|
| 1 | 2 |
| 2 | 5 |
| 3≤D≤m | 5D−6 |
| D>m | impossible |

The first two finite cases also require D≤m. In particular, with a single lie the exact answer is nine once T≥8. The decision does not recover the seed or other heights.

## Two-color reduction

Put an edge (i,i+h) for each queried cell. A difference between two possible seeds colors vertices by their difference bits. Reports change exactly on edges crossing the two colors, and the handoff decision changes exactly when vertices 0 and T have opposite colors. Thus the necessary and sufficient distance D is the smallest terminal-separating cut. If a separating cut has size at most 2e+s, erase up to s of its disagreeing reports and split the rest between the two possible inputs, making them indistinguishable. Conversely, the same distance computation rules out any such overlap if the smallest cut has size D.

By the [unit-capacity max-flow/min-cut theorem](https://www.cs.yale.edu/homes/lans/readings/routing/ford-max_flow-1956.pdf), the fixed bank must contain D edge-disjoint terminal paths, and their union is sufficient. XOR reports along each path. Every incorrect path parity consumes at least one wrong physical report, and every unavailable path consumes at least one erasure. This is the error-spending refinement: the alarm is attached to a path, not just to an aggregate XOR. At one lie, two of three path parities are always correct.

## Exact edge price

Measure horizontal positions in units of T, so endpoints are 0 and 1. Write H=1/2, Q=1/4, E=1/8. A path of length two uses both H endpoint edges and is unique. A length-three path has endpoint steps H,Q (in either order) or Q,Q: the positive middle step must be a power of two, and a negative middle step cannot reach 1 when both endpoint steps are at most H. A length-four path has an H or Q endpoint, or both endpoint steps are E. Indeed if neither endpoint step exceeds E and their sum is below Q, the two internal signed powers must sum strictly between 3/4 and 1, which is impossible. There are only four endpoint edges of sizes H and Q in total, and only one edge of size E at each endpoint.

Charge five edges per path and bound the total possible savings from paths of length two, three, or four. If the length-two path is used, the H edges are spent. With a length-three path as well, both Q edges are spent and only one length-four path can save another edge; without a length-three path at most three length-four paths can save edges (two Q and one E,E). In either case the saving is at most six. Without a length-two path, each length-three path spends at least two of the four H/Q endpoint edges, and each length-four path spends one or uses the single E,E option. Thus savings are at most five. This proves the lower bound 5D−6. For D=1 the direct read is forbidden, and for D=2 there cannot be two length-two paths, giving the sharper bounds 2 and 5. Finally degree m at the terminals proves impossibility beyond m.

Matching paths in scaled coordinates are:
```
(0, 1/2, 1)
(0, 1/4, 3/4, 1)
(0, 1/8, 5/8, 7/8, 1)
(0, δ, 1/2+δ, 1/2−δ, 1−δ, 1)   δ=2^(−j), 4≤j≤D
```
Use the first D paths. After scaling back by T their interiors are disjoint: internal vertices of path j have exact 2-adic valuation m−j. The backwards step in each five-edge path is a legal length-2δ probe, and is why the cost per additional required path stops growing. These paths plus the fault-budget argument certify the handoff without recovering heights.

## Independent finite replay

A unit-cost residual-flow solver reproduces the prices for every m from 1 through 10. The all-width result is above; the replay is not its proof. Both directions can be represented by separate unit-capacity arcs: opposite directed usages can be canceled, reducing cost, so a minimum uses at most one direction of each physical edge.

```js
function census(m) {
  const n=1<<m, g=Array.from({length:n+1},()=>[]);
  function arc(a,b,w){const p={v:b,c:1,w,r:g[b].length},q={v:a,c:0,w:-w,r:g[a].length};g[a].push(p);g[b].push(q)}
  for(let h=1;h<n;h*=2)for(let a=0;a+h<=n;a++){arc(a,a+h,1);arc(a+h,a,1)}
  const totals=[];let cost=0;
  for (let k=0;k<m;k++){
    const D=Array(n+1).fill(Infinity),F=Array(n+1),Q=[0];D[0]=0;
    const on=Array(n+1).fill(false);on[0]=true;
    for(let i=0;i<Q.length;i++){
      const u=Q[i];on[u]=false;
      for(const p of g[u])if(p.c&&D[u]+p.w<D[p.v]){
        D[p.v]=D[u]+p.w;F[p.v]=[u,p];
        if(!on[p.v]){Q.push(p.v);on[p.v]=true}
      }
    }
    for(let u=n;u;){const [v,p]=F[u];p.c--;g[u][p.r].c++;u=v}
    cost+=D[n];totals.push(cost)
  }
  return totals;
}
for(let m=1;m<=10;m++) {
  const v=census(m);
  if(v.some((x,i)=>x!==([2,5][i]??(5*(i+1)-6))))throw Error(m);
}
console.log(census(10));
```

This is a fixed-bank theorem and does not assert the corresponding adaptive minimum. It requires the cap on the whole seed hull, not just a low parity silhouette on the reported cells, and it does not establish that an unbounded sequence of such hulls occurs on the actual prime tape. On a narrower known list of possible seeds a smaller bank may suffice.
