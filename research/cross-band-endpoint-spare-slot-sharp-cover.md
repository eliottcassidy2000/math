# Exact spare-slot cover for mixed endpoint boards with a cycle opening

Extend [Euler's six-read pentagon–tetrahedron bank](https://github.com/eliottcassidy2000/math/blob/5f32b3620c36082a8a44c30496aad4e6c6b9ba2f/research/cross-band-endpoint-parity-pentagon-tetrahedron.md) and [Gauss's arbitrary pooled linear model](https://github.com/eliottcassidy2000/math/blob/2ea5845a4315849624ff50d7afe1a6757f1ab084/research/cross-band-pooled-parity-heterogeneous-bonus-and-spread.md).

There is at most one nonzero vertex cut across the boards. One faultable report is the XOR of at most one named endpoint comparison per board. A whole tuple cannot be repeated, but a component may recur in a different tuple. We ask only zero versus nonzero. Assume at least one n-vertex board (n≥5), and smaller boards of orders m_i≥4. For this theorem the first n reports are a fixed opening, using the n distinct edges of a cycle on each largest board. Smaller projections may be arbitrary, with repetitions and omissions. Only after this opening do we use feedback.

**Theorem.** In this class the exact worst-case budget is n+1 if
```
sum_i min(n, 6(n−m_i)) >= n,
```
and n+2 otherwise. For one small board the criterion is n≥ceil(6m/5). Thus orders 4→5 and 5→6 give the one-report saving, but 6→7 does not for this opening. Two order-12 spares with an order-13 board cannot give the saving; three can. The order-10 Petersen to order-12 icosahedral example meets the one-spare threshold exactly in the *endpoint* menu, not the raw-edge menu.

## Opening lower bound: the large board freezes its projection

Every opening must have minimum nonzero weight at least two on every board if only one more report is allowed. A word of weight zero or one can reach the all-zero opening with at most one fault. Whichever the final true bit on that state, the all-zero state can match it with at most one fault (none already spent). Therefore the multigraph of small comparisons is connected and bridgeless; ignore omissions, count repeated edges separately.

For a lone positive at slot j, the all-zero state remains possible but has spent the fault. For every largest board, all even true words e_j+e_k (k≠j) are live. They form a basis of its cut code in report coordinates. A successful final report is forced to read 1 on all of them, so its projection on each largest board must be the same endpoint comparison as in slot j. Equal pair masks on a binary vertex cut space are the same unordered endpoint pair. Likewise a change on a small board is legal only when its new comparison reads 1 on every weight-two cut whose observed word includes j. We call such a fresh small-board replacement a spare at slot j.

If a smaller projection edge joins two vertices of degree two, the two singleton cuts are both live. A repair must compare those very two vertices to read 1 on both. Thus that slot has no spare on this board. With e≤n edges and t degree-two vertices, degree counting gives t≥3m−2e. At least 2t−e edges have two degree-two ends: the 2t incidences cannot occupy more than e distinct edges. Hence at least max(0,6m−5n) slots have no spare, and the number of slots a small board can cover is at most min(n,6(n−m)).

## Construction: this many spares, with freely chosen slot locations

Put r=min(n−m,ceil(m/5)), use a cubic 3-edge-connected multigraph on 2r vertices, and subdivide its 3r edges with the remaining m−2r vertices. For r=1 use three parallel edges. Otherwise take the cycle on 2r vertices plus the antipodal matching. A putative two-edge cut would have exactly two cut cycle edges and no cut matching edge; a nonempty proper cyclic interval cannot have all its antipodal mates inside (pass to its shorter complementary interval if necessary). So the core is 3-edge-connected.

Distribute subdivisions so that each chain gets one before any gets a second. All weight-two cuts of the subdivided graph are intervals of interior vertices of a single chain: if the core labels are not constant, at least three chains are crossed; if they are constant, any nonempty opposite component costs two chain edges. A chain with no subdivision needs no special replacement, as its edge lies on no weight-two cut. For either end edge of a nontrivial chain, compare its adjacent interior vertex with the *other* core endpoint. This is fresh and reads 1 on every live interval through that end edge. Interior edges have two degree-two ends and are precisely the blocked slots. Omissions are spare slots, since no rival there sees a positive: replace the omission by any comparison.

The number blocked is max(0,m−5r)=max(0,6m−5n). Append omissions to reach n slots. Because one can permute the small-board rows independently, the indicated capacities cover all n slots exactly when their sum is at least n. During feedback, change just one eligible small projection in the lone-positive row and keep every other projection. The pooled tuple is fresh because its largest-board component occurs only in that row. Opening zero or at least two positives decides already. A lone positive costs exactly one more read when a spare is available.

If the capacity bound fails, an n+2 strategy uses an m-cycle (padded with omissions) on every smaller board at opening. After a singleton at slot j, on each participating cycle test the two length-two chords across the opening edge j (pair it first with its predecessor, then with its successor); omit the boards that were zero at j. Any weight-two rival through j reads 1 on at least one of the two pooled tests. The reports are both fresh and distinct since the largest-board cycle has length at least five. The n-opening-only strategy cannot decide a singleton, as seen already from the largest board's even code.

### Exact finite replay of the per-board construction

```js
function bank(n,m){
 let r=Math.min(n-m,Math.ceil(m/5)),h=2*r,t=m-h;
 let core=h===2?[[0,1],[0,1],[0,1]]:[
  ...Array.from({length:h},(_,u)=>[u,(u+1)%h]),
  ...Array.from({length:r},(_,u)=>[u,u+r])
 ];
 let p=[];
 core.forEach(([u,v],j)=>{
  const I=Array.from({length:Math.floor(t/core.length)+(j<t%core.length)},(_,k)=>h+j+k*core.length);
  const P=[u,...I,v];
  for(let i=0;i+1<P.length;i++)p.push([[P[i],P[i+1]],P.length===2?null:i===0?[P[1],v]:i===P.length-2?[P.at(-2),u]:"blocked"]);
 });
 while(p.length<n)p.push([null,[0,1]]);
 return p;
}
function cut(E,state){return E?((state>>E[0])^(state>>E[1]))&1:0}
function test(n,m){
 const p=bank(n,m);
 const canon=E=>E?[...E].sort().join(","):"_";
 if(p.length!==n||p.some(([E,F])=>F!=="blocked"&&canon(E)===canon(F)))throw Error("bad bank");
 for(let state=1;state<(1<<(m-1));state++){
  const w=p.map(([E])=>cut(E,state));
  const k=w.reduce((a,b)=>a+b,0);
  if(k<2)throw Error("opening");
  if(k===2&&p.some(([,F],j)=>w[j]&&F!=="blocked"&&!cut(F,state)))throw Error("repair");
 }
}
for(let m=4;m<=14;m++){
 const n=Math.ceil(6*m/5);
 for(let N=m+1;N<=n+3;N++){
  test(N,m);
  if(bank(N,m).filter(([,F])=>F==="blocked").length!==Math.max(0,6*m-5*N))throw Error("bad slot count");
 }
}
```

This does not claim the lower bound for a fully adaptive opening, separately faultable constituent cells, or arbitrary Collatz trajectories.

**Archive transfers.** The [rooted tournament fourth-trace cut code](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) shows why pair masks are determined by the cut space, not by path spelling. The [multiclock prime-layer cut criterion](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) keeps all disconnected layers separate; analogously a single uncovered report slot is fatal, even if the aggregate dimension looks sufficient. The [guarded Ferrers ternary address](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) uses a marked spacer rather than one global parity; here the physical spacers are the named subdivisions between high-degree contacts.
