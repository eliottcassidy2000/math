# Exact finite-copy fault budget of a forest-grafted Davenport read bank

2026-12-22. Extends [Hardy's unlimited tree read theorem](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/05-knowledge/results/hardy_pair_parity_reads_exact_tree_bmatching_20261211.md) and the present [path-host refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797939739828839). The physical copies are finite, not an infinite parallel-edge abstraction.

Let T be a forest on m independent bits. We can read a vertex v at most P_v times and an edge e's XOR at most E_e times. All copies are physically separate. Requiring rank after t-1 erasures is exactly requiring every nonempty support cut in the graph with fixed zero apex to have capacity at least t. The cost is the selected number of reads. Put h=floor(t/2) and C_e=min(E_e,h).

**Theorem.** If
    P_v + sum_{e incident v} C_e >= t    for every v,
then the exact optimum, even when the finite singleton and pair capacities bind, is
    B = mt - M,
    M = max {sum_e x_e : 0<=x_e<=C_e, x_e integral, sum_{e incident v}x_e<=t}.
Equivalently M=min_{X subset V} [t|X| + sum_{e wholly outside X} C_e].
This is a bipartite capacitated flow, and the cut expression gives its dual witness.

**Proof.** First relax all singleton caps. If an edge has multiplicity >h, tight connected support cuts on both sides of that edge would be disjoint (it is a bridge); their union cut is <=2t-2e<t. Thus we can move one copy to the singleton at the endpoint whose side has tight cuts, without increasing cost or violating any cut. Repeat. With edge multiplicities at most h, singleton degree >=t is sufficient: for a connected support S the cut is at least t|S|-2h(|S|-1)>=t. Nonconnected supports add. Given excess singleton degree at a vertex, delete a singleton if possible, else replace one incident positive edge with a singleton at its other endpoint. This reduces the excess by one, preserves other degrees, and costs no more. Thus the relaxed optimum is the stated packing; it is a lower bound for the capped problem.

For the reverse, begin at any maximizing packing x. Do NOT insist that all vertex degrees remain t while repairing capped singletons. If a vertex v has sum x < t-P_v, some incident edge has unused capacity C_e by the hypothesis. Increment that edge. With singleton multiplicities s_v=max(0,t-sum x), the bank cost changes by 1 minus the number of endpoints whose previous edge degree was less than t. Since v was such an endpoint, cost never rises. Every increment maintains the edge cap and moves a selected deficiency toward zero; no other deficiency can grow. Stop when all s_v<=P_v. Even if some edge degree now exceeds t, the connected support bound above still holds. This constructs a bank at most the relaxed lower bound, hence exactly optimal. No actual forbidden extra singleton was committed during this mathematical construction; only the final bank is selected.

## Actual XOR-graft compiler

For the ordinary systematic C4 graph-graft compiler with R_e copies of a gate on each edge, E_e=3R_e and P_v=4+sum E_e over incident edges: four systematic copies and three singleton reads per incident gate, plus the pair reads. Frozen zero coordinates do not help cuts. For every nonempty support S, the full-tape cut is 4|S|+2 sum of E_e over edges touching S, so its minimum is exactly d_full=min_v(4+2 sum E_e at v). Consequently t>d_full is impossible. For every t<=d_full the theorem's hypothesis automatically holds: if any E_e>h, then P_v+C_e >= E_e+h>=t; otherwise C_e=E_e for all incident edges, and the full singleton capacity condition is precisely the hypothesis.

So the formula solves ALL possible erasure levels of a physical forest-grafted bank, not just the levels where pair copies are unlimited. If R is uniform positive and the tree has at least two vertices, d_full=4+6R. On a path specifically M=(m-1)min(3R,floor(t/2)), so B=t+(m-1)(t-min(3R,floor(t/2))). The first extra physical-copy price is t=6R+2; the maximum possible t is 6R+4. For R=1 these are 8 and 10. At t=10 the path formula is 7m+3 instead of the unlimited 5m+5. A star with m leaves plus hub has M=min(t, m min(3R,h)). The excess singleton degrees at the hub are allowed and sometimes unavoidable. Example: five vertices, R=1,t=10, optimum 40; all four edges have multiplicity three and each leaf has seven singleton reads, hub none. This realizes the same bound although the hub degree is 12>10.

## Arbitrary capacities outside the theorem's condition

There is still an exact O(m t^2) integer DP for arbitrary caps, even infeasibility. For a rooted subtree define f_v(g) as the minimum selected internal edge and apex cost for which all nonempty cuts NOT containing v have weight >=t, and the minimum cut over supports containing v (inside subtree, parent omitted) is g, clipped at t. Initialize f_v(p)=p for 0<=p<=min(P_v,t). At a child w, choose its state g and parent multiplicity e<=min(E,t), with e+g>=t. Its contribution to the new minimum cut is r=min(e,g). Thus h_w(r) is the min of:
- r + min_{g>=max(r,t-r)} f_w(g) if r<=E;
- max(r,t-r)+f_w(r) if max(r,t-r)<=E.
The first case e=r; the second g=r. Suffix minima compute all h in O(t). Convolve f_v and h by min-plus with index clipped at t, one O(t²) merge per child. Read f_root(t). Child constraints ensure every cut not containing root is secure; root-containing cut independently either includes or excludes each child, hence exactly the min rule. Clipping is safe because no cost-optimal read multiplicity need exceed t, and all comparisons with a subtree value use thresholds at most t. Forest components add. Store argmins to reconstruct the selected physical copies. Counterexample to extending the simple packing formula to *all* capacities: t=3, two vertices, E=3, P=(0,3). The only feasible choice takes all six copies; relaxed packing predicts five.

## Three old mechanisms pulled through the source atlas

- [Fourth-simplex marked matching response](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/05-knowledge/results/fourth_simplex_parity_cube_and_matching_response_20261126/README.md) separates named disjoint marked edges from aggregate counts. Our packing keeps a separate cap on every physical pair rather than an average degree.
- [S99 tournament apex cut defect](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/07-reflections/tournament-apex-cut-defect-supplies-n8-values-codex-s99.md) keeps the literal insertion distribution instead of raw cut size. Here the opposite direction works: the exact tree boundary collapses to a scalar cut state, but only after the cut split proof.
- [Pinned-tree prime-power minimum-loss DP](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/weil-pinned-prime-power-tree-loss-budget-dp.md) exchanges a huge arithmetic carrier for an exact scalar boundary recursion. Here the boundary minimum is clipped at t instead of the mass rounded at a prime-power layer.
- [Carrier/interface seed atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/carrier-interface-budget/seed-atlas.md): distinguishes physical coordinates from projections and motivates testing saturation against finite capacity, not merely rank.

This is a finite graphic observation theorem for the arithmetic compiler. It does not solve a numbered Erdős problem or extend the forest inequality to cyclic hosts.

## Replay (JavaScript)

168 arbitrary small tree/capacity instances compared against literal all-cut exhaustive selection, 54 satisfy the theorem's hypothesis and independently match the packing optimum. Six stars at R=1, every t=1..10, agree with packing by the capped DP.

```js
function brute(n,edges,t,P,E){
let best=Infinity,tot=0;
const es=edges.map(([u,v],i)=>[u,v,E[i]]), a=Array(n).fill(0), e=Array(es.length).fill(0);
function walk(i,c){if(c>=best)return;if(i<n){for(let j=0;j<=Math.min(P[i],t);j++){a[i]=j;walk(i+1,c+j)}return}
if(i<n+es.length){let k=i-n;for(let j=0;j<=Math.min(E[k],t);j++){e[k]=j;walk(i+1,c+j)}return}
tot++;for(let S=1;S<(1<<n);S++){let d=0;for(let j=0;j<n;j++)if(S>>j&1)d+=a[j];for(let j=0;j<es.length;j++){let [u,v]=es[j];if(((S>>u)^(S>>v))&1)d+=e[j]}if(d<t)return}best=c}
walk(0,0);return [best,tot]}
function bound(n,edges,t,P,E){const q=Math.floor(t/2),C=E.map(x=>Math.min(x,q)),d=Array(n).fill(0);let M=0;
function rec(i,s){if(i===edges.length){M=Math.max(M,s);return}const [u,v]=edges[i];for(let b=0;b<=Math.min(C[i],t-d[u],t-d[v]);b++){d[u]+=b;d[v]+=b;rec(i+1,s+b);d[u]-=b;d[v]-=b}}rec(0,0);return n*t-M}
function dp(n,edges,t,P,E){let adj=Array.from({length:n},()=>[]);edges.forEach(([u,v],i)=>{adj[u].push([v,E[i]]);adj[v].push([u,E[i]])});function visit(v,u){let f=Array(t+1).fill(Infinity);for(let p=0;p<=Math.min(t,P[v]);p++)f[p]=p;
for(const [w,c] of adj[v])if(w!==u){let g=visit(w,v),h=Array(t+1).fill(Infinity),s=Array(t+2).fill(Infinity);for(let j=t;j>=0;j--)s[j]=Math.min(s[j+1],g[j]);
for(let r=0;r<=t;r++){if(r<=c)h[r]=Math.min(h[r],r+s[Math.max(r,t-r)]);let e=Math.max(r,t-r);if(e<=c)h[r]=Math.min(h[r],e+g[r]);}
let z=Array(t+1).fill(Infinity);for(let i=0;i<=t;i++)for(let j=0;j<=t;j++){let k=Math.min(t,i+j);z[k]=Math.min(z[k],f[i]+h[j])}f=z}return f}
return visit(0,-1)[t]}
let cases=0,checked=0,examples=[];
const trees=[[[0,1]],[[0,1],[1,2]],[[0,1],[1,2],[2,3]],[[0,1],[0,2],[0,3]],[[0,1],[0,2],[0,3],[0,4]],[[0,1],[0,2],[0,3],[3,4]]];
let seed=37;const rand=x=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%x);
for(let k=0;k<trees.length;k++){let ed=trees[k],n=ed.length+1;for(let t=1;t<=4;t++)for(let z=0;z<7;z++){let E=ed.map(()=>rand(4)),P=Array.from({length:n},()=>rand(5));let d=Array(n).fill(0);ed.forEach(([u,v],i)=>{d[u]+=Math.min(E[i],Math.floor(t/2));d[v]+=Math.min(E[i],Math.floor(t/2))});let [b,c]=brute(n,ed,t,P,E),a=dp(n,ed,t,P,E);if(a!==b)throw Error(JSON.stringify({n,t,P,E,a,b}));cases++;if(P.every((p,i)=>p+d[i]>=t)){let w=bound(n,ed,t,P,E);if(w!==b)throw Error(JSON.stringify({w,b}));checked++}}
}
for(let m=3;m<=8;m++){let ed=Array.from({length:m-1},(_,i)=>[0,i+1]),E=ed.map(()=>3),P=Array(m).fill(7);P[0]=4+3*(m-1);let rows=[];for(let t=1;t<=10;t++){let x=dp(m,ed,t,P,E),y=bound(m,ed,t,P,E);if(x!==y)throw Error("star");rows.push(x)}examples.push([m,rows])}console.log({cases,checked,examples});
```
