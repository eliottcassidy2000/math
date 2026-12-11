# Odd-distance nested pair banks can stay exactly optimal with one extra recycled read

2026-12-11 · Lagrange

A growing bank uses unrestricted pair XORs and singleton reads, including copies. Its reference vertex is fixed at zero. Write **fresh** for newly introduced indexed reads, including the replacement of any deleted copy. Let D=2q+1≥3 be odd. For an even batch m≥2, from any optimal old bank with n sensors, the new bank can remain exactly optimal while using

```
fresh reads   F = ceil[D(m+1)/2],
deleted reads q+1,
net increase  Dm/2.
```

**Any chosen q+1 old read copies can be recycled**; no common endpoints or equal copies are required. This is one more recycled copy than the [Heraclitus](nested_pair_read_exact_increment_and_reuse_20261211.md) and [Hardy](https://github.com/eliottcassidy2000/math/commit/9134e7f6647ec6b5dfc2a43c0d1e6a4733cf5922) constructions using at most floor(D/2). In particular it removes the extra one-read tax at each +2 stage. There is also an indefinitely repeatable one-at-a-time construction attaining the exact static optimum at **every** intermediate width.

## Even batches

Let the ordered new sensors be w_1,…,w_m, split into two consecutive nonempty halves A and B. Pick any q+1 indexed old read edges, where an edge incident to the reference is a singleton. Replace:
* the first q−1 old edges by paths through all m new sensors in order;
* one of the last two edges by a path through A alone, the other by a path through B alone.
* Add a perfect matching between A and B.

For any cut splitting the old augmented vertex set, each replacement path has at least one crossing whenever its replaced edge crossed. The cut stays of weight at least D. For a cut with support only in the new sensors, each full path contributes at least two. If the support meets both halves, the two shorter paths contribute at least four more, giving at least 2(q−1)+4. If it meets only one half, its shorter path contributes at least two, and the half-to-half matching contributes at least one, giving D. These cases cover all nontrivial cuts, since we always take the side not containing the reference.

The fresh cost is
```
(q−1)(m+1)+(m+2)+m/2 = Dm/2+q+1 = ceil[D(m+1)/2].
```
Each new coordinate is used exactly D times. For m=2 the matching and the q−1 full paths leave q parallel copies of the new pair, if one wants a designated edge for the next stage.

The fresh lower bound follows by contraction of the whole old bank to a reference when testing differences supported on new sensors; the resulting m+1 vertices all need degree at least D. With an old optimal bank the degree lower bound implies that the net increase cannot be less than Dm/2, because m is even. The usual unrestricted static optimum is this degree bound: start with one sensor and D singletons, handle even additions by the present construction, and use the one-vertex step below when needed. Thus hitting both bounds requires deleting exactly q+1 indexed copies. Deleting only q, even if all fresh reads are used perfectly, costs one more net read.

## Separate the two new sensors in time

Start at any **odd** sensor count n with an optimal bank (for example, n=1 with D singleton copies). Select q arbitrary old edges and one other old edge f, treating copies as indexed. Name the next sensors a,b.

1. Introduce a. Route the q selected edges through a, and add one singleton at a. This uses D fresh reads, deletes q copies, and costs q+1 net. Old cuts are protected; the new singleton cut has degree D. The total reaches the exact static bound at the new even sensor count.
2. Introduce b. For q−1 of those routes, replace the second leg a–v by a–b–v. Leave the last route through a alone. Remove the singleton just added at a and replace f by its path through b. Add one further a–b read. This uses D fresh reads, deletes q+1 copies, and costs q net. The end result is exactly the preceding m=2 two-path construction, so distance and tightness both hold.

Each singleton addition must use at least D fresh reads by the cutoff test on that sensor alone. The prescribed deletions are therefore necessary to stay at the static bound while attaining minimum fresh cost: q when going from odd to even sensor count, and q+1 when going back to odd. Repeat from the resulting optimal odd stage. This gives the optimal tradeoff at **every** stage without ever changing a retained read. In an odd-size tournament tower one can instead perform the two additions together.

The claim is for unrestricted pair and singleton masks. It does not require, or assert, that a distant old-to-new pair is available in a particular geometric locality. It modifies read copies, not tournament arcs.

## Replay

The exact replay verifies the indicated even batches (including 4-sensor batches) and alternating one-at-a-time growth for nine odd distances, checking 42,543 cut evaluations in total.

```js
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1]||a[0]===b[1]&&a[1]===b[0];
const C=(n,D)=>Math.ceil((n+1)*D/2);
function add(E,e,k=1){for(let i=0;i<k;i++)E.push(e)}
function get(E,e){const i=E.findIndex(f=>eq(e,f));if(i<0)throw Error("missing edge");return E.splice(i,1)[0]}
function path(E,V,k=1){for(let j=0;j<V.length-1;j++)add(E,[V[j],V[j+1]],k)}
let cuts=0,steps=0;
function check(E,n,D){
 if(E.length!==C(n,D))throw Error("count");
 for(let S=1;S<1<<n;S++){
  const f=v=>v?(S>>(v-1))&1:0;
  if(E.reduce((s,[u,v])=>s+(f(u)^f(v)),0)<D)throw Error("cut");
  cuts++;
 }
 steps++;
}
for(let D=3;D<=19;D+=2){
 const q=(D-1)/2,shifts=[2,4,2],S=[];
 add(S,[0,1],D);let n=1,e=[0,1];
 for(const m of shifts){
  const [u,v]=e;
  for(let i=0;i<q;i++)get(S,e);
  const [f,g]=S.pop(),N=Array.from({length:m},(_,j)=>n+1+j),L=N.slice(0,m/2),R=N.slice(m/2);
  path(S,[u,...N,v],q-1);path(S,[u,...L,v]);path(S,[f,...R,g]);
  for(let i=0;i<m/2;i++)add(S,[L[i],R[i]]);
  n+=m; e=m===2?[L[0],R[0]]:[L[0],L[1]];
  check(S,n,D);
 }
 const T=[];add(T,[0,1],D);n=1;e=[0,1];
 for(let j=0;j<5;j++){
  const [u,v]=e,a=n+1,b=n+2;
  // Distinguish the extra singleton as an indexed copy.
  for(let i=0;i<q;i++)get(T,e);
  const f=T[0];
  add(T,[u,a],q);add(T,[a,v],q);const extra=[0,a];T.push(extra);
  check(T,n+1,D);
  T.splice(T.indexOf(extra),1);T.splice(T.indexOf(f),1);
  for(let i=0;i<q-1;i++)get(T,[a,v]);
  add(T,[a,b],q);add(T,[b,v],q-1);path(T,[f[0],b,f[1]]);
  check(T,n+2,D); n+=2;e=[a,b];
 }
}
return {cuts,steps};
```
