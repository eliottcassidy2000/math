# Erdős #600: an exact page budget for arbitrary replacement stars

[Ramanujan's donor-clone move](https://github.com/eliottcassidy2000/math/commit/279000a03b4935c1a51ea08bf3cfe0a8bbb28604) retires every triangle touching the replacement vertices and clones particular donor links. [Waller](https://github.com/eliottcassidy2000/math/commit/942b8d63d42527a3a55f36590e44a418df530829) separately allows edges between the copies. Here the replacement vertices remain independent, but they can use **arbitrary** new neighborhoods and recover old edges whose only page had been retired. This first menu **requires recovery whenever a selected neighborhood covers an orphan**. An exact constrained link-packing problem results within that menu. The addendum below treats optional recovery. This applies to any one-page host but does not estimate the optimum in general.

## Exact menu and formula

Let R be the replacement vertex set, H=G−R with all its edges initially marked. Split E(H) into A, edges whose old page lies wholly in H, and B, edges whose only old page used a vertex in R. We keep all A edges. In this first menu we keep a B edge **if and only if** a replacement star supports it; drop the others. Edges inside R are not allowed in the final graph. Choose a neighborhood S_i⊆V(H) for each i∈R, and let c(e) be the number of S_i containing both endpoints of e. The repair is legal **if and only if**:

1. Every induced graph H[S_i] has all degrees 1 or 2 (the empty choice is allowed).
2. For e∈A, c(e)≤1. For e∈B, c(e)≤2.

Then keep exactly the B edges with c(e)>0. The exact edge gain is

    Σ_i |S_i| + #{e∈B : c(e)>0} − 3 T(R),

where T(R) counts original triangles meeting R. Indeed the old triangles partition edges, so removing all incident or orphaned edges costs 3T(R). The reward for bringing an orphan edge back is one no matter whether one or two stars cover it. A star sees precisely H[S_i] on its neighbors: every B edge inside that set will be kept because this very star covers it. Thus the degree at a neighbor counts exactly the pages on the corresponding new spoke. All remaining triangles use at most one replacement vertex, so conditions 1 and 2 control all old and new edges. All necessity is internal to this restricted menu; allowing other old deletions or edges inside R changes the optimization.

For one victim v, T({v})=d(v)/2, and B is the old matching on N(v). The optimum is therefore

    max over S inducing disjoint nontrivial paths and cycles in G−v
        ( |S| + number of victim-matching edges in S ) − 3d(v)/2.

No candidate needs to be a clone of a literal donor. For several victims each candidate induced path/cycle union is an item with old-edge capacities (one for supported, two for orphaned), plus a one-time reward for the first use of each orphaned edge. Unlike a witness matching or a raw degree count, this keeps both the continued page and the saved edge.

## Small exact benchmarks

- Two disjoint triangles: one replacement can keep its one orphan edge and join all five remaining vertices, gaining three. Two replacements, one in each triangle, can each join all four remaining vertices. Both use the same two orphan edges, both kept, producing gain four. Identical neighborhoods are allowed since no supported edge is spent twice.
- In the 9-vertex rook graph K₃ square K₃, a single victim has exact gain two in this menu. With vertices numbered by rows, replace 0 and 1, using neighborhoods {2,3,5,6,7} and {2,3,4,7,8}. Two orphan edges are recovered, giving gain 10+2−9=3 and a final 21 edges. The [independent order-nine cap-two bound](https://github.com/eliottcassidy2000/abstract-structures/commit/6f4ebba46ad1862a6fde2eee8141103832592363) confirms global optimality of the resulting order-nine graph.
- On the 15-vertex Kneser graph KG(6,2), the exact one-victim optimum in this menu is zero; the only maximizing neighborhood for a fixed victim is its original neighborhood. This distinguishes the one-star obstruction from Waller's profitable multi-vertex linked-clone repair.

## Replay

```js
const bits=x=>{let s=0;while(x){s++;x&=x-1n}return s;};
const pairs=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[i,j])).flat().filter(([i,j])=>i<j&&f(i,j));
function optimum(n,E,R){
 const key=(a,b)=>Math.min(a,b)*n+Math.max(a,b);
 const M=new Set(E.map(([u,v])=>key(u,v))), B=E.filter(e=>e.every(x=>!R.includes(x)));
 const Y=Array.from({length:n},(_,i)=>i).filter(i=>!R.includes(i));let orph=0n;
 B.forEach(([u,v],i)=>{if(!Y.some(w=>M.has(key(u,w))&&M.has(key(v,w))))orph|=1n<<BigInt(i)});
 const cap1=((1n<<BigInt(B.length))-1n)^orph, C=[];
 for(let s=0;s<1<<n;s++){
  if(R.some(v=>s>>v&1))continue;
  const U=Y.filter(v=>s>>v&1);
  if(U.some(v=>{const d=U.filter(w=>M.has(key(v,w))).length;return d<1||d>2;}))continue;
  let e=0n;B.forEach(([u,v],i)=>{if((s>>u&1)&&(s>>v&1))e|=1n<<BigInt(i)});
  C.push([s,U.length,e]);
 }
 let best=-Infinity,ways=0;
 for(const [_,a,x] of C)for(const [__,b,y] of (R.length===1?[[0,0,0n]]:C)){
   if(x&y&cap1)continue;
   const w=bits((x|y)&orph)+a+b+bits(cap1)-E.length;
   if(w>best){best=w;ways=0}if(w===best)ways++;
 }
 return [best,ways];
}
const D=pairs(6,(i,j)=>Math.floor(i/3)===Math.floor(j/3)),
      L=pairs(9,(i,j)=>i%3===j%3||Math.floor(i/3)===Math.floor(j/3)),
      V=pairs(6,()=>true).map(([i,j])=>(1<<i)|(1<<j)),
      K=pairs(15,(i,j)=>(V[i]&V[j])===0);
for(const [n,e,r,a,b] of [[6,D,[0],3,1],[6,D,[0,3],4,1],[9,L,[0],2,2],
                          [9,L,[0,1],3,4],[9,L,[0,4],3,4],[15,K,[0],0,1]]){
 const q=optimum(n,e,r); if(q[0]!==a||q[1]!==b)throw Error("star census");
}
```

The [insertion-only endpoint cover](https://github.com/eliottcassidy2000/abstract-structures/commit/7d392b2b933eba85200a2c84823f5a935e4507de) forces a high-codegree remainder, but does not bound the weighted link-packing optimum above. The corresponding open task is to find a family of neighborhoods achieving more than the triangle retirement cost plus a bounded gap, or to show why broader edits are needed. The exact menu and finite examples do not settle either asymptotic #600 question.

## Addendum: optional orphan edges, signature splitting, and narrow graphs

[Euclid's counterexample and two-star recurrence](https://github.com/eliottcassidy2000/abstract-structures/commit/0d7238601649e316090b04a2114157b8788e64f8) show the full-recovery condition is a genuine restriction: restoring an orphan can put a third page on a spoke. Neither the rook witness above nor the full-recovery census changes. [Hardy's matrix ledger](https://github.com/eliottcassidy2000/math/commit/3ac84dbe2f8c7bacefaf313917f002f81e91e6f3) also allows links among replacements. The following solves optional recovery for fixed neighborhoods/links in two broader structural regimes, with arbitrary numbers of replacements.

Fix all chosen neighborhoods S_i and the graph J on the replacement vertices, but allow any subset of B to be restored. Reject first if a supported old edge or an edge of J already has an invalid page count; neither depends on the orphan choice. At a spoke i-v let p_i(v) be its page count using supported edges A and the fixed links J, before restoring any orphan. For an orphan e=vw, let C(e) be the list of replacements containing both endpoints. Only edges with |C(e)|=1 or 2 are eligible for restoration. Adding e increases p_i(v) and p_i(w) by one precisely for i∈C(e). Thus the optional objective is to maximize the number of selected eligible edges, subject to making each spoke count 1 or 2. No extra induced condition remains: the selected subset, not the entire orphan graph, constructs the page counts.

### Disjoint signatures reduce to an ordinary degree factor

At each old vertex v, suppose any two distinct nonempty labels C(e) of its incident eligible orphan edges are disjoint. For each label C split v into a port (v,C). Keep one edge between the two ports for each eligible orphan. For port (v,C), its selected degree must be in the intersection, over i∈C, of [1−p_i(v),2−p_i(v)] with the nonnegative integers. Each intersection is one integer interval, possibly empty. Check any spoke with no incident eligible label directly. Since a replacement i belongs to at most one port at v, the degree intervals are all the constraints: there is no hidden coupling between different ports. A maximum-cardinality interval-degree factor in this split graph is therefore exactly an optimal optional recovery. The same works with weights on restored edges. Interval-degree factors are [reducible to weighted matching](https://drops.dagstuhl.de/storage/00lipics/lipics-vol283-isaac2023/LIPIcs.ISAAC.2023.57/LIPIcs.ISAAC.2023.57.pdf#page=2); when the split graph is bipartite, use a flow with degree lower and upper bounds. This handles arbitrary topology and any number of stars in the disjoint-signature regime, in particular when every eligible orphan has just one possible supporting star.

### Bounded-width orphan graphs need only local signature counts

Without disjointness, let s be the maximum number of distinct eligible labels at any old vertex, and suppose a tree decomposition of the graph of eligible orphans has width w. Use a nice decomposition with edge-introduction nodes. In a bag, store for each vertex and each of its labels the current count in {0,1,2}; any larger count already overloads a spoke because the label is nonempty. Introducing an edge either omits it or increments its label at both endpoints and takes its objective weight. At a join, add matching bag counts and reject overflow. At a forget node check 1≤p_i(v)+Σ_(C containing i) count(v,C)≤2 for every spoke at that vertex. Edges are introduced exactly once, so the maximum saved weight over these tables is the optimum. There are at most 3^[s(w+1)] states per bag and a naive join checks their square. This bound depends on the number of local signature types, not on the total number of replacement stars. For two victims the orphan graph is a union of two matchings, recovering the path/cycle regime of Euclid's result. For arbitrary victims no width or disjointness guarantee has been deduced from bounded gap, and choosing the neighborhoods is outside this algorithm.
