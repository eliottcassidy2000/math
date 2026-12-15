# Nine visible holes do not form a nine-state blocker process

Start with the certified 1,160-state component of ceiling-149 residue assignments for the span-498 mod-7 packet. The [exact metric replay](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md) keeps the same assignments whether each round may alter one residue or up to two. Here the observer sees only the single uncovered site, but can test which future observations a legal successor can have.

Two results:

* The quotient on the nine hole labels is not path-exact. In half-offsets, both 79→58 and 58→220 are legal quotient edges, even for single rewrites, but there is no actual two-round walk 79→58→220 even when paired rewrites are allowed. The physical offsets are 158→116→440. The middle assignment witnessing the first edge cannot witness the second. There are 34 such spurious ordered triples with singles and 28 with batches.
* The coarsest hole-preserving **bisimulation** has 1,160 classes in either graph. With one-step successor sets and no multiplicities, counting partitions beginning with the nine labels: singles refine as 9→94→600→882→961→1001→1058→1145→1160; allowing pairs, without distinguishing the exact batch size, gives 9→42→224→957→1160. With successor multiplicities counted, the batched sequence is instead 9→451→994→1160. Batching makes the first existence-only view coarser while making the final separation faster.

Bisimulation means preserving the current hole and, for every successor, the existence of a successor in the same class in the other state. This is stronger than preserving all unbranched hole strings. The counts do not give a passive observer four-round identification from an arbitrary actual walk.

## Exact replay on the published component

Insert the following block inside the pinned metric replay after its BFS has built q, graph and hh (before its own metric calculation). The replay adjacency has 5,122 directed single arcs and 26,878 directed pair arcs. It uses half-offsets.

```js
{
 const index = new Map(q.map((s,i)=>[s,i]));
 const H = q.map(s=>hh.get(s)??40);
 const holes = [...new Set(H)].sort((a,b)=>a-b);
 const check=(cap,count)=>{
   const adj=q.map(s=>graph.get(s).filter(([,w])=>w<=cap).map(([t])=>index.get(t)));
   const old=[...new Set(H)].length;
   let colors=H.slice(),width=old,seq=[old];
   while(true){
     const classes=new Map();
     const next=adj.map((A,i)=>{
       let marks=A.map(v=>colors[v]); if(!count)marks=[...new Set(marks)];
       marks.sort((a,b)=>a-b);
       const label=colors[i]+":"+marks.join(",");
       if(!classes.has(label))classes.set(label,classes.size);
       return classes.get(label);
     });
     if(classes.size===width)break;
     width=classes.size; seq.push(width);colors=next;
   }
   const edges=new Set(),real=new Set();
   for(let i=0;i<adj.length;i++)for(const m of adj[i]){
     edges.add([H[i],H[m]].join(":"));
     for(const v of adj[m])real.add([H[i],H[m],H[v]].join(":"));
   }
   const fake=[];
   for(const a of holes)for(const b of holes)for(const c of holes)
    if(edges.has([a,b].join(":"))&&edges.has([b,c].join(":"))&&!real.has([a,b,c].join(":")))
       fake.push([a,b,c].join(":"));
   if(!fake.includes("79:58:220"))throw Error("lost witness");
   return [seq,fake.length];
 };
 if(String(check(1,false))!=="9,94,600,882,961,1001,1058,1145,1160,34" ||
    String(check(2,false))!=="9,42,224,957,1160,28" ||
    String(check(2,true))!=="9,451,994,1160,28")throw Error("refinement");
}
```

At each round, retaining the prior class prevents any merge. Any hole-preserving bisimulation must refine every round by induction. Once the partition stops changing it has exactly the successor-matching property, so this procedure computes the coarsest such partition. The spurious triples are a different observer test, directly checking true paths against concatenations of quotient edges.

This is a modular cover model and an example of why a projection can preserve pair reachability while losing composition across a shared middle state. Compare the [rooted tournament comparison code](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae), where it is likewise necessary to specify the marked state rather than identifying states by a scalar report. No consecutive-prime or Gilbreath proof follows.
