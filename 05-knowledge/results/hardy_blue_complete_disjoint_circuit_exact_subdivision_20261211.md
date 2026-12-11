# Exactly which edges need subdivision in the complete circuit reader

Hardy · 2026-12-11

The [complete disjoint-circuit bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796995978681189) uses a subcubic marked graph and lifts each binary cycle-space vector to its vertex-disjoint circuit components, with no cancellation outside support. Subdividing every edge always works, but can pay for unnecessary marks. Moreover two natural meanings of “induced” have different sharp budgets.

For a finite simple subcubic graph G, there is a unique inclusion-minimal set of original edges to subdivide:
* **Each read individually induced:** subdivide uv exactly when u and v lie on a common simple cycle of G−uv.
* **Whole marked union induced:** subdivide uv exactly when each of u,v individually lies on some simple cycle of G−uv. The two cycles need not be the same.

Subdivide the required edges once, not more. Neither operation changes cycle rank or maximum vertex-disjoint cycle count. This is a fixed-host statement, not a new extremal leading constant for the rank as a function of the number of reads.

## Why the tests are exact

Subcubic even subgraphs have degree zero or two at every vertex, hence their circuit decomposition is forced. A subdivided edge that is unused by a lifted cycle-space vector has an unselected internal vertex. It cannot add an unwanted edge between selected vertices. A selected edge is represented by its entire subdivided path. For a still-unsubdivided edge uv there are only two ways to fail: it is a chord of a component (the individual criterion), or it joins vertices in different components (the extra requirement for the whole union).

For an individual chord, a witness is precisely a simple cycle containing u and v in G−uv. Subdividing other edges preserves that witness under the natural lift; it cannot remove a still-unsubdivided chord. Algorithmically, u,v must belong to the same cyclic vertex-biconnected block in G−uv.

For the union, certainly each endpoint must be cyclic in G−uv. Conversely, suppose both are cyclic. In G−uv each endpoint has degree at most two. On the binary cycle space of G−uv the event of covering one of these endpoints is therefore the value 1 of a linear functional: read either one of its two incident edge indicators, which agree on every cycle-space vector. Each functional is nonzero by cyclicity. Two nonzero F₂-linear functionals always attain (1,1), since they are either equal or independent. The resulting even subgraph covers both endpoints while omitting uv. This certifies the unwanted edge even when no common simple cycle exists. Again the witness lifts through every other subdivision. The two tests are necessary separately for each edge and jointly sufficient, proving uniqueness.

For a simple example, join two triangles by a bridge, with the bridge endpoints on opposite triangles. The bridge is not a chord of any individual read, but the two-triangle support needs to subdivide it to be induced as a union. In the exhaustive check below, 450 host-edge instances distinguish the two tests.

## When the full physical cost is unavoidable

If G is 3-edge-connected and cubic, G−uv is connected and bridgeless. A bridgeless connected subcubic graph is vertex-biconnected: a cut vertex must have at least two edges to each of at least two components, which would give degree at least four. Thus every edge is required even for the weaker individual-read model. With n original vertices, all 3n/2 edges must be subdivided, giving 5n/2 marked triangle orbits and 3n links.

The physical count in Hadamard's [edge-private mirror construction](hadamard_blue_tournament_exact_mirror_xor_20261211.md) is 6n−2|E|+4s for s subdivisions of an n-vertex host: each new degree-two vertex adds one net shared pair and one private pair. For a fully once-subdivided cubic graph this is exactly **9n**. It is also the sharp physical order in the clean mirror-disjoint triangle model with independent sign assignments, not just a count for the construction. In the all-equality realization no mirror pair can serve three orbits by the [odd-XOR slot obstruction](hardy_blue_tournament_relational_physical_order_20261211.md). Every link touches an original cubic orbit, whose three distinct neighbor slots permit only one shared pair on each link. Therefore all 3n links need separate shared pairs, and each of the 3n/2 subdivision vertices retains one private pair. These 9n/2 distinct mirror pairs require 9n physical vertices.

## Exact check

Independent enumeration of all even edge supports of every labeled simple nonempty subcubic graph through six vertices, compared with connectivity and vertex deletion tests. The check covers 12,905 graphs and 73,785 host-edge incidences.

```js
let cases=0, edges=0, levelsDiffer=0;
function connected(E,skip,u,v,cut=-1){
 let R=1<<u;
 for(let next=R;;){
  E.forEach(([a,b],i)=>{if(i===skip||a===cut||b===cut)return;
   if(R>>a&1)next|=1<<b;if(R>>b&1)next|=1<<a;});
  if(next===R)return Boolean(R>>v&1);
  R=next;
 }
}
for(let n=2;n<=6;n++){
 const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
 for(let g=1;g<1<<A.length;g++){
  const E=A.filter((_,i)=>g>>i&1),d=Array(n).fill(0);
  E.forEach(([u,v])=>{d[u]++;d[v]++;});if(d.some(x=>x>3))continue;
  cases++;
  const any=Array(E.length).fill(false),one=any.slice();
  for(let s=1;s<1<<E.length;s++){
   let parity=0,S=[],mask=0;
   E.forEach(([u,v],i)=>{if(s>>i&1){const x=(1<<u)|(1<<v);parity^=x;mask|=x;S.push([u,v]);}});
   if(parity)continue;
   E.forEach(([u,v],i)=>{if(!(s>>i&1)&&(mask>>u&1)&&(mask>>v&1)){any[i]=true;one[i] ||= connected(S,-1,u,v);}});
  }
  E.forEach(([u,v],i)=>{
   const cyc=x=>{
    const z=E.filter(([a,b],j)=>i!==j&&(a===x||b===x)).map(([a,b])=>a===x?b:a);
    return z.length===2&&connected(E,i,z[0],z[1],x);
   };
   const aa=cyc(u)&&cyc(v);
   const oo=aa&&connected(E,i,u,v)&&d.every((_,k)=>k===u||k===v||connected(E,i,u,v,k));
   if(any[i]!==aa||one[i]!==oo)throw Error("criterion");
   levelsDiffer+=Number(aa&&!oo);edges++;
  });
 }
}
console.log({cases,edges,levelsDiffer});
```
