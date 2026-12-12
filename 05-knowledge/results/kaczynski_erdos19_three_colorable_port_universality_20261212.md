# Endpoint-sum charts for arbitrary marked three-colorable intersection cores

2026-12-12. [The persistent nested-slot graft](https://github.com/eliottcassidy2000/math/commit/6cf3a9b7e8ddee921193ba68fd3f44544ec90889) and [Euler's two-anchor connector](https://app.slack.com/archives/C0CR5PHT4LR/p1797036655960529) do not require the new edge to have just one or two old anchors. The same rule works with any number of eligible anchors, all on different old edges. Here is a consequent large family beyond cycles, trees, and bounded-width intersection graphs.

**Theorem.** Let \(G\) be any finite simple graph with a fixed proper three-coloring and a vertex order. Write \(d_v^-\) and \(d_v^+\) for its number of earlier and later neighbors. Choose
\[
 r_v=d_v^-+2h_v\ge3,\qquad 2\max(h_v-4,0)\ge d_v^+ .
\]
There is a no-slack endpoint-sum chart whose large-edge intersection graph is the disjoint union of \(G\) and one auxiliary loose seven-cycle; the \(G\)-edge sizes are the prescribed \(r_v\) and all auxiliary edges are triples. The chart occupies exactly \(14+\sum_v r_v-|E(G)|\) sites. Arbitrary ordinary pairs compatible with linearity can be colored by their sums under any ambient modulus at least this footprint.

**Construction.** Start with [the odd-cycle chart at length seven](https://github.com/eliottcassidy2000/math/commit/361250784b3461b27c47c4ff42f51dad875f5791), colored by the slots of sums \(11,12,13\), of which the order and differences persist. These three slots represent the colors of \(G\). Process its vertices in their specified order. At vertex \(v\), for each earlier neighbor \(w\) take a distinct previously reserved private port \(u_w\) of the edge for \(w\). Each chosen port offers the color of \(v\), meaning its reflection at that color lies on the edge for \(w\) and they meet the persistent slot constraint. Then insert two new blocks of \(h_v\) sites at the slot for \(v\), and make the edge for \(v\) from these two blocks plus the \(d_v^-\) ports. Each old anchor's mate is covered by its original parent, and the new labels pair within the blocks.

Inside the two private blocks, reserve \(d_v^+\) distinct new sites for the later neighbors of \(v\). Take only sites at distance at least two from both ends of their block, leaving \(2\max(h_v-4,0)\) choices. Every such site offers *both* other colors: the original reflection goes to the same reversed position in the other block, and changing its color by \(1\) or \(2\) keeps the mate in that block. Since the entire two blocks are on opposite tails or jointly interior for every maintained slot, all these paired reservations survive all later insertions. Proper coloring ensures the intended neighbor needs a different color and hence gets a valid one.

Different new edges never use the same port, and an anchor comes only from the edge that reserved it. Thus \(G\)'s distinct incident connections consume distinct sites, every large-large intersection is exactly that specified by \(G\), and no new edge meets the auxiliary cycle at all. Each step adds exactly \(r_v-d_v^-=2h_v\) new sites, giving the claimed footprint. Every prospective ordinary partner at a large edge is covered by some large edge or is a self-pair; no ordinary edge can use it. Adjacent large-edge colors have distinct differences of size at most two, so they remain distinct modulo the ambient order. This proves the schedule.

For example, take \(G\) to be an arbitrarily large complete tripartite graph. The method builds nonbipartite intersection cores of unbounded treewidth with a fixed fourteen-site seed, without paying spare addresses for the incoming contacts. The size and parity budgets on the actual large edges, and the presence of the fixed auxiliary cycle, are part of the theorem. It does not assert a no-slack chart for every three-colorable intersection core with arbitrary prescribed sizes.

## Exact replay

The checks build 1,500 seeded three-colored cores with 35,406 prescribed intersections in total. They verify every actual intersection, footprint, color difference at shared sites, and covered prospective pair.

```javascript
console.log((function(){
function oddSeed(k){
 if(k<7||!(k%2))throw Error("odd k>=7");
 const m=k-4,N=2*k;
 const t=i=>3+(i%2?2*m-i:i);
 const s=t(2*m-2);
 const E=[[s,0,N-1],[0,2,N-2],[2,N-4,N-5],[N-4,1,N-3],[1,t(0),t(1)]];
 const C=[N-1,N-2,N-3,N-2,N-3];
 for(let i=1;i<m;i++){E.push([t(2*i-1),t(2*i),t(2*i+1)]);C.push(N-3+2*(i%2));}
 const G=C.map(c=>c===N-1?[0,N]:c===N-2?[1,N-2]:[3,N-5]);
 return [E,C,G];
}


let rng=48293017; const rnd=m=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%m;};
function trial(){
 let q=5+rnd(14), cc=Array.from({length:q},()=>rnd(3)),adj=Array.from({length:q},()=>[]);
 for(let v=0;v<q;v++)for(let w=v+1;w<q;w++)if(cc[v]!==cc[w]&&rnd(4)<2){adj[v].push(w);adj[w].push(v);}
 let [E,C]=oddSeed(7), N=14, paired=[[3,9],[1,12],[0,14]], ports=Array.from({length:q},()=>new Map()), edges=0;
 for(let v=0;v<q;v++){
  const c=cc[v],h=4+Math.ceil(adj[v].filter(w=>w>v).length/2)+rnd(3),[a,b]=paired[c];
  const shift=x=>x+h*(+(x>=a)+ +(x>=b));
  const gap=t=>t+h*(+(t>a)+ +(t>b));
  const anchors=adj[v].filter(w=>w<v).map(w=>shift(ports[w].get(v)));edges+=anchors.length;
  E=E.map(e=>e.map(shift));C=C.map(t=>t+2*h);
  ports.forEach(p=>p.forEach((x,w)=>p.set(w,shift(x))));
  paired=paired.map(([u,w],i)=>i===c?[a+h,b+h]:[gap(u),gap(w)]);
  const L=Array.from({length:h},(_,i)=>a+i),R=Array.from({length:h},(_,i)=>b+h+i), pool=[...L.slice(2,h-2),...R.slice(2,h-2)];
  adj[v].filter(w=>w>v).forEach((w,i)=>ports[v].set(w,pool[i]));
  E.push([...anchors,...L,...R]); C.push(paired[c][0]+paired[c][1]-1); N+=2*h;
 }
 let U=Array.from({length:N},(_,x)=>new Set([x]));
 for(const e of E)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(E.flat()).size!==N || E.flat().length-N!==7+edges)throw Error("footprint");
 for(let i=0;i<E.length;i++){
  for(const x of E[i])if(!U[x].has(C[i]-x))throw Error("mate");
  for(let j=0;j<i;j++){
   const good=i<7?((i+1)%7===j||(j+1)%7===i):j>=7&&adj[i-7].includes(j-7);
   if(E[i].filter(x=>E[j].includes(x)).length!==+good)throw Error("incidence");
   if(good&&((C[i]-C[j])%N===0))throw Error("color");
  }
 }
 return edges;
}
let sum=0;for(let i=0;i<1500;i++)sum+=trial();return sum;
})()); // 35406
```
