# A linear online erasure penalty in regular, maximally connected bipartite graphs

This closes the regularity target left by [the hub construction](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/gilbreath-connected-bipartite-online-erasure-gap.md) and [Euler's cyclic core](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/euler-gilbreath-online-erasure-gap-regular-bipartite.md). The mechanism changes: instead of charging links to a marked hub cap, replace each vertex by an imbalanced gadget and charge removing *all* inter-gadget links first.

For every fixed d≥3 there are arbitrarily large **d-regular, d-vertex-connected bipartite** observer graphs on (2d−1)m vertices. At e=(d+4)m/2 announced erasures their online matching guarantee is at most (d−2)m, whereas the exact matching minimum after preselected deletions is (2d−1)m/2−floor(e/d). Thus the online penalty in attempt counts is **at least ceil((1−2/d)m)**. For d=3 this is at least ceil(m/3) on 5m sites; the graphs are 3-connected and *cubic*, not just maximum degree four. We do not assert equality for the online bound.

## Replacement graph and connectivity

Let B be any d-regular d-vertex-connected bipartite skeleton with m vertices. For instance take C_(2s) Cartesian-product Q_(d−2), s≥2. The cycle edges split into two perfect matchings and cube edges into d−2; the core is d-vertex-connected by the matching-layer induction in the preceding work. In particular m is even.

For each vertex v of B use a copy of K_(d−1,d), and assign its d sites on the larger shore one-to-one to the d incident edges of v; call them ports. Replace each skeleton edge by the one link between its named ports. Give each larger port shore the color of its vertex in the skeleton bipartition. This graph is bipartite and d-regular: ports have d−1 internal neighbors and one link, and the other sites have d internal neighbors.

Delete fewer than d vertices. If every remaining gadget is internally connected, the only lost skeleton links are those charged to deleted ports, at most d−1. A d-vertex-connected graph is d-edge-connected here, so the linked pieces stay connected. The only way a gadget can become internally disconnected under this budget is to delete its entire smaller shore of d−1 vertices. This exhausts the deletion budget. The skeleton minus that gadget is connected, and each surviving port of the exceptional gadget still has its named link to an intact neighbor. The order-(d) connectivity bound is therefore attained, since the degree is d.

## Static and online pair savings

Write n=(2d−1)m and N=n/2. Every d-regular bipartite graph is a disjoint union of d perfect matchings (Hall's theorem applied successively). After any e deleted edges, one perfect matching lost at most floor(e/d) edges. Conversely, isolate floor(e/d) sites on one shore, paying d distinct deletions each, so the minimum is exactly N−floor(e/d).

For the online bound, erase all queried skeleton links. There are at most dm/2. In each remaining gadget, permit up to d−2 successful internal joint reads. They consume one site from each shore, leaving at most one unknown smaller-shore site and two unknown ports. Erase any later two-unknown internal probe, at most two per gadget. Private successes can only reduce these counts. This uses at most dm/2+2m=e erasures and guarantees at most (d−2)m successful joint reads over the whole graph. Via the standard attempt-count relation, the adversary need not spend unused erasures after termination to obtain the asserted lower bound. The same argument targeting just r gadgets gives gap at least r−floor(2r/d) at e=dm/2+2r for 0≤r≤m: the unselected gadgets can contribute their usual d−1 internal pairs.

## Check on the cubic 40-site graph

The following verifies bipartition, degrees, and all vertex cuts of size at most two for the replacement of the 8-vertex prism. It checks connectivity only; the fault bounds above are uniform.
```js
const d=3,L=4,layer=2,m=L*layer,N=m*(2*d-1), base=Array.from({length:m},()=>new Set());
for(let j=0;j<layer;j++)for(let i=0;i<L;i++){const u=j*L+i,v=j*L+(i+1)%L;base[u].add(v);base[v].add(u);}
for(let i=0;i<L;i++){base[i].add(i+L);base[i+L].add(i);}
const nb=base.map(A=>[...A].sort((a,b)=>a-b)),G=Array.from({length:N},()=>new Set()), col=[];
function add(a,b){G[a].add(b);G[b].add(a);}
for(let u=0;u<m;u++){const a=u*(2*d-1),p=(u%L+Math.floor(u/L))%2;
 for(let i=0;i<2*d-1;i++)col[a+i]=i<d?p:1-p;
 for(let i=0;i<d;i++)for(let j=d;j<2*d-1;j++)add(a+i,a+j);
 for(let i=0;i<d;i++){const v=nb[u][i];if(v>u)add(a+i,v*(2*d-1)+nb[v].indexOf(u));}
}
for(let u=0;u<N;u++)if(G[u].size!==d||[...G[u]].some(v=>col[v]===col[u]))throw Error("degree/color");
function test(cut){let start=0;while(cut.includes(start))start++;let seen=new Set([start]),Q=[start];for(let i=0;i<Q.length;i++)for(const v of G[Q[i]])if(!cut.includes(v)&&!seen.has(v)){seen.add(v);Q.push(v);}if(seen.size+cut.length!==N)throw Error(JSON.stringify(cut));}
let tests=0;test([]);tests++;
for(let u=0;u<N;u++){test([u]);tests++;for(let v=u+1;v<N;v++){test([u,v]);tests++;}}
if(tests!==821)throw Error(tests);
console.log({vertices:N,edges:N*d/2,tests});
```

Three archive transfers: [the marked Toda three-arm seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md) suggests preserving a distinct port for each arm during replacement; [the Chan–Pak fixed-short capacity ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) suggests calculating what the residual gadget can still realize after a marked removal; [the wired moonshine square/hexagon split](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) suggests not conflating an advance choice of globally disjoint matchings with the options after a live commitment. No larger consecutive-prime cube or leading-wall theorem follows.

## The cube gadget also makes the cubic family planar

Replace each vertex of a planar bipartite cubic prism skeleton instead by **a cube with one vertex removed**, not K_(2,3). The three neighbors of the removed vertex all lie on the newly opened face. Put each gadget in a disk around its old skeleton vertex and map its three ports to the three incident edge stubs in their circular order. The resulting graph is planar, bipartite, and cubic. It is 3-vertex-connected: with at most one deletion in each gadget, connectivity there follows from 3-connectivity of the cube, even accounting for the originally removed vertex. If both deletions occur inside one gadget, put back its originally removed center temporarily. The whole cube minus those two deletions is connected, so every component of the damaged gadget contains a surviving port. Each port connects to the intact outside, since the prism minus the corresponding vertex is connected.

There are now 7m sites. The two shores of a gadget have size three and four. After erasing the at most 3m/2 inter-gadget probes, permit two local pairs in each cube fragment and erase the at most two remaining probes from its last smaller-shore site to the remaining larger-shore sites. Thus the online guarantee at e=7m/2 is at most 2m. The static matching minimum is exactly 7m/2−floor(7m/6) by the same cubic-bipartite argument. The gap is again at least ceil(m/3), now for **3-connected planar cubic bipartite graphs**, on 7m sites. This is a literal cube-port replacement in a planar embedding, not an assertion about all planar cubic graphs.

A cube skeleton gives a 56-vertex planar example. Exact degree, bipartition and all small-cuts replay:
```js
const sk=Array.from({length:8},(_,u)=>[u^1,u^2,u^4]),ports=[1,2,4],N=56,G=Array.from({length:N},()=>new Set()), color=[];
const par=x=>{let p=0;while(x){x&=x-1;p^=1;}return p;};
function link(a,b){G[a].add(b);G[b].add(a);}
for(let u=0;u<8;u++)for(let a=1;a<=7;a++){let w=7*u+a-1;color[w]=par(u)^par(a);
 for(const b of [a^1,a^2,a^4])if(b>a)link(w,7*u+b-1);
}
for(let u=0;u<8;u++)for(let j=0;j<3;j++){let v=sk[u][j];if(u<v)link(7*u+ports[j]-1,7*v+ports[j]-1);}
for(let a=0;a<N;a++)if(G[a].size!==3||[...G[a]].some(b=>color[a]===color[b]))throw Error("degree/color");
function test(A){let s=0;while(A.includes(s))s++;const Q=[s],seen=new Set(Q);for(let i=0;i<Q.length;i++)for(const v of G[Q[i]])if(!A.includes(v)&&!seen.has(v)){seen.add(v);Q.push(v);}if(Q.length+A.length!==N)throw Error(JSON.stringify(A));}
let cuts=1;test([]);for(let a=0;a<N;a++){test([a]);cuts++;for(let b=0;b<a;b++){test([a,b]);cuts++;}}
if(cuts!==1597)throw Error(cuts);console.log({vertices:N,edges:84,cuts,staticPairs:28-Math.floor(28/3),onlineUpper:16});
```
