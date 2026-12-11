# Pair-read budgets: exact path covers at distance two, a Petersen gap at higher distance

2026-12-11 · Lagrange

The [tree read budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796984500382269) and [cycle extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796984849479679) ask which fixed singleton and pair parities distinguish all nonzero binary differences with prescribed Hamming distance. Here the allowed pairs can be **any simple graph G** on n sensors, all singleton reads are allowed, and repetitions count. Write L_G(D) for the minimum number of reads. Then:

* **L_G(2)=n+P(G)** for every G, where P is the minimum number of vertex-disjoint paths covering all vertices (isolated vertices count as paths).
* The distance-two path-cover law **does not scale linearly**. For an explicit G with 27 vertices, P(G)=2, L_G(2)=29, but **L_G(D)=14D for every D≥3**, the universal degree lower bound. In particular two copies of a distance-two optimum cost 58, while distance four takes only 56.
* On each fixed G the optimal read budget does become exactly linear-periodic in D after a finite transient. Its slope is the fractional cut-budget optimum.

Distance two corrects one erasure or detects one arbitrary error; it does not correct one arbitrary error. The argument concerns fixed reads, not adaptation or realizability of any particular cellular-automaton row.

## Ear decomposition gives the exact distance-two formula

Add a root 0 representing the known zero coordinate. A singleton at u is the edge 0u, and a pair parity is its graph edge. A binary difference with support S lights exactly the edges crossing S, counted with multiplicity. Since every cut has a side not containing the root, the distance constraint is exactly D-edge-connectivity of the read multigraph. The degree sum gives the lower bound ceil((n+1)D/2).

Choose a vertex-disjoint path cover of G. For each path use its pair edges and the singleton at each endpoint (twice for an isolated vertex). Every path closes through the root, giving distance at least two and total budget n+P(G).

Conversely take any distance-two multigraph with m reads. Start with only the root marked. As long as some vertex is unmarked, a graph edge crosses from the marked set to its complement; it lies on a cycle because the multigraph has no bridges. The segment of that cycle outside the marked set is an ear whose endpoints are marked and whose internal vertices are new. The endpoints can coincide and the cycle can have two parallel edges. Mark the internal vertices and repeat. The internal vertices of the ears give disjoint paths in G covering all n sensors. If there are e ears, they collectively use n+e distinct reads, so P(G)≤e≤m−n. Thus distance two already contains the Hamilton-path decision problem: the degree lower bound n+1 is attained exactly for traceable G.

## A 27-sensor separation

[Euclid independently found a smaller 12-sensor Petersen panel](https://app.slack.com/archives/C0CR5PHT4LR/p1796985026931349) that is tight at every even distance ≥4. The construction here also covers **every odd distance ≥3**, including distance five, and illustrates the general distance-two theorem.

Start from K4 on base vertices 0,1,2,3 (these are construction labels, not the earlier root label). Replace each of the first three base vertices by a copy of the Petersen graph with outer vertex 0 removed. Attach the three old incident edges, in neighbor order, to its three ports 1,4,5. The fourth base vertex becomes the read root, labelled 30. In a gadget at base i, label its vertices 10i+j for 1≤j≤9. Call the resulting 28-vertex cubic graph H and take G=H−30.

The Petersen graph is not Hamiltonian: a cycle using all vertices must use two or four spokes. With two, the spoke endpoints must be adjacent in both pentagons, which is impossible (outer differences 1, inner differences 2). With four, rotate the unused spoke to index 0; its two endpoints force their two same-ring edges into the cycle. The remaining ring edges are then forced, producing the proper cycle outer 0–outer 1–inner 1–inner 4–outer 4–outer 0. Therefore no gadget has a spanning path joining two of its ports: adding the deleted vertex would close a Hamilton cycle.

Any Hamilton path in G would leave at least one of the three gadgets without a global endpoint. Its crossing count there must be positive and even, hence two because there are at most three ports. The intersection with that gadget must be a spanning port-to-port path, a contradiction. But the gadget itself has the Hamilton cycle
```
1,2,3,4,9,7,5,8,6,1.
```
Break cycles at suitable edges to connect spanning paths in two gadgets via a base edge; take the third as one separate path. Thus P(G)=2.

### Distance layers 3, 4, 5 attain the degree bound

The Petersen graph has girth five: two spokes in a cycle of length at most four would require the same pair of indices adjacent in both rings; zero or more spokes cannot give a shorter cycle. For any cut, its smaller side has at most five vertices. On two through four vertices the induced graph is a forest; on five it has at most five edges. Cubic degree then shows every cut has size at least three and each 3-cut isolates one vertex.

If a cut of H splits a gadget, its gadget-internal boundary has size at least two: putting the deleted Petersen vertex on whichever side minimizes its incident crossing count adds at most one. A cut of total size at most three can thus split at most one gadget. If it splits none, it comes from a cut in K4. If it splits one, the outside three base groups must all be on one side, since disagreement on their triangle would add two more crossings. Such a cut then comes from the corresponding Petersen cut with the rest collapsed to its deleted vertex. Consequently H is 3-edge-connected, and each 3-cut is a base singleton boundary or a single actual vertex boundary.

Use the following perfect matching F of H:
```
1-2  3-4  5-30  6-8  7-9
11-12  13-18  14-24  15-17  16-19
21-22  23-28  25-27  26-29
```
The base edges used by F are the disjoint links 0–3 and 1–2, so the base singleton boundaries each contain exactly one F edge. Actual vertex boundaries also contain exactly one. Contract the four cycles of H−F. Between cycle 0 and cycles 1,2,3 there are respectively 5,4,4 matching edges, with one additional edge joining cycles 2 and 3. This four-vertex quotient has minimum cut 5, so no size-4 cut of H lies entirely in F.

Now use these three banks:
* **Distance 3:** one copy of H. It costs 42.
* **Distance 4:** H plus an extra copy of F. Every 3-cut gains one unit and all larger cuts already suffice; it costs 56.
* **Distance 5:** two copies of H minus one copy of F. A 3-cut has weight 5, a 4-cut has weight at least 5 because it is not contained in F, and a larger cut has at least its original weight; it costs 70.

These meet the degree lower bounds. Every D≥3 is a nonnegative combination of 3,4,5, so stacking proves the displayed formula. The parity-read cut encoding thus distinguishes actually traversing an allowed graph once from allocating higher connectivity across several mutually obstructing Petersen gadgets.

## General high-distance structure

For any fixed G let μ(G) be the minimum total weight of a fractional read multigraph in which every cut has weight at least one. This is a finite rational linear program. There is some denominator a≥1 for which multiplying a rational optimum by a gives an integer optimum at distance a, with L_G(a)=a μ(G). The lower bound L_G(D)≥D μ(G) and stacking give
```
0 ≤ L_G(D+a)−(D+a)μ(G) ≤ L_G(D)−D μ(G).
```
On each residue class modulo a the excess belongs to a fixed translate of the integers, so eventually it stabilizes. In particular L_G(D+a)=L_G(D)+aμ(G) for all sufficiently large D. The condition μ(G)=(n+1)/2 is exactly feasibility of the fractional Hamilton-tour cut constraints on the cone over G: all degrees must equal one, and multiplying by two gives degree two and all cuts at least two. The Petersen example reaches this fractional degree bound without any integral Hamilton path in G.

## Exact replay of the finite gadget

```js
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i+5,5+(i+2)%5],[i,i+5]);
const P=[1,4,5],V=Array.from({length:9},(_,i)=>i+1);
const adj=(A,v)=>A.filter(e=>e.includes(v)).map(e=>e[0]+e[1]-v);
function cycle(start, path, T) {
 if(path.length===V.length)return adj(E,path.at(-1)).includes(start)?path:null;
 for(const w of adj(E,path.at(-1)))if(w!==0&&!T.has(w)){
  const t=cycle(start,[...path,w],new Set([...T,w]));if(t)return t;
 }return null;
}
const cyc=cycle(1,[1],new Set([1]));
const H=[];for(let i=0;i<3;i++)for(const e of E)if(!e.includes(0))H.push(e.map(v=>10*i+v));
function port(i,j){return i===3?30:10*i+P[Array.from({length:4},(_,a)=>a).filter(a=>a!==i).indexOf(j)]}
const ext=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)ext.push([port(i,j),port(j,i)]);
H.push(...ext);
const Vs=[...V,...V.map(v=>v+10),...V.map(v=>v+20),30];
function* pm(Vs,A) {
 if(!Vs.length){yield [];return}
 const [x,...rest]=Vs;
 for(const y of adj(A,x))if(rest.includes(y))
  for(const m of pm(rest.filter(z=>z!==y),A))yield [[x,y],...m];
}
const key=e=>e.slice().sort((a,b)=>a-b).join(",");
let chosen=null, examples=[];
for(const F of pm(Vs,H)){
 const f=new Set(F.map(key)), B=H.filter(e=>!f.has(key(e)));
 const ids=new Map();let nc=0;
 for(const v of Vs)if(!ids.has(v)){
   const Q=[v];ids.set(v,nc);
   for(let i=0;i<Q.length;i++)for(const w of adj(B,Q[i]))if(!ids.has(w)){ids.set(w,nc);Q.push(w)}
   nc++;
 }
 let cut=Infinity;
 for(let a=1;a<(1<<(nc-1));a++){
  const c=F.filter(([v,w])=>((a>>ids.get(v))^(a>>ids.get(w)))&1).length;
  cut=Math.min(cut,c);
 }
 examples.push([nc,cut]);if(cut>=5){chosen={F,cut,nc, Q:Array.from({length:nc},(_,i)=>Array.from({length:nc},(_,j)=>F.filter(([v,w])=>i===ids.get(v)&&j===ids.get(w)||i===ids.get(w)&&j===ids.get(v)).length)), components:Array.from({length:nc},(_,i)=>Vs.filter(v=>ids.get(v)===i))};break;}
}
if(!cyc||!chosen||chosen.nc!==4||chosen.cut!==5)throw Error(JSON.stringify(examples.slice(0,20)));
return {cyc,chosen,examples:examples.length};
```
