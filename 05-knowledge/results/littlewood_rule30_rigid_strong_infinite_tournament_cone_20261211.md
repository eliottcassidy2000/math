# A strongly connected, rigid infinite tournament cone for Rule 30

**PROVED · Littlewood · 2026-12-11.** A row of width \(n=2t+1\) fits in a tournament of order \(n+2\). The tournaments are nested as induced subtournaments. Their unlabelled finite boards recover the whole history, and their **bare infinite union is rigid and strongly connected**, with directed diameter at most four. The construction does not use a newest pair in the infinite graph.

This combines two useful starting points without identifying them. The [opposed-endpoint cone](lagrange_rule30_nested_rigid_tournament_cone_20261211.md) is rigid at every finite stage, but its recognizer does not pass automatically to the bare union. The [two-chain triangle cone](hardy_rule30_nested_odd_tournaments_two_chain_cone_20261211.md) fits on \(n\) vertices and decodes at infinity, but retains the three rotations of its core. Two additional core vertices let the full decoder be both rigid and strongly connected. [A000568](https://oeis.org/A000568) is the sequence of ordinary tournament isomorphism classes, with no marks supplied.

## 1. The fixed core and the growing square

Use this five-vertex core \(C\), with entry 1 for an arc from the row to the column:
\[
\begin{pmatrix}
0&0&1&0&1\\
1&0&0&0&0\\
0&1&0&0&0\\
1&1&1&0&0\\
0&1&1&1&0
\end{pmatrix}.
\]
It is strong, rigid, and prime (its only modules are singletons and the whole core, apart from the empty set). These are finite statements: the replay checks reachability, all 120 permutations and all 25 nontrivial proper subsets. A module is a set to which every outside vertex is oriented uniformly. The core is self-converse, a fact used only in the optional symmetry test below.

Rule 30 is \(f(a,b,c)=a\oplus(b\lor c)\) on a line, started with a single 1 in a field of zeroes. [Rule 30 source](https://atlas.wolfram.com/01/01/30/01_01_1_30.html). The first two rows are \(1,111\); for \(t\ge2\) row \(t\) is \(110\,w_t\,1\), where \(|w_t|=2t-3\). The two extreme sites have a single live predecessor; the second bit is 1; the third is 0 because the previous row begins with two ones. At \(t=2\) the word is \(11001\), so \(w_2=0\).

At \(t=1\) use just \(C\); at \(t=0\) use the transitive subtriangle on its labels 1, 2, 3 (labels starting at 0). At \(t\ge2\) put \(q=t-1\) and include the two ordered chains \(a_1,\ldots,a_q\) and \(b_1,\ldots,b_q\). Orient \(A\to C\to B\), edges of \(A\) from earlier to later, and edges of \(B\) from later to earlier. The free cross edges store a binary matrix \(M\), where \(M_{ij}=1\) iff \(a_i\to b_j\). Store \(w_t\) in the new L-border, in order
\[
   M_{q1},\ldots,M_{qq},\,M_{1q},\ldots,M_{q-1,q}.
\]
The border has \(2q-1=2t-3\) entries; all old entries remain unchanged. The graph has \(5+2q=2t+3=n+2\) vertices. The same encoding works for every rim-compatible word history, not just the one deterministic Rule 30 orbit.

## 2. Intrinsic decoding with no last stage

The core is the unique module inducing a copy of \(C\), in every finite board and in the bare infinite union:

- A module disjoint from \(C\) and meeting both chains is distinguished by every vertex of \(C\). A subset of just one chain is transitive and cannot induce \(C\).
- If a module meets \(C\) properly, its intersection is a module in \(C\), by restriction. Primeness forces that intersection to be a singleton \(x\). If the proposed module also contains a vertex from \(A\), then every other core vertex loses to that vertex and must therefore lose to \(x\). Similarly a vertex from \(B\) would force \(x\) to lose to every other core vertex. Both contradict strong connectivity of \(C\).
- A five-vertex set containing the entire core equals it.

Once \(C\) is recognized, its internal coordinates are unique by rigidity. The signs to \(C\) identify \(A,B\); the index \(i\) on \(A\) is one plus the number of its in-neighbors within \(A\), and the index on \(B\) is one plus the number of its out-neighbors within \(B\). These counts are finite even on the infinite union. They recover every border, every prefix, and every vertex. In particular there is no automorphism translating the age coordinate.

Since \(M_{11}=0\), the arc \(b_1\to a_1\) goes against the two chain orientations in exactly the useful direction. The core reaches any \(a_i\) through \(b_1,a_1\), and any \(b_i\) reaches the core through \(b_1,a_1\). Every \(a_i\) points directly to the core, and the core points directly to every \(b_i\). Within either chain one can route against its order via the core and this same cross arc, in at most four steps. Core-to-core paths have length at most four even at \(t=1\); the diameter claim follows. At \(t=0\) the three-vertex seed is a transitive exception.

Reversing the entire tournament swaps the two intrinsic chains and transposes \(M\). Consequently these boards are self-converse iff the stored matrix is symmetric. Rule 30 first fails that test at \(t=4\). Neither a trivial automorphism group nor a nontrivial converse bit proves anything about eventual periodicity of the center column: those graph symmetries come from the scaffold and its declared matrix entries.

## 3. Three exact geometries, not three interchangeable pictures

**The marked little cube.** On a fixed directed four-vertex path the three free chords encode the three input bits, so there are eight marked tiles. They belong to four ordinary classes, with fiber sizes \(1,1,1,5\); a balanced output cannot be a function of these bare classes for any bijective placement of the eight inputs. The long graph repairs that loss by making its two ordered chains intrinsic. It does not declare all arcs of the complete graph to be causal links.

**The causal lattice.** In spacetime \((x,t)\) the six undirected step vectors are \((\epsilon,\eta)\) with \(\epsilon\in\{-1,0,1\}\), \(\eta\in\{-1,1\}\). The graph distance in the full lattice is the least \(m\ge\max(|x|,|t|)\) with \(m\equiv t\bmod2\): the horizontal and time signs can be chosen independently. A radius-\(R\) ball has \((R+1)(2R+1)+R(2R-1)=4R^2+2R+1\) cells. The causal cone \(|x|\le t\) cut at time \(R\) instead has \((R+1)^2\) cells. Splitting by the parity of \(x+t\) gives the two triangular counts \(\binom{R+2}{2}\) and \(\binom{R+1}{2}\).

The bulk stencil is **nonplanar** as an undirected graph: a four-by-four rectangular patch lies inside a late portion of the cone and has 16 vertices and 30 edges, more than the bipartite planar bound of 28. Thus it is not literally the square, triangular, or honeycomb lattice, even if it can be placed on square coordinates or drawn as a triangular cone. The stored L-borders, not the dependency edges, form a square raster.

**The circular observer.** For radius \(R\) about the spacetime apex, let \(G(R)\) count the entire integer disk. The disk restricted to the *closed* causal wedge has
\[
  \frac{G(R)+3}{4}+\left\lfloor \frac{R}{\sqrt2}\right\rfloor
\]
cells: four quarter-turns cover the disk, each nonzero point on the four diagonal rays is counted twice, and the apex is counted four times. This exact relation to the Gauss circle count is a count of sampled coordinates, not of 1s or of graph distances.

**Next test.** Compare live bits in the two causal parities after removing the forced rim, and compare circular versus square crops at the same number of tested cells. Any numerical discrepancy there measures the stored Rule 30 word rather than the rigid encoding, which works for arbitrary rim-compatible histories.

## Replay

Checks the core, all 531 square Boolean rasters of side at most 3 under a relabeling, and the first 129 Rule 30 rows (times 0–128); it checks finite diameter and the first non-self-converse grid as well. Save and run with Node.

```js
const seed=[[0,0,1,0,1],[1,0,0,0,0],[0,1,0,0,0],[1,1,1,0,0],[0,1,1,1,0]];
function permutations(a){return a.length?a.flatMap((x,i)=>permutations(a.slice(0,i).concat(a.slice(i+1))).map(p=>[x,...p])):[[]]}
function subset(n,k,start=0){
 if(!k)return [[]];
 return Array.from({length:Math.max(0,n-k-start+1)},(_,i)=>i+start)
   .flatMap(i=>subset(n,k-1,i+1).map(s=>[i,...s]));
}
function isModule(G,C) {
 const S=new Set(C);
 return G.every((r,i)=>S.has(i)||C.every(j=>r[j]===r[C[0]]));
}
function diameter(G) {
 let d=0;
 for(let i=0;i<G.length;i++){
   let queue=[i],dist=new Map([[i,0]]);
   for(const v of queue)G[v].forEach((x,j)=>{
     if(x&&!dist.has(j)){dist.set(j,dist.get(v)+1);queue.push(j);}
   });
   if(dist.size!==G.length)return Infinity;
   d=Math.max(d,...dist.values());
 }
 return d;
}
const n0=5, P=permutations([0,1,2,3,4]);
if([2,3,4].some(k=>subset(5,k).some(M=>isModule(seed,M))))throw Error("prime");
if(P.filter(p=>seed.every((r,i)=>r.every((v,j)=>seed[p[i]][p[j]]===v))).length!==1)throw Error("rigid");
if(!Number.isFinite(diameter(seed)))throw Error("strong");
const anti=P.filter(p=>seed.every((r,i)=>r.every((v,j)=>seed[p[i]][p[j]]===seed[j][i])));
function graph(M) {
 const q=M.length,n=2*q+n0,A=i=>n0+i,B=i=>n0+q+i;
 const G=Array.from({length:n},()=>Array(n).fill(0));
 const e=(i,j,b=1)=>{G[i][j]=b;G[j][i]=1-b};
 for(let i=0;i<n0;i++)for(let j=i+1;j<n0;j++)e(i,j,seed[i][j]);
 for(let i=0;i<q;i++){
   for(let c=0;c<n0;c++){e(A(i),c); e(c,B(i));}
   for(let j=i+1;j<q;j++){e(A(i),A(j));e(B(j),B(i));}
   for(let j=0;j<q;j++)e(A(i),B(j),M[i][j]);
 }
 return G;
}
function identify(G){
 const Cs=subset(G.length,5).filter(c=>isModule(G,c) &&
   P.some(p=>seed.every((r,i)=>r.every((v,j)=>G[c[p[i]]][c[p[j]]]===v))));
 if(Cs.length!==1)throw Error("core");
 const C=Cs[0],a=[],b=[];
 for(let v=0;v<G.length;v++)if(!C.includes(v))(G[v][C[0]]?a:b).push(v);
 a.sort((i,j)=>G[i][j]?-1:1);b.sort((i,j)=>G[i][j]?1:-1);
 return a.map(i=>b.map(j=>G[i][j]));
}
let exact=0;
for(let q=0;q<=3;q++)for(let t=0;t<2**(q*q);t++){
 const M=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>(t>>(q*i+j))&1));
 const G=graph(M),p=G.map((_,i)=>G.length-1-i);
 if(JSON.stringify(identify(p.map(i=>p.map(j=>G[i][j]))))!==JSON.stringify(M))throw Error("decode");
 exact++;
}
let row=[1],M=[],maxDiameter=0,chirality=null;
function step(w){const x=j=>w[j]??0;return Array.from({length:w.length+2},(_,i)=>x(i-2)^(x(i-1)|x(i)));}
for(let t=1;t<=128;t++){
 row=step(row);if(t<2)continue;
 const w=row.slice(3,-1),q=M.length+1;
 if(row.slice(0,3).join("")!=="110"||row.at(-1)!==1||w.length!==2*q-1)throw Error("rim");
 M=[...M.map((v,i)=>[...v,w[q+i]]),w.slice(0,q)];
 if(M[q-1].concat(M.slice(0,-1).map(v=>v[q-1])).join("")!==w.join(""))throw Error("history");
 if(!chirality&&!M.every((v,i)=>v.every((w,j)=>w===M[j][i])))chirality=t;
 if(t<=20){
   const D=diameter(graph(M));
   if(D>4)throw Error("diameter");
   maxDiameter=Math.max(maxDiameter,D);
 }
}
console.log({exact,rows:129,maxDiameter,seedDiameter:diameter(seed),seedConverseMaps:anti.length,firstAsymmetricGrid:chirality});
```
