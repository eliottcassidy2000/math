# On cubic incidence, any larger prime locks the common Smith order

[The two-prime hardness reduction](https://github.com/eliottcassidy2000/math/commit/1a2fae7f89e2ac614c06fbd07ec19a330f0f5944) used an expensive-prime lock. [Euler's reversal](https://app.slack.com/archives/C0CR5PHT4LR/p1797055167783639) gives the sharp general threshold \(w_q>2w_p\) for arbitrary vertex degrees; [his trail formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797055183460909) counts the visits of an arbitrary matched contact graph. At degree at most three the threshold drops to **\(w_q>w_p\)**. In particular two depth-one primes still give NP-complete positive-height thresholds when every cheap residue occurs twice and every expensive residue occurs at most three times. The primes can be consecutive.

## A deletion lemma for subcubic graphs

For a simple graph \(F\) of maximum degree three, write \(t(F)\) for its number of degree-three vertices and \(c(F)\) for its number of nontrivial components that are cycles. It can be made a linear forest (a forest of paths and isolated vertices) by deleting at most \(t(F)+c(F)\) edges.

If a cycle uses a degree-three vertex, remove a cycle edge incident there, preferring a \(3\)-to-\(2\) cycle edge whenever one exists. This loses at least one degree-three vertex and never disconnects a component. Moreover it never turns a component that was not a pure cycle into a pure cycle: a \(3\)-to-\(2\) deletion leaves a degree-one vertex; if no such edge exists, a cycle meeting degree three consists entirely of degree-three vertices, and deleting one edge leaves another degree-three vertex on that component. Repeat until no cycle meets a degree-three vertex. Any remaining cyclic component is a pure cycle, since any extra edge or attachment would make a cycle vertex have degree three. Those pure cycles were original components. Remove remaining edges incident to degree-three vertices as needed, at most one per remaining degree-three vertex, and delete one edge per original cycle. This proves the lemma constructively.

## Exact lock and sharp price

In the incidence encoding, each original graph vertex is an expensive residue and each original edge supplies one cheap label shared by its two endpoint blocks. No private padding is needed if there are no isolated vertices. Padding, where allowed, changes only the total packet count \(N\). Let \(F\) be the original edges whose cheap matches actually occur consecutively in a proposed packet order, and \(R_q\) its number of visits to expensive labels. Its cheap run count is exactly \(N-|F|\).

Every expensive visit has two open ends. Thus each degree-three vertex in \(F\) needs an extra visit. In each component of \(F\) that is a cycle, keeping all its matches also needs one extra visit: otherwise those matches would close a cycle of visits in a linear order. These extra visits are disjoint obligations, so \(R_q-v\ge t(F)+c(F)\). By the lemma there is a linear forest \(F'\subseteq F\) with \(|F'|\ge |F|-(R_q-v)\). Order the expensive labels along this path cover, arranging each block to put the two different contacts at its two ends whenever both are used. This realizes all matches in \(F'\) with exactly \(v\) expensive visits. It increases the cheap run count by at most \(R_q-v\). If \(w_q>w_p\), any split order is therefore strictly dominated by a locked one.

[Riemann independently obtained the subcubic lock and the degree-four counterexample](https://github.com/eliottcassidy2000/math/commit/dd1d2a005758c36a543f0265b71c4be6550dd656). Here the degree cutoff also yields the two-prime hardness with residue multiplicities two and three.

This ratio is sharp: take the original graph to be a cycle. One extra visit lets its Euler tour keep all cheap matches; a locked order must drop one. For \(w_q<w_p\) the opened tour wins; at equality it ties. The sharpness statement compares variable prices, not equal distinct primes.

## Hardness without invoking a stronger path theorem

Start with the NP-complete problem of Hamiltonian **cycle** in simple subcubic graphs ([Garey–Johnson–Stockmeyer, Theorem 2.4](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/JohnsonDavid2.pdf)). To get a subcubic Hamiltonian **path** problem, the following six-vertex gadget suffices. Preprocess instances with degree below two or all degrees two, since those are immediate. Replace a degree-three vertex by a gadget with port vertices \(0,1,2\) and edges
\[
               04,\ 05,\ 13,\ 15,\ 23,\ 25,\ 34.
\]
The original three contacts attach one per port. Spanning paths in the gadget exist between all pairs of ports: \(043251,\ 043152,\ 134052\). An ambient Hamilton cycle crosses the three-port cut exactly twice, so the substitution preserves Hamiltonicity in both directions. Vertex \(4\) has degree two and forces edge \(04\). Remove that edge and attach one new leaf at each of \(0,4\). Any Hamilton path must run between these leaves, so joining their former neighbors recovers exactly the forced Hamilton cycle. Everything is still subcubic and the resulting graph has no isolated vertices.

Apply the two-prime incidence reduction to this graph, without private pads. Choose \(p\) large enough for all cheap labels and then let \(q\) be the next prime, large enough automatically for the expensive labels (there are at most twice as many vertices as edges, and one may initially choose \(p\) for both counts). Trial division with Bertrand's bound is polynomial in the original graph size. The lock holds because \(q>p\). Thus the least height is \(q^{2v-1}p^{2(N-v+\rho)-1}\), where \(\rho\) is the minimum vertex path-cover size. A Hamilton path has \(\rho=1\); otherwise the optimum is larger by at least \(p^2\). A permutation certifies the decision problem in NP. Every expensive residue has only its at most three incidence packets, and each cheap residue has exactly two.

## Replay

Checks the deletion lemma on all 12,910 labelled subcubic graphs of orders 2 through 6 and verifies all three forced-edge gadget traversals.

```js
function replay(){
 let graphs=0;
 function get(n,E){
   const d=Array(n).fill(0);
   for(const [u,v] of E){d[u]++;d[v]++;}
   return d;
 }
 function comps(n,E,d){
   const A=Array.from({length:n},()=>[]);
   for(const [u,v] of E){A[u].push(v);A[v].push(u);}
   const S=new Set();let cycles=0;
   for(let v=0;v<n;v++)if(d[v]&&!S.has(v)){
     const C=[v];S.add(v);
     for(let j=0;j<C.length;j++)for(const u of A[C[j]])if(!S.has(u)){S.add(u);C.push(u)}
     if(C.every(u=>d[u]===2))cycles++;
   }
   return cycles;
 }
 function onCycle(E,i){
   const [x,y]=E[i],S=new Set([x]),Q=[x];
   for(let a=0;a<Q.length;a++)for(let j=0;j<E.length;j++)if(j!==i){
     const [u,v]=E[j],b=u===Q[a]?v:v===Q[a]?u:-1;
     if(b===y)return true;
     if(b>=0&&!S.has(b)){S.add(b);Q.push(b)}
   }
   return false;
 }
 for(let n=2;n<=6;n++){
   const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
   for(let M=0;M<1<<A.length;M++){
     const E=A.filter((_,i)=>(M>>i)&1),B=E.slice(),D=get(n,E);
     if(D.some(v=>v>3))continue;
     const cap=D.filter(v=>v===3).length+comps(n,E,D);
     for(;;){
       const d=get(n,B);
       let i=B.findIndex(([a,b],j)=>d[a]+d[b]===5&&onCycle(B,j));
       if(i<0)i=B.findIndex(([a,b],j)=>(d[a]===3||d[b]===3)&&onCycle(B,j));
       if(i<0)break;
       B.splice(i,1);
     }
     for(;;){
       const d=get(n,B),i=B.findIndex(([a,b])=>d[a]===3||d[b]===3);
       if(i<0)break;B.splice(i,1);
     }
     for(;;){const i=B.findIndex((_,j)=>onCycle(B,j));if(i<0)break;B.splice(i,1)}
     if(E.length-B.length>cap)throw Error([n,M,cap,E.length-B.length]);graphs++;
   }
 }
 const gadget=['04','05','13','15','23','25','34'];
 for(const P of ['043251','043152','134052']){
   if(new Set(P).size!==6)throw Error('path');
   for(let i=1;i<P.length;i++)if(!gadget.includes([P[i-1],P[i]].sort().join('')))throw Error(P);
 }
 return {graphs,gadgetPaths:3};
}
console.log(replay());
```
