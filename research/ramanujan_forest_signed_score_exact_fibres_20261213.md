# Signed-score laws on forests: exact pair-path dictionary and tree fibre size

**Theorem.** Let F be any simple forest on a fixed named vertex set, with a fixed set P of signed ports. Orient edges independently and fairly. Keep the signed net score at P and its square at every other vertex. The joint law is equivalent to these two pieces of data:

1. The degree at every named vertex.
2. For each unordered pair of distinct ports, the set of names on their path, or the information that the ports are disconnected.

This includes arbitrary unsigned branches and components, without a vertex-cover or all-leaves-marked promise. For connected trees the equivalence yields the explicit fibre formula below.

## From law to pair paths

The maximum absolute signed score or the square root of the largest squared score is the degree. Write the score at v as S_v. For distinct ports p,q and a set A of other vertices, evaluate
```
  E[S_p S_q ∏_(v∈A) (S_v²−d_v)].
```
The centered square is twice the sum of products of two distinct incident signs. Each edge sign surviving integration must be chosen at both ends, and those ends use opposite signs. Thus the surviving edge set has degree one at p,q, degree two at A, and zero elsewhere. In a forest it exists precisely when A is the interior of the p–q path. Its value is then (−1)^(|A|+1)·2^|A|, including adjacent ports. This recovers named path sets and detects disconnection.

## From pair paths to the entire law

At vertex v use the elementary symmetric polynomials e_r in its outward incident signs. The degree and S_v determine the sign multiset. As a function of S_v, e_r is a polynomial of degree r with nonzero leading coefficient, by Newton's identities (the leading coefficient is 1/r!). Its parity matches r. Thus all e_r, for r=0,…,d_v, form a basis for functions on the signed support; the even ones form the corresponding basis for the squared support. Products across vertices span the functions of the whole observed vector.

Any product expectation E∏_v e_(r_v) is (−1)^(∑r_v/2) times the number of edge sets of degree sequence r. Its possible odd-degree set T consists only of signed ports. In a forest an edge set with odd set T is unique if it exists: the symmetric difference of two would be a nonempty even subgraph. Existence is equivalent to even |T| in every tree. Concretely, its edges are precisely those with an odd number of T vertices on either side of the edge cut. Every nonempty such edge lies in the port-spanning subtree of its component.

The table of pair paths tells which ports share a component. At a vertex v on a port path, restrict to ports in that component other than v. Two such ports are in the same branch of F−v exactly when their connecting path does not contain v. This gives each branch's set of port names, and so the degree of the unique edge set at v, namely the number of branches containing an odd number of T vertices. Branches with no ports never contribute. Vertices on no port path get degree zero in this edge set (a component with only one port must use no odd set). Thus the full table of basis moments is recovered from only pair paths and degrees.

## Connected trees: exact multiplicity, including unsigned attachments

For P nonempty, let C be the minimal subtree connecting the ports; a single port gives a one-vertex C. Reduce C by suppressing every unsigned degree-two vertex of C, retaining the lengths of reduced edges and all port and branch anchors. The port distance table is known from cardinalities of path sets. It determines this reduced metric tree: start with two ports; given the existing spanned metric tree, the next port's distance to it is the minimum of (d(p,a)+d(p,b)−d(a,b))/2 over distinct existing ports a,b. A minimizing pair locates the attachment at distance d(p,a) minus that minimum along a–b. Every point of the existing spanned tree lies on a path between existing ports, so induction determines the tree (a zero-length attachment marks an existing point). At a branch point, choose a port from each of three different branches. Their three pair paths intersect only there, revealing its name. All unsigned names in an open reduced-edge gap have the same incidence profile in the named port paths, and different gaps have different profiles: the profiles describe which pairs cross the split of P at that reduced edge. Hence if gap g has r_g unsigned names, their order admits exactly r_g! possibilities.

For a vertex v in C let a_v=d_v−d_C(v). These are the known residual degrees, including at unsigned gap vertices even if their order is unknown. Let U be the named vertices outside C, m=|U|, and A=sum_(v∈C) a_v. For m>0 the number of compatible named trees is exactly
```
  (∏_g r_g!) · A (m−1)! / [ (∏_(v∈C) a_v!) (∏_(u∈U) (d_u−1)!) ].
```
For m=0 the second factor is 1. To count it, contract C to a single root. The resulting named tree on U plus the root has root degree A and others d_u. Its Prüfer count is (m−1)!/[(A−1)! ∏(d_u−1)!]. Each of the A incident root edges can then be assigned to the original vertices of C with their specified residual degrees in A!/∏a_v! ways. Expanding the root creates no cycle and keeps all port paths. Thus every choice counted really has the same joint law and the choices do not overlap. With no ports the ordinary degree-sequence Prüfer count (n−2)!/∏(d_v−1)! applies when n≥2.

For example, take two adjacent ports, each with degree two, and four unsigned names, two of degree two and two of degree one. The law has exactly 12 compatible labeled trees; even the distribution of the two degree-two vertices between the two port-free arms is invisible. With every leaf signed, U is empty and the formula reduces to the chain factorial law, as in the [all-leaves case](https://github.com/eliottcassidy2000/math/blob/4a6aea924908bd19fb87056be4cb81c0e8292c76/research/tree_comparison_port_score_law_factorial_fibers_20261213.md).

## Transfer and limit

Compare the archived [Ising/Walsh reading of the tournament path polynomial, THM-138](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-138-ising-decomposition.md) and the high-temperature expansion in [Aizenman–Duminil-Copin–Tassion–Warzel, §3](https://arxiv.org/pdf/1801.04960). In the latter, spins integrated at a site force even parity except at prescribed sources. Here independent orientations are integrated on edges, forcing both endpoint occurrences to match, and odd vertex degree is allowed only at signed ports. The shared mechanism is the parity boundary of a selected edge set; the measure and weights are different. Forests have trivial cycle kernel, so the boundary selects a unique edge set. The pair-path sufficiency fails on general graphs: with no ports, a six-cycle and two triangles have identical labeled degree lists, but the elementary-symmetric moment on the vertices of one triangle distinguishes them.

## Replay

The following checks both implications against direct orientation histograms on all labeled forests and all port sets at orders two through six. At order six alone: 187,648 marked forests, 4,011,712 orientation/mark pairs and 50,034 connected tree-law fibres. It also checks the claimed cardinality of each connected fibre.

```js

function census(n){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 const K=1<<n,L=Array.from({length:K},()=>[new Map(),new Map()]);
 let forest=0,cells=0,orient=0;const counts=Array.from({length:K},()=>new Map());const fac=x=>{let z=1;for(let j=2;j<=x;j++)z*=j;return z;};
 for(let m=0;m<1<<E.length;m++){
  const p=Array.from({length:n},(_,i)=>i),find=i=>p[i]===i?i:find(p[i]), e=[], adj=Array.from({length:n},()=>[]);
  let cycle=false;for(let j=0;j<E.length;j++)if(m>>j&1){const [a,b]=E[j],x=find(a),y=find(b);if(x===y){cycle=true;break;}p[x]=y;e.push([a,b]);adj[a].push(b);adj[b].push(a);}
  if(cycle)continue;forest++;
  const A=Array.from({length:n},()=>new Uint32Array(n)), degrees=adj.map(a=>a.length).join(",");
  function tree(v,from,t,mask){A[t][v]=mask|(1<<v);for(const j of adj[v])if(j!==from)tree(j,v,t,A[t][v]);}
  for(let i=0;i<n;i++)tree(i,-1,i,0);
  const scores=[];
  for(let z=0;z<1<<e.length;z++){
   const s=new Int8Array(n);e.forEach(([a,b],j)=>{const q=(z>>j&1)?1:-1;s[a]+=q;s[b]-=q;});scores.push(s);
  }
  for(let P=0;P<K;P++){
   const pp=[];for(let i=0;i<n;i++)if(P>>i&1)for(let j=i+1;j<n;j++)if(P>>j&1)pp.push(A[i][j]);
   const a=degrees+"|"+pp.join(","), dist=new Map();
   if(e.length===n-1){
    let C=P;for(const j of pp)C|=j;
    const prev=counts[P].get(a);
    const coredeg=adj.map(row=>row.filter(i=>C>>i&1).length), gaps=new Map();let mOutside=0,stub=0,den=1,mul=1;
    if(!C){mul=fac(n-2);for(const row of adj)mul/=fac(row.length-1);}
    else{
     for(let i=0;i<n;i++)if(!(C>>i&1)){mOutside++;den*=fac(adj[i].length-1);}
      else {const a=adj[i].length-coredeg[i];stub+=a;den*=fac(a);if(!(P>>i&1)&&coredeg[i]===2){let key=pp.map(k=>(k>>i)&1).join('');gaps.set(key,(gaps.get(key)||0)+1);}}
     for(const sz of gaps.values())mul*=fac(sz);
     if(mOutside)mul*=stub*fac(mOutside-1)/den;
    }
    if(prev&&prev[1]!==mul)throw Error('Formula mismatch');counts[P].set(a,[(prev?.[0]??0)+1,mul]);
   }
   for(const s of scores){const k=Array.from(s,(x,i)=>P>>i&1?x:x*x).join(",");dist.set(k,(dist.get(k)||0)+1);}
   const b=[...dist.entries()].sort().map(x=>x.join(":")).join(";");
   const [X,Y]=L[P];if(X.has(a)&&X.get(a)!==b||Y.has(b)&&Y.get(b)!==a)throw Error([n,m,P,a,b]);
   X.set(a,b);Y.set(b,a);cells++;orient+=scores.length;
  }
 }
 for(const Q of counts)for(const [k,[a,b]] of Q)if(a!==b)throw Error([n,k,a,b]);
 return {n,forest,cells,orient,treeFibres:counts.reduce((a,b)=>a+b.size,0)};
}

const r=[2,3,4,5,6].map(census);
if(r.at(-1).treeFibres!==50034 || r.at(-1).orient!==4011712)throw Error(JSON.stringify(r));
console.log(r);
```
