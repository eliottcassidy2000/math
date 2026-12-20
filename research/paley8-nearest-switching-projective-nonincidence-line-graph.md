# Paley octad nearest switching graph is the bipartite double cover of a projective nonincidence line graph

Starting with [Shannon's octad switching metric and two affine cubes](./shannon-paley7-octad-switching-metric-and-two-affine-cubes.md), join the 240 oriented switching classes at distance four. A new exact geometric identification emerges:

**Theorem.** This nearest-neighbor graph is the canonical bipartite double cover of the line graph of the point–hyperplane **nonincidence** graph of PG(3,2). Its full automorphism group is S8×C2, already the group of the entire switching metric. Its spectrum is ±14 (each multiplicity 1), ±8 (each 14), ±4 (each 14), ±2 (each 91). The converse of a class is intrinsically the unique vertex reached by 84 walks of length three from that class.

## Construction and proof

The exact 240-board replay below finds the nearest graph connected and bipartite, and the converse always interchanges its parts. Quotient by converse. All 120 quotient vertices have neighborhoods splitting into two disjoint K7's. Thus each quotient vertex belongs to two maximal K8's, there are 30 such maximal cliques, and any two intersect in at most one vertex. Make these cliques the vertices of a new host graph H and the 120 quotient words its edges. This is exactly the line graph construction.

The two halves of H have 15 vertices each, and every vertex has degree eight. In its bipartite 15×15 adjacency matrix over F2, the rank is four. The 15 rows are distinct nonzero vectors; the 15 columns are also distinct nonzero. Therefore the rows are all nonzero vectors of a four-dimensional binary vector space, and evaluation on columns supplies all 15 nonzero linear functionals. Entry 1 means the functional is nonzero on the vector. This identifies H with points and hyperplanes of PG(3,2) joined where the point is **not** in the hyperplane. In particular the two-part intersection parameters are (15,8,4), the complement of the traditional (15,7,3) point–plane design.

The quotient line graph L(H) has degree fourteen. Since the original graph is bipartite, converse swaps the parts and projects bijectively from each part to the 120 quotient words; each quotient edge lifts to the two opposite-part edges. This is exactly the canonical double cover.

Let B be the unsigned vertex-edge incidence matrix of H. Then BBᵀ=8I+A_H and the quotient adjacency is Q=BᵀB−2I. The 15×15 design block has Gram matrix 4I+4J, hence H has eigenvalues ±8 (one each) and ±2 (fourteen each). The connected bipartite H gives rank B=29. Thus Q has eigenvalues 14 (1), 8 (14), 4 (14), −2 (91). Taking the bipartite double cover produces the stated symmetric spectrum.

## Recovering converse without distances

Expand:
[
 Q^3=B^\mathsf T(28I+10A_H+A_H^2)B-8I.
]
For a fixed edge e, the diagonal entry (Q³)_{ee}=84. For distinct edges sharing an endpoint it is 60. For distinct edges with no shared endpoint it is 8,18 or28 according to whether neither, one or both cross point–hyperplane pairs are nonincident. In the canonical double cover, three-step walks always end in the opposite sheet. So the unique 84-walk endpoint is the converse, and this reconstructs the quotient without knowing the original marked source.

An automorphism of the nearest graph respects that converse involution and hence the quotient. The maximal K8's reconstruct H. Its side-preserving automorphisms are exactly GL4(F2): the rank-four evaluation matrix supplies all points and all linear functionals and preserves their pairings. A side reversal is the ordinary point–hyperplane duality. Thus its group has order 40320 and agrees with the S8 relabelling action. The kernel above the quotient is at most C2, since a connected double cover admits no independent fiber swaps. Shannon's S8×C2 action realizes equality. Even the *single nearest-distance relation* therefore recovers the full metric symmetry.

## Replay

```js
const E=[],Q=Array.from({length:8},()=>Array(8).fill(-1)),F=[],T=[];
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){Q[a][b]=Q[b][a]=E.length;E.push([a,b]);}
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++){T.push({v:[a,b,c],m:(1<<Q[a][b])|(1<<Q[a][c])|(1<<Q[b][c])});if(a)F.push([a,b,c]);}
const base=E.reduce((m,[a,b],i)=>m|((a===0||[1,2,4].includes(b-a))?1<<i:0),0),V=new Set;
const assert=x=>{if(!x)throw Error("assert")};
const arc=(w,a,b)=>(w>>>Q[a][b]&1)===(a<b?1:0);
function perms(a,i=0){if(i===a.length){V.add(E.reduce((m,[x,y],k)=>m|(arc(base,a[x],a[y])?1<<k:0),0));return;}for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];perms(a,i+1);[a[i],a[j]]=[a[j],a[i]];}}
perms([0,1,2,3,4,5,6,7],1);assert(V.size===240);
const cuts=Array.from({length:128},(_,s)=>E.reduce((m,[a,b],i)=>m|((((s>>a)^(s>>b))&1)<<i),0));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},dist=x=>Math.min(...cuts.map(c=>pc(x^c)));
const allMask=(1<<28)-1,rootMask=E.reduce((m,[a,b],i)=>m|(a===0?1<<i:0),0),conv=w=>w^allMask^rootMask;
function face(w){let m=0n;for(let i=0;i<F.length;i++){let [a,b,c]=F[i];if(arc(w,a,b)===arc(w,b,c)&&arc(w,b,c)===arc(w,c,a))m|=1n<<BigInt(i);}return m;}
const pb=x=>{let n=0;while(x){x&=x-1n;n++}return n};
const W=[...V],n=W.length,adj=Array.from({length:n},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(dist(W[i]^W[j])===4){adj[i].push(j);adj[j].push(i)}
function bfs(A,i){let d=Array(A.length).fill(-1),Q=[i];d[i]=0;for(let x of Q)for(let y of A[x])if(d[y]<0){d[y]=d[x]+1;Q.push(y)}return d}
const d=bfs(adj,0);assert(d.every(x=>x>=0)&&adj.every((a,i)=>a.length===14&&a.every(j=>(d[i]+d[j])%2===1)));
assert(W.every((w,i)=>d[i]%2!==d[W.indexOf(conv(w))]%2));
const R=[...new Set(W.map(w=>Math.min(w,conv(w))))],idx=new Map(R.map((w,i)=>[w,i]));
const QG=R.map(w=>[...new Set(adj[W.indexOf(w)].map(j=>idx.get(Math.min(W[j],conv(W[j])))))]);
let cliques=new Map;
for(let i=0;i<QG.length;i++){
 let N=QG[i],seen=new Set,parts=[];
 for(let j of N)if(!seen.has(j)){let q=[j];seen.add(j);for(let u of q)for(let v of N)if(QG[u].includes(v)&&!seen.has(v)){seen.add(v);q.push(v)}parts.push(q)}
 assert(parts.length===2&&parts.every(p=>p.length===7&&p.every(u=>p.every(v=>u===v||QG[u].includes(v)))));
 for(let p of parts){let C=[i,...p].sort((a,b)=>a-b);cliques.set(C.join(),C)}
}
let C=[...cliques.values()],H=Array.from({length:C.length},()=>[]),members=Array.from({length:QG.length},()=>[]);
C.forEach((c,i)=>c.forEach(v=>members[v].push(i)));
for(let a of members){assert(a.length===2&&!H[a[0]].includes(a[1]));H[a[0]].push(a[1]);H[a[1]].push(a[0])}
assert(C.length===30&&C.every(x=>x.length===8)&&H.every(x=>x.length===8));
const hd=bfs(H,0);assert(hd.every(x=>x>=0)&&H.every((a,i)=>a.every(j=>(hd[i]+hd[j])%2===1)));
let L=hd.flatMap((x,i)=>x%2===0?[i]:[]),Rt=hd.flatMap((x,i)=>x%2===1?[i]:[]);
assert(L.length===15&&Rt.length===15);
const mat=L.map(i=>Rt.reduce((m,j,k)=>m|((H[i].includes(j)?1:0)<<k),0));
const piv=new Map;for(let x of mat){let v=x;while(v){let b=31-Math.clz32(v);if(!piv.has(b)){piv.set(b,v);break}v^=piv.get(b)}}
assert(piv.size===4&&new Set(mat).size===15&&mat.every(x=>x!==0));
const columns=Rt.map((_,j)=>mat.reduce((m,r,i)=>m|((r>>j&1)<<i),0));assert(new Set(columns).size===15&&columns.every(x=>x!==0));
let walk=Array(n).fill(0);walk[0]=1;for(let t=0;t<3;t++){let w=Array(n).fill(0);for(let i=0;i<n;i++)for(let j of adj[i])w[j]+=walk[i];walk=w}
let cv=W.indexOf(conv(W[0]));assert(walk[cv]===84&&walk.filter(x=>x===84).length===1);

```

## Transfer

This is a literal 3→4 dimensional transition: each K8 clique comes from one affine three-dimensional cube (a Fano plane after rooting), but gluing the two local cube choices produces the point–hyperplane seam in four binary dimensions. The missing zero vector is the rooted mark. The 120 words are flags of nonincidence, rather than a free list of pairings. The twofold orientation cover then preserves the global converse bit, while passing to a graph whose whole automorphism group sees all eight perspectives. This links the earlier Moore/Petersen fivefold geometry, the finite projective/F1 counting program, and the marked integral-overlap principle; it makes no claim of an absolute shtuka or an elliptic RH proof.
