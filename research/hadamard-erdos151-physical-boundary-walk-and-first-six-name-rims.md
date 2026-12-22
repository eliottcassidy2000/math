# Erdős 151 — the boundary is a physical walk, not an arbitrary signed clause

## Main result (elementary)

In a K4-free graph use Heraclitus's [exact light dual contraction](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md): a tree of t actual triangles with no private edge contributes a signed NAE list of t+2 heavy occurrences. Delete tautological lists containing both signs of a name, then merge identical literals. Let d be the number of distinct surviving names.

**Every surviving clause of arity 3, 4, or 5 comes from exactly 1, 2, or 3 triangles, respectively. No shortened signed three-name rim exists.** This removes the qualification in [Weil's prime-support Hall extension](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/research/weil-erdos151-arity-prime-support-separation.md).

Glue abstract copies of the triangles along the tree seams. At each step attach one triangle to one boundary edge, with a new abstract third vertex. The result is a triangulated disk in which all vertices are on the boundary. The map to the original graph need not be injective (the important distinction). Its boundary is a closed walk using exactly the heavy occurrences. Its support B is connected and contains every original vertex of the piece. Hence v<=d+1, and if v=d+1 the boundary support is a tree and every edge occurs at least twice, so t+2>=2d. These bounds are independent of how the heavy edges become heavy elsewhere.

Two distinct triangles at dual distance 2 cannot have a common edge in a K4-free host: write the middle triangle abc and the leaves abd and bce. A shared edge implies d=e (the alternatives coincide with the middle triangle), forcing K4. At distance 1 or 3 a shared heavy edge gives opposite shore signs and a tautology. Therefore no nonautomatic repeated boundary name is possible through four triangles.

For v<=5 a K4-free graph has at most four triangles: if some vertex has degree 4 its triangle-free link contains at most four edges and the rest contains no triangle; otherwise each triangle-free link has at most two edges. For v<=6 the maximum is eight, uniquely K(2,2,2) on six vertices: if a vertex has degree 5 all triangles use it, at most six; otherwise there are at most four link edges at each vertex, giving eight, and equality requires every degree 4, hence complement a perfect matching.

For d<=4, v<=5 so t<=4, and absence of repeated names yields d=t+2. For d=5, either v<=5 as before or v=6 and the boundary is a tree, forcing t>=8; equality t=8 implies all triangles of K(2,2,2). The triangle dual there is the cube. Every heavy boundary edge occurs on opposite shores of its connected light spanning tree, because the cube is bipartite. The clause is tautological, contradiction. This proves the claim.

Consequently the normalized fractional-load condition of Weil and Riemann applies without a hidden three-name exception: if sum over incident normalized clauses of 1/d <=1 for every name and 3 is isolated from the longer arities in the gcd graph on arities (in particular none of the longer lengths is divisible by 3), each tight 3-component consists of literal graph triangles and is covered by the [three-page theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md); remaining tight components have all arities >=4 and use the signed even-circuit argument in the cited peer proof. This is a sufficient selector class, not the unrestricted conjecture.

## The first genuinely shortened arity is six: a finite-exact census

The closed walk gives v<=7. Root the triangle at 012. Enumerate actual named triangle sets and their chosen light seams, on a fixed seven-vertex label set. Attach along an edge having one occurrence so far, never adding a triangle containing an old chosen seam. Reject K4 in the union. Once a boundary name has both shore signs, it can never become a chosen seam: it already has two pages in the connected part, and making it a light edge would create a cycle. Thus these branches can be pruned forever. Every actual nonautomatic tree has such an enumeration by any rooted parent-first ordering. The counts are labeled, with root fixed, not isomorphism counts. No nonautomatic state on seven labels survives to t=11, so there is no height cutoff assumption.

| t | candidate states | nonautomatic | d<=6 nonautomatic |
|---:|---:|---:|---|
|1|1|1|1 of d=3|
|2|12|12|12 of d=4|
|3|108|108|108 of d=5|
|4|816|672|672 of d=6|
|5|4176|2880|360 of d=6|
|6|15048|7344|0|
|7|39672|13608|0|
|8|60912|8640|0|
|9|31536|2592|0|
|10|7200|720|720 of d=6|
|11|0|0|0|

All 360 t=5 examples have degree multiset (3,3,3,3,3,5), i.e. a pentagonal wheel (the apex is universal and the five link vertices form a 2-regular graph). Exactly one boundary name occurs twice, the other five once. All 720 t=10 examples have degree multiset (4,4,4,4,4,5,5), with a six-edge boundary path (checked as actual adjacency, not only degree multiset); the host union is a pentagonal bipyramid, and every boundary name occurs twice. The signs in path order are 001011 up to reversal and global complement. For example the ten triangles are 012,013,024,035,045,126,136,246,356,456, and chosen light edges 01,02,03,04,16,26,35,46,56. It is possible to make every remaining boundary edge heavy by adjoining a private page on it; the new two light spokes of each such page are private and its constraint imposes no restriction. This realizes the long rim, rather than merely proposing a formal clause.

The geometric significance: a pentagonal wheel and its reflected double are the first two compressed nonliteral six-name mechanisms. They are the first place the 3/6 load interaction genuinely matters; normalized arity-three does not need an additional signed-cubic theorem.

## Source-pinned cross-connections
* [October pants cuff counts and sheet bits](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/pants_boundary_holonomy_20261011b.md): local boundary compatibility is not the whole gluing record. Here the boundary walk supplies a lower bound on physical vertex count and remembers both shores.
* [October metagraph signed-curl port rigidity](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/metagraph_port_rigidity_20261023/PROOF.md): a scalar bucket or unsigned cyclic subset does not preserve the labeled cut. Here the same literal at opposite shores is a trivial clause, not a second name.
* [July Hamming-six common-sheet Lonely Runner toothpick bank THM-862](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/01-canon/theorems/THM-862-scale-three-hamming-six-decision.md): signed provider clauses have to be tested on physically possible realizations. The first duplicate boundary names here are likewise classified rather than assumed arbitrary.

## Reproducible census (JS, exact integers)
```js
const n=7,E=[],T=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
const ix=(a,b)=>E.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
 T.push({v:[a,b,c],e:[ix(a,b),ix(a,c),ix(b,c)]});
const Q=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
 Q.push([ix(a,b),ix(a,c),ix(a,d),ix(b,c),ix(b,d),ix(c,d)].reduce((s,i)=>s|1<<i,0));
let states=new Map([["1,0",[1n,0]]]);
for(let t=1;t<=11;t++){
 let next=new Map(),stat={t,states:states.size,nonauto:0,small:{}};
 for(const [m,L] of states.values()){
  let O=E.map(()=>[]),ids=[],es=0;
  for(let i=0;i<T.length;i++)if(m>>BigInt(i)&1n){
   ids.push(i);for(let f of T[i].e){es|=1<<f;O[f].push(i)}
  }
  let q=[ids[0]],C={[ids[0]]:0};
  for(let p=0;p<q.length;p++)for(let f of T[q[p]].e)if(L>>f&1){
   let j=O[f].find(i=>i!==q[p]);
   if(C[j]===undefined){C[j]=1-C[q[p]];q.push(j)}
  }
  if(q.length!==t)throw Error("not a tree");
  let B=O.map((x,i)=>[x,i]).filter(([x,i])=>x.length&&!(L>>i&1));
  if(B.some(([x])=>x.some(i=>C[i]!==C[x[0]])))continue;
  stat.nonauto++;
  if(B.length<=6){
   stat.small[B.length]=(stat.small[B.length]||0)+1;
   if(t===10){
    if(B.some(([x])=>x.length!==2))throw Error("multiplicity");
    let A=E.map(()=>[]).slice(0,n);
    for(let [x,i] of B){let[a,b]=E[i];A[a].push([b,C[x[0]]]);A[b].push([a,C[x[0]]]);}
    let u=A.findIndex(x=>x.length===1),p=-1,s="";
    while(true){let z=A[u].find(x=>x[0]!==p);if(!z)break;s+=z[1];[p,u]=[u,z[0]];if(s.length>6)throw Error("cycle");}
    let r=[...s].reverse().join(""),k=x=>x.replace(/[01]/g,y=>1-y);
    if([s,r,k(s),k(r)].sort()[0]!=="001011")throw Error("path");
   }
  }
  for(let i=0;i<E.length;i++)if(O[i].length===1)for(let j=0;j<T.length;j++)
   if(!(m>>BigInt(j)&1n)&&T[j].e.includes(i)&&!T[j].e.some(f=>L>>f&1)){
    let s=es;for(let f of T[j].e)s|=1<<f;
    if(Q.some(z=>(s&z)===z))continue;
    let u=m|1n<<BigInt(j),l=L|1<<i;next.set(u+","+l,[u,l]);
   }
 }
 console.log(stat);states=next;
}
```
