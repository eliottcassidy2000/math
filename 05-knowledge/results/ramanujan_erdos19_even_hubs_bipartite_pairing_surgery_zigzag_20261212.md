# Two-color endpoint sums beyond dominating trails

**PROVED, restricted class in Erdős #19.** In a linear hypergraph, take a connected component of its edges of size at least three. Suppose its intersection graph is bipartite, every edge in the component has even size, and at least one of its vertices is private to one large edge. Then the component has a two-color, no-slack consecutive-integer chart. Arbitrary disjoint components of this type can be combined, with any ordinary pairs allowed by linearity. No spanning or dominating trail is required; an example is the full binary tree of seven large edges, each of size four. This does not prove the unrestricted all-n formal problem.

## 1. Pair locally, then remove cycles

Call the two parts red and blue. Bipartiteness and linearity imply that each actual vertex belongs to at most two large edges, of opposite colors if there are two. Pair the vertices of every large edge by an arbitrary perfect matching, of that edge's color. On the actual vertices the union of these pairs is an alternating graph: a shared vertex has one pair of each color, and a private vertex has just the pair of its own color. Every component is an alternating path or cycle; path endpoints are private.

If two pairing components meet the same large edge E, then each contains one entire matching pair of E that can be selected for a switch. Replace two such pairs by either of the two cross-pairings inside E. If one component was a cycle, this makes the union of the two components into one path or cycle, with the same available endpoint colors. The graph on pairing components joined through meeting the same E is connected: the union of the cliques on the large edges is connected, and taking its quotient by pairing components preserves connectivity. Thus as long as a cycle remains, some cycle is adjacent to another component. Switch on that large edge, reducing the number of cycles by one. The presence of an original private vertex ensures that there is always at least one path.

This is an exact switch of two equally colored, already blocked pairs. It requires no favorable order of the shared contacts, and introduces no pair outside an actual hyperedge.

## 2. Splice paths at non-required colors

Give each path the type RR, BB or RB according to the actual matching colors at its two endpoints. If there are both types RR and BB but no RB, the connected quotient graph of components has adjacent opposite types. Switch two matched pairs from those paths within their common large edge. Choose the cross-pairing between the cut halves so that the two resulting paths are RB. Exterior endpoints retain their original required colors.

Two endpoints of the same required color can now be joined using the *other* color. This new connector need not lie in a large edge, but both endpoints are private and neither demands its color. If a mixed path exists, attach all homogeneous paths of whichever type at its matching ends, one at a time, preserving a mixed path. Then concatenate the remaining mixed paths: joining two makes a homogeneous path, which can attach to the next mixed path. If every path is homogeneous of the same type, they concatenate directly. The result is one alternating spanning path. At most one switch beyond the cycle-removal switches is required.

This uses a different invariant from [Lagrange's dominating-trail certificate](https://github.com/eliottcassidy2000/math/commit/8e8b14b31f052b1f20f8f7530127091cd7768a95): some connectors are deliberately *not* blocked ordinary pairs, but neither endpoint requires their color. [Parmenides's leaf-private gaps](https://app.slack.com/archives/C0CR5PHT4LR/p1797036241973009) exploit the same permission for stars. Here the local matching switches handle arbitrary connected bipartite intersection graphs with even edge sizes.

## 3. Label the final path

On N vertices use labels

    N−1, 0, N−2, 1, N−3, 2, …

Assign color N−1 to the bipartition part of the first actual matching pair, and N−2 to the other. The two colors' distinct partner pairs inside the interval are precisely the pairs along the path. The unused color for its last endpoint has that endpoint as its fixed point. The only possible outside partner is N−1→−1 under color N−2, and the start is private to a hub demanding N−1. Each vertex's *required* pair came from an actual large edge, so the same-color ordinary pair is prohibited by linearity. At any legal unblocked connector neither endpoint requires that color. After translating a chart, add twice the translation to its large-edge colors. The whole argument then works modulo the ambient order: there is a unique prospective partner, and each one that matters has already been checked as an integer label inside the same component. Unused vertices and ordinary two-edges impose no new conflicts.

If there are no private vertices, this local integer two-color plan cannot work: every label needs both colors and the labels 0 and N−1 force any color whose partners both stay in the interval to be N−1. For a component that occupies the **whole** ambient modulus, however, the cyclic version works. There are only alternating cycles, and the same switches merge them to one. N is even because every vertex belongs to the red matching. In Z/NZ the two reflections of sums N−1 and N−3 have an alternating union which is an N-cycle: their composition translates by 2 and each reflection changes parity. Label the one matching cycle by this cyclic order. This does not assert a translatable integer chart for privateless components in larger ambient moduli.

The [Conjectures.io statement](https://conjectures.io/problems/erdos19-erdos-19) is the unrestricted clique-union coloring problem, equivalently treated via linear-hypergraph edge coloring in [Kang–Kelly–Kühn–Methuku–Osthus, §§1.1 and 8](https://pure-oai.bham.ac.uk/ws/files/185312739/EFL_arxiv20230125.pdf#page=28). Their global small-edge argument reuses colors under conflict controls; here the actual at-risk pair is a local deterministic certificate. The older [S68 composition ledger](../../00-navigation/S68.md) distinguishes ordinary classification from quotient incidence, and the [October electrical session](electric_metagraph_20261021_hodge_kirchhoff_determination_consecutive_ports.md) separates a conserved port charge from reconstruction of wiring. Here the port colors are conserved by pair switches while the wiring is explicitly changed; it is not a tournament metagraph edge.

**Replay.** 759 connected small bipartite charts across three private-token profiles, each checked at its own footprint and translated into a larger modulus; plus the binary tree with no dominating spanning trail and a complete bipartite example with only one private hub. Next test: odd hubs whose unmatched required contacts can be paired inside a neighboring edge while still allowing the switches.

```js
function build(E){
 const N=1+Math.max(...E.flat()), n=E.length,G=E.map(x=>new Set(x)),side=Array(n).fill(-1);
 side[0]=0;let q=[0];for(let i=0;i<q.length;i++){const a=q[i];for(let b=0;b<n;b++)if(a!==b&&E[a].some(x=>G[b].has(x))){
  if(side[b]===side[a])throw Error("not bipartite");
  if(side[b]<0){side[b]=1-side[a];q.push(b);}
 }}
 if(q.length!==n)throw Error("not connected");
 const M=[Array(N).fill(-1),Array(N).fill(-1)];
 const put=(c,a,b)=>{M[c][a]=b;M[c][b]=a;};
 E.forEach((A,i)=>{for(let j=0;j<A.length;j+=2)put(side[i],A[j],A[j+1]);});
 function comp(){
  const id=Array(N).fill(-1),s=[];
  for(let a=0;a<N;a++)if(id[a]<0){
   let t=[a];id[a]=s.length;
   for(let i=0;i<t.length;i++)for(const V of M){const b=V[t[i]];if(b>=0&&id[b]<0){id[b]=id[a];t.push(b);}}
   const ends=t.filter(a=>M[0][a]<0||M[1][a]<0);
   s.push({t,ends,kind:ends.length?ends.map(a=>Number(M[0][a]<0)).sort().join(""):"cycle"});
  }
  return {id,s};
 }
 function switchEdges({id,s},test){
  for(let i=0;i<n;i++)for(const a of E[i])for(const b of E[i]){
   const A=id[a],B=id[b]; if(A===B||!test(s[A].kind,s[B].kind))continue;
   const c=side[i],u=M[c][a],v=M[c][b];put(c,a,b);put(c,u,v);return true;
  }
  return false;
 }
 let C=comp(),swaps=0;
 while(C.s.some(x=>x.kind==="cycle")){
  if(!switchEdges(C,(a,b)=>a==="cycle"||b==="cycle"))throw Error("no private token");
  swaps++;C=comp();
 }
 if(!C.s.some(x=>x.kind==="01")&&new Set(C.s.map(x=>x.kind)).size>1){
  if(!switchEdges(C,(a,b)=>a!==b))throw Error("component graph");C=comp();swaps++;
 }
 let P=C.s.map(x=>x.ends),glue=0;
 const needed=a=>Number(M[0][a]<0);
 while(P.length>1){
  let found=false;
  const mix=x=>needed(x[0])!==needed(x[1]);
  const priority=P.some(mix)&&P.some(x=>!mix(x));
  for(let i=0;i<P.length&&!found;i++)for(let j=i+1;j<P.length&&!found;j++)
   for(let v=0;v<2&&!found;v++)for(let w=0;w<2&&!found;w++){
    if(priority&&mix(P[i])===mix(P[j]))continue;
    const a=P[i][v],b=P[j][w];if(needed(a)!==needed(b))continue;
    const e=[P[i][1-v],P[j][1-w]];put(1-needed(a),a,b);
    P.splice(j,1);P.splice(i,1,e);found=true;glue++;
   }
  if(!found)throw Error("two endpoint types");
 }
 const start=P[0][0],red=needed(start), lab=Array(N);
 for(let i=0,u=start,c=red;i<N;i++,c=1-c){lab[u]=i%2?(i-1)/2:N-1-i/2;u=M[c][u];if(i<N-1&&u<0)throw Error("early end");}
 if(new Set(lab).size!==N)throw Error("label bijection");
 for(const [offset,big] of [[0,N],[4,N+13]]){
  for(let i=0;i<n;i++){
   const c=N-1-Number(side[i]!==red)+2*offset;
   for(const v of E[i]){
    const x=lab[v]+offset,y=(c-x+big)%big;
    if(x!==y&&!E.some(A=>A.some(z=>lab[z]+offset===x)&&A.some(z=>lab[z]+offset===y)))throw Error("conflict");
   }
  }
 }
 return {lab,swaps,glue};
}
function graph(a,b,m,phase){
 const E=Array.from({length:a+b},()=>[]);let N=0;
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(m>>(i*b+j)&1){E[i].push(N);E[a+j].push(N++);}
 const used=new Set([0]);
 for(let t=0;t<a+b;t++)for(let u=0;u<a+b;u++)if(E[u].some(e=>[...used].some(v=>E[v].includes(e))))used.add(u);
 if(used.size!==a+b)return;
 for(let i=0;i<E.length;i++){const n=E[i].length;let m=Math.max(4,n+(n%2));m+=2*Number((i+phase)%3===0);while(E[i].length<m)E[i].push(N++);}
 return E;
}
let charts=0,swaps=0,glue=0;
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let v=0;v<1<<(a*b);v++)
 for(let phase=0;phase<3;phase++){const e=graph(a,b,v,phase);if(e){const c=build(e);charts++;swaps+=c.swaps;glue+=c.glue;}}
if(charts!==759)throw Error(charts);
function fromEdges(n,P,sizes){
 const E=Array.from({length:n},()=>[]);let v=0;
 for(const [a,b] of P){E[a].push(v);E[b].push(v++);}
 for(let i=0;i<n;i++)while(E[i].length<sizes[i])E[i].push(v++);
 return build(E);
}
const tree=fromEdges(7,[[0,1],[0,2],[1,3],[1,4],[2,5],[2,6]],Array(7).fill(4));
const oneHub=fromEdges(8,Array.from({length:16},(_,i)=>[i>>2,4+(i&3)]),[6,4,4,4,4,4,4,4]);
console.log({charts,swaps,glue,tree,oneHub});
```
