# Erdős #151: exact six-site nested-star veto grammar

Dec 22, 2026. Extends [the five-site nested-star lemma](https://github.com/eliottcassidy2000/math/commit/f4a6c57b084a3bfa0210a8b7ec0b2a52930d3187) and [the seven-site forest veto](https://github.com/eliottcassidy2000/math/commit/d48001efbef73ea640d22a6598f8fd1ef49abe43). A frozen link is a triangle-free graph H with fixed edge colors, admitting at least one legal vertex word (no edge has both ends equal to its frozen color). A veto is an independent marked set of size two or three on which neither constant word extends. All statements below apply to this *nested exterior star*, not to an arbitrary center link without preserving the exterior colors.

## Complete first cyclic obstruction census

On six labeled sites, exhaust all 5,789 triangle-free graphs and all 294,987 legal graph/color menus. Exactly 4,080 menus have a veto, and **every such H is bipartite**. The marked possibilities are exactly as follows:

- Pair veto: all six sites form one strongly connected component in the directed inequality gauge of a proper bipartite coloring. The graph has shores 3+3; its absent cross-edges are a nonempty matching. Every absent cross-edge is a veto pair. Depending on edge count 6,7,8, there are 3,2,1 pair vetoes respectively, on 120,1,080,2,160 menus. The gauge may have two directed 4-cycles sharing an arc; it need not itself contain a directed Hamiltonian cycle. Total 4,680 marked pair vetoes.
- Triple veto without any pair veto: H is a four-cycle with two leaves both attached to the *same* cycle vertex. The four-cycle is directed in the gauge and one leaf enters the attachment while the other leaves it. The unique veto triple consists of the two leaves and the cycle vertex opposite the attachment. Exactly 720 graph/color menus, each with one such triple.

There are no other vetoes. In particular two disjoint veto sets can occur ONLY in the first type, and both must be pairs. There are exactly 1,440 unordered disjoint-veto pairs among the menus, on 1,200 menus.

The pair classification has a direct gauge explanation. A two-site veto means the marked opposite-side sites must be mutually reachable. An SCC on at most five vertices of a triangle-free bipartite graph cannot contain independent opposite-side vertices: on four sites it must be a complete 2-by-2 and on five a complete 2-by-3 (each vertex needs two incident directed edges within it). Thus the SCC uses all six, with both shores size three, since a 2+4 SCC would again be complete. Every row and column has degree at least two, so missing edges are a matching. Conversely mutual reachability forces a common gauge bit, which rules out both constant words on every absent cross-edge. In the pendant type, the chain from the entering leaf via the directed square to the outgoing leaf forbids a constant on all three marked sites regardless of phase; neither leaf and the opposite node form a mutually reachable pair.

The following complete bitset census certifies the exhaustion, including nonbipartite graphs, without a genericity or graph-isomorphism assumption. A 64-bit word encodes the full set of legal six-bit assignments. Each frozen edge masks out exactly its violating words and the intersection is exact.
```js
const n=6,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const all=(1n<<64n)-1n,pop=x=>{let z=0;while(x){x&=x-1;z++}return z};
let A=E.map(([i,j])=>[0,1].map(c=>{let z=all;for(let s=0;s<64;s++)
 if((s>>i&1)==c&&(s>>j&1)==c)z^=1n<<BigInt(s);return z}));
let C=Array.from({length:64},(_,p)=>{let z=0n;for(let s=0;s<64;s++)
 if(!(s&p)||(s&p)==p)z|=1n<<BigInt(s);return z});
let counts={},graphs=0,menus=0,markedPairs=0,markedTriples=0,disjoint=0,doubleMenus=0;
for(let g=0;g<1<<15;g++){
 let es=[],adj=Array(6).fill(0);
 for(let i=0;i<15;i++)if(g>>i&1){es.push(i);let [a,b]=E[i];adj[a]|=1<<b;adj[b]|=1<<a}
 if(es.some(i=>{let [a,b]=E[i];return adj[a]&adj[b]}))continue;
 graphs++;let col=Array(6).fill(-1),bip=true;
 for(let i=0;i<6;i++)if(col[i]<0){col[i]=0;let q=[i];
  for(let j=0;j<q.length;j++)for(let k=0;k<6;k++)if(adj[q[j]]>>k&1){
   if(col[k]<0){col[k]=1-col[q[j]];q.push(k)}else if(col[k]==col[q[j]])bip=false}}
 let P=[];for(let p=1;p<64;p++)if(pop(p)>=2&&pop(p)<=3&&!es.some(i=>{
  let [a,b]=E[i];return(p>>a&1)&&(p>>b&1)}))P.push(p);
 for(let f=0;f<1<<es.length;f++){
  let l=all;for(let i=0;i<es.length;i++)l&=A[es[i]][f>>i&1];
  if(!l)continue;menus++;let bad=P.filter(p=>!(C[p]&l));if(!bad.length)continue;
  if(!bip)throw Error("nonbip");
  let key=[es.length,bad.filter(p=>pop(p)==2).length,bad.filter(p=>pop(p)==3).length].join("/");
  counts[key]=(counts[key]||0)+1;
  let reach=Array.from({length:6},(_,i)=>1<<i);
  for(let j=0;j<es.length;j++){let[a,b]=E[es[j]];
   if((f>>j&1)===col[b])reach[a]|=1<<b;else reach[b]|=1<<a}
  for(let k=0;k<6;k++)for(let i=0;i<6;i++)if(reach[i]>>k&1)reach[i]|=reach[k];
  for(let p of bad){
   if(pop(p)==2){if(reach.some(z=>z!==63))throw Error("pair SCC");markedPairs++}
   else{let V=Array.from({length:6},(_,i)=>i),L=V.filter(i=>pop(adj[i])===1),h=V.find(i=>pop(adj[i])===4);
    if(L.length!==2||h===undefined||L.some(v=>adj[v]!==1<<h)||L.some(v=>!(p>>v&1)))throw Error("leaves");
    let a=V.find(i=>(p>>i&1)&&!L.includes(i));
    if(adj[h]>>a&1||a===h||pop(adj[a])!==2)throw Error("opposite");
    markedTriples++}
  }
  let d=0;for(let i=0;i<bad.length;i++)for(let j=i+1;j<bad.length;j++)if(!(bad[i]&bad[j])){
   if(pop(bad[i])!==2||pop(bad[j])!==2)throw Error("disjoint triple");d++}
  if(d)doubleMenus++;disjoint+=d;
 }
}
console.log({graphs,menus,counts,markedPairs,markedTriples,disjoint,doubleMenus});
```

## Physical consequence at degree nine

In the chordless-cycle setting of the above sources, choose a minority port site c at a center v, and set S_v=N_ext(c) cap N_ext(v). The set S_v is independent by K4-freeness. A legal constant word in H=G[N_ext(c)] on S_v recolors the exterior star at c without breaking any exterior triangle; the proper spoke word at v or its complement then flips just the minority to make the center rail constant, and the remaining cycle propagates. In the three-site rail case the prior degree-nine argument guarantees |S_v|<=3 unless the port is already flattenable by proper link components.

Consequently if c has exactly six exterior neighbors, every *nonbipartite* H allows this repair. Even in bipartite H only the named pair-SCC and pendant-triple types above can veto it. A further simultaneous geometric test is available: if the same page c is a possible minority (or chosen member of an opposite two-page pair) at BOTH adjacent cycle centers v,w, then S_v and S_w are disjoint, because any exterior z in their intersection makes the K4 on c,z,v,w. When both S sizes are at most three and at least one has size three, the census proves that at least one of the two star choices succeeds. If both sizes are two, simultaneous failure forces the all-six SCC with missing matching and both mark pairs in that matching. This narrows the low-incidence cyclic nested repair still requiring work. At most five exterior star changes suffice in the six-site case: the old nonconstant port and its full complement are both nonconstant, so any legal constant word differs in fewer than six positions.

## Archive roots
- [March S71e complementary directed-cycle pairs](https://github.com/eliottcassidy2000/math/commit/22cf23b85d54b2c9e23c52cb2b9cd1f1120e2946): named disjoint supports, not just the number of cycles, govern the coefficient obstruction. Here two disjoint marked vetoes are the decisive physical test.
- [July S75 prism/six-cycle antipodal pairing](https://github.com/eliottcassidy2000/math/commit/af04a5cf879948174f1a06aa2a00eb20547ed40c): the antipodal pair is precisely the missing matched cross-edge in the first cyclic obstruction, and extra parent chords can delete such vetoes.
- [Pendant two-terminal read credit](https://github.com/eliottcassidy2000/math/commit/81b132c92a737c63c71d8c59f429427a00e9524c): pendant constraints can survive the core contraction as a named attachment, just as the two opposed leaf arcs plus square produce the sole six-site triple failure.

This does not prove unrestricted #151, nor cover all seven-site nested stars. It converts a substantial class of exterior vetoes to a finite named structural frontier.
