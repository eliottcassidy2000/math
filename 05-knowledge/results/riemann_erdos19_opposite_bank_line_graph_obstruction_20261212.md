# Even opposite-bank borrowing cannot always repair a two-color cyclic chart

[Hadamard's PG(2,3) example](https://github.com/eliottcassidy2000/math/commit/1b87c82e939d05e6a4dd3bf37b99e229f720fe49) shows that opposite-bank borrowing strictly enlarges the class of cyclic reflection charts. But it is not universal: a connected **62-site** privateless bipartite core has no two-color endpoint-sum chart even when *all* such borrowing is allowed.

The statement is about the fixed endpoint-sum model for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19). It is not a lower bound for other hypergraph colorings or charts with more than two large-edge colors. It strengthens the earlier [bridge obstruction](https://github.com/eliottcassidy2000/math/commit/27a2d13480e2789b0d4360f41a363ffb854273c6) by using a different core and not requiring bank-specific mates.

## 1. Exact full-modulus reformulation in a line graph

Let G be the connected bipartite hub intersection graph, simple, with all degrees at least three. There are no private vertices. Actual sites are the edges of G, N=|E(G)|, all labeled by Z/NZ. Every pair of actual sites not jointly in a hub is ordinary. The two distinct bank colors are c,d; every site needs both.

For two distinct labels x,y the pair is already covered if their G-edges meet in either bank. Thus the nonloop edges of the two reflections x→c−x and x→d−x may be embedded anywhere in the line graph L(G). There is no longer a color restriction on which hub supplies such an adjacency. At a fixed point there is no ordinary self-pair.

Equivalently, for some proper divisor g=gcd(c−d,N) of N and q=N/g, partition the vertices of L(G) into

    s paths on q vertices each and (g−s)/2 cycles on 2q vertices each,

where s=1 if g is odd, and s∈{0,2} if g is even. This is exact: the reflection-residue rule r→c−r mod g has this many fixed cosets, yielding paths, and pairs the remaining cosets to yield alternating cycles. Conversely choose c=0 for the fixed-coset case and c=1 for the no-fixed case, with d=c+g, and assign the cyclic labels along the desired paths and cycles. Extra edges of the line graph do not matter, so these subgraphs need not be induced.

In particular at N=2p for p an odd prime the only possibilities are a spanning path, a spanning cycle, two paths on p vertices, or one two-vertex path and (p−1)/2 four-vertex cycles. This is about path existence in a line graph, not a Chan–Pak count of paths in a tournament.

## 2. A bottleneck for each of the arithmetic alternatives

Take five disjoint bipartite blocks: one Heawood graph and four copies of K_(3,3). The Heawood block is given explicitly by point i adjacent to lines i,i+1,i+3 mod 7. Add a new central red hub, with one bridge to a blue hub in each block. This is simple, connected, and has minimum degree three. Its number of graph edges is 21+4·9+5=62=2·31.

**No spanning path, spanning cycle, or cover by two paths.** Each pendant block's internal edges form a nonempty set of line-graph vertices with exactly one possible exit vertex, the corresponding bridge edge. Any path meeting the block has an endpoint within it: if it starts and ends outside, entering and leaving would revisit the exit vertex. This remains true if a path is entirely in the block. A spanning cover therefore needs at least five endpoints, so at least three paths. A spanning cycle would yield a spanning path by deleting an edge, and is excluded as well.

**No cover by one two-vertex path and four-cycles.** Every four-cycle in the line graph of a simple bipartite graph either comes from an actual graph four-cycle, or all four graph edges meet in a single hub. Indeed write the four consecutive shared hubs in order. If no consecutive shared hubs agree, the edges make a closed trail of four distinct graph edges, hence a four-cycle. If consecutive hubs agree, three consecutive edges share a hub. The fourth edge, unless also incident to that hub, would join the other endpoints of the first and third edges, which are in the same bank. That is impossible.

In the Heawood block all but the three edges at its chosen bridge endpoint retain degree-three hubs at both ends. None of those 18 edges lies in a graph four-cycle: within the block the six ordered nonzero differences of {0,1,3} are distinct mod 7, and a cycle cannot cross the bridge. Neither can any of these 18 edges lie in a four-edge star, because its two endpoints have degree three. Thus at least 18 of the sites lie in no line-graph four-cycle, far more than the two sites in the only available path. This excludes the final modular possibility.

The two separate obstructions work together: five pendant blocks force the long-path obstruction, and just one girth-six cubic block forces the short-cycle obstruction. No global girth condition is needed.

## Replay and archive inputs

The replay checks all 1,891 unordered distinct reflection-sum pairs at N=62, the five single exits in the line graph, and the 18 sites in no four-cycle.

* [Discrete toric fiber tax](https://github.com/eliottcassidy2000/math/commit/6c0167f5e07271d83fe9dcbb5401011f2f795ac4) suggested using the prime factorization of the actual footprint instead of treating the orbit size as tunable.
* [The 24-cell and permutohedron comparison](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b7715dc11f008d4309837e) suggested relocating the adjacency test from marked hubs to the graph of actual incidences.
* [Signed Pollock union-find](https://github.com/eliottcassidy2000/math/commit/61d3d3936f08b4baed85437a7e4b878db6ce7cb2) suggested checking both a separator and an independent short-cycle test instead of counting connected components only.

```js
const E=[],B=[],blocks=[];
for(let b=0;b<5;b++){
 const S=[];
 for(let i=0;i<(b?3:7);i++)for(const j of b?[0,1,2]:[i,(i+1)%7,(i+3)%7]){
  S.push(E.length);E.push(["r"+b+":"+i,"s"+b+":"+j]);
 }
 blocks.push(S);B.push(E.length);E.push(["h","s"+b+":0"]);
}
const N=E.length,adj=(a,b)=>E[a][0]===E[b][0]||E[a][1]===E[b][1];
if(N!==62)throw Error(N);
for(let i=0;i<5;i++){
 const C=new Set(blocks[i]);
 for(const a of C)for(let b=0;b<N;b++)if(!C.has(b)&&adj(a,b)&&b!==B[i])throw Error("not pendant");
}
const H=[];
for(const a of blocks[0]){
 let good=true;
 for(let b=0;b<N;b++)if(b!==a&&adj(a,b))
 for(let c=0;c<N;c++)if(c!==a&&c!==b&&adj(b,c))
 for(let d=0;d<N;d++)if(d!==a&&d!==b&&d!==c&&adj(c,d)&&adj(d,a))good=false;
 if(good)H.push(a);
}
if(H.length!==18)throw Error("four-cycle count");
const Types=new Set();
for(let c=0;c<N;c++)for(let d=0;d<c;d++){
 const Q=[],vis=new Set();
 for(let a=0;a<N;a++)if(!vis.has(a)){
  const O=[a];vis.add(a);let fix=0;
  for(let i=0;i<O.length;i++)for(const j of [c,d]){
   const x=(j-O[i]+N)%N;
   if(x===O[i])fix++;
   if(!vis.has(x)){O.push(x);vis.add(x);}
  }
  Q.push((fix?"P":"C")+O.length);
 }
 Types.add(Q.sort().join("/"));
}
if(Types.size!==4||!["P62","C62","P31/P31",Array(15).fill("C4").concat("P2").join("/")].every(x=>Types.has(x)))throw Error([...Types]);
console.log([N,blocks.map(A=>A.length),H.length,(N-1)*N/2]);
```
