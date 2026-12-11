# Triangle-only carrier hardness at five flags

[Shannon's triangle-block theorem](https://github.com/eliottcassidy2000/math/commit/8d2d0f1a503750c3c327c41c3f312c56ca5ef007) makes three flags and proper blocks of size at most three tractable. [Four-vertex blocks](https://github.com/eliottcassidy2000/math/commit/1873adbd380bad081bd8b7f6fd2c346a8c80615f) already make three flags APX-hard. Here the number of vertices per block stays at three: with **five** flags the problem is APX-complete even if each nontrivial proper block is a triangle with one forced side. This leaves the four-flag triangle-only case between the stated results.

## The physical carrier construction

Start from an instance G of [degree-three minimum vertex cover](https://www.sciencedirect.com/science/article/pii/S0304397598001583), with n vertices, m edges, c connected components, and isolated vertices deleted. Create a separate pair of carrier vertices L_v,R_v for each v, and call its side the optional edge o_v. At every v arbitrarily number the incident edges i=0,1,2 as far as needed.

Each original edge vw is replaced in the physical board by a cable of six optional edges on seven carrier vertices \(s_0,\ldots,s_6\). The five internal vertices are private to this cable. At endpoint v use L_v as s_0 for slots i=0,1, and R_v for slot i=2; use the analogous rule for s_6 at w. Let the first and last cable edges be its endpoint optional ports. The following triangles are requirements:
* At v use \((L_v,R_v,s_1)\), with the optional edges o_v and the first port. Give it flag i+1, i.e. 1,2,3. At w use the analogous triangle with s_5 and the last port.
* On the cable use the five successive triples \((s_j,s_{j+1},s_{j+2})\) for j=0,...,4, whose consecutive cable edges are the optional sides. At each endpoint use flag 4 if its slot is 0 or 2 and flag 5 if the slot is 1. This sets the flags of the first and last cable triangles.
* Give the three interior cable triangles distinct flags 1,2,3. Choose the first of these different from the endpoint triangle flag at v, and the last different from the endpoint triangle flag at w. A permutation with these two exclusions always exists.

Every triangle has its third side forced by a size-two block immediately below it. The omitted vertices are singletons in these flags until the final global level. The forced sides are different edges, and none is optional: inside a cable each is a two-step chord, and at a core it joins the port vertex to the unselected core endpoint. This accounts for seven forced edges per cable.

Within a flag the triangles are disjoint. The three core triangles at v use distinct flags, and the first cable triangles sharing L_v use flags 4 and 5, while the optional third one is at R_v. Inside a cable, the three interior flags differ, and the two outer triangles have disjoint vertex sets even if they have the same flag. The only possible overlap of an interior cable triangle with a core triangle is at its own nearby port, protected by the stated exclusions. Thus these requirements really are partitions, not a general list of arbitrarily crossing triangles. Assign five distinct primes and exponents 0,1,2 from the lower, upper, and final partitions as in the three-flag construction; the complete graph with these weights realizes the flags exactly.

## Exact optimum and approximation transfer

Besides the forced edges, each triangle requires at least one of its two optional sides. The conflict graph for choosing the optional sides to **keep** is the graph in which these pairs are its edges. By construction, it is G with every edge replaced by a path of length seven: six internal vertices representing the cable options, between its two core options. Thus keeping a valid optional set is precisely taking a vertex cover of this subdivided graph.

A length-seven path needs three internal vertices when at least one endpoint is chosen, and four when neither is chosen. This gives optimal optional cost \(3m+\tau(G)\), by adding one old endpoint for each uncovered old edge if necessary. All triangles now connect within their original component, and c−1 other edges are necessary and sufficient to connect the board. Hence the exact carrier optimum is
\[
 10m+c-1+\tau(G).
\]
As in the [four-vertex APX proof](https://github.com/eliottcassidy2000/math/commit/1873adbd380bad081bd8b7f6fd2c346a8c80615f), a feasible carrier of size C recovers a cover of G of size at most \(C-10m-c+1\). Its additive error is no larger than the carrier's. Since n≤2m and \(\tau(G)\ge m/3\), the target optimum is at most \(37\tau(G)\), an L-reduction. Membership in APX follows by the union of five flag trees. This proves the claimed optimization and decision hardness without allowing any proper block larger than a triangle.

## Replay

The replay constructs all the local flag blocks on 558 labeled non-isolated at-most-cubic graphs through five vertices and checks the disjoint blocks, forced/optional separation, and exact cable cost.

~~~js
const pop=n=>n.toString(2).replaceAll('0','').length;
const key=(u,v)=>[u,v].sort((a,b)=>a-b).join(',');
let cases=0,physicalTriangles=0;
for(let n=2;n<=5;n++){
 const all=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)all.push([i,j]);
 for(let mask=1;mask<2**all.length;mask++){
  const E=all.filter((_,i)=>mask>>i&1),D=Array(n).fill(0);
  for(let [u,v] of E){D[u]++;D[v]++;}
  if(D.some(x=>x===0||x>3))continue;
  const C=[],optional=new Set,forced=new Set,T=[];
  const id=(u,v)=>{const x=key(u,v);optional.add(x);return x;};
  const tri=(a,b,c,f,e1,e2)=>{const side=[key(a,b),key(a,c),key(b,c)].find(e=>e!==e1&&e!==e2);
   if(!side||forced.has(side)||optional.has(side))throw Error('side collision');
   forced.add(side);T.push({v:[a,b,c],f,e1,e2,side});};
  const r=Array(n).fill(0);
  let k=2*n;
  for(let v=0;v<n;v++)C[v]=id(2*v,2*v+1);
  for(let [u,v] of E){
   const i=r[u]++,j=r[v]++,l=2*u+(i===2?1:0),h=2*v+(j===2?1:0),s=[l,k++,k++,k++,k++,k++,h];
   const W=s.slice(0,6).map((a,i)=>id(a,s[i+1]));
   tri(2*u,2*u+1,s[1],i,C[u],W[0]);
   tri(2*v,2*v+1,s[5],j,C[v],W[5]);
   const p=[0,1,2].flatMap(a=>[0,1,2].filter(b=>a!==b).map(b=>[a,b,3-a-b])).find(x=>x[0]!==i&&x[2]!==j);
   const z=[3+(i===1),...p,3+(j===1)];
   for(let a=0;a<5;a++)tri(s[a],s[a+1],s[a+2],z[a],W[a],W[a+1]);
  }
  for(let t of T)if(optional.has(t.side))throw Error('forced optional overlap');
  for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(T[i].f===T[j].f&&T[i].v.some(x=>T[j].v.includes(x)))throw Error('flag overlap');
  if(T.length!==7*E.length||optional.size!==n+6*E.length)throw Error('size mismatch');
  cases++;physicalTriangles+=T.length;
 }
}
for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 let best=7;
 for(let x=0;x<64;x++){
   const s=[a,...Array.from({length:6},(_,i)=>x>>i&1),b];
   if(s.slice(1).every((v,i)=>v||s[i]))best=Math.min(best,pop(x));
 }
 if(best!==3+(!a&&!b))throw Error('odd path offset');
}
console.log({cases,physicalTriangles});
~~~
