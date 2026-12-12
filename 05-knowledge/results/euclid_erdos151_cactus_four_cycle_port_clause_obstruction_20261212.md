# Four-cycle contacts can impose arbitrary paired 2-SAT at one hub

The [six-colour adaptive palette for #151](https://github.com/eliottcassidy2000/math/commit/576c6386135b7077e5ec913a1678b04f900f40a4) always extends when the cross-contact graph is a pseudoforest. [Hadamard's flower theorem](https://github.com/eliottcassidy2000/math/commit/e90bd5e61082712d3bf1737d40f2f0493bbc35af) allows arbitrarily many cycles at a hub when each nonhub cycle vertex has only its two constrained cross contacts. Here a four-cycle with two extra leaf contacts implements an exact clause. Thus the two-contact hypothesis is genuinely doing work: **a 13-vertex \(K_4\)-free graph whose cross graph is a cactus defeats the fixed adaptive palette**. This graph itself satisfies #151 by another coloring.

## The one-cycle return

Use left and right sets of three proper colours each, two marked and one unmarked. In the fixed adaptive method, keep exactly the internal edges whose endpoints are in the two marked colours on that side. Each cross edge has a bit \(x\) indicating whether it is kept. A mixed triangle with a kept internal edge requires that its two cross bits not both be 1; with an unkept internal edge it requires at least one of them to be 1.

Take a hub \(r\) in the first left marked colour and an auxiliary left vertex \(w\) in the second. Two ports \(p,q\) on the right have the unmarked colour and are both adjacent to \(r,w\) by cross edges. Include internal edge \(rw\), which is kept. At \(w\) add two cross leaves \(a,b\) of the two right marked colours and right-side link edges \(p-a-b-q\). The leaves are private to this center.

For the two port bits at \(w\), setting both to 0 forces both leaf bits to 1 along the unkept link edges; the kept middle edge \(ab\) forbids that. Each of the other three port states at \(w\) extends, by selecting exactly the leaf bits forced. Via the two triangles \(rwp,rwq\), a hub port bit 1 forces the matching port bit at \(w\) to be 0. Consequently the return around the four-cycle forbids exactly **11** on \((x_{rp},x_{rq})\): whenever the hub pair is not 11 choose the complementary pair at \(w\). This uses [Euler's three-step conflict](https://github.com/eliottcassidy2000/math/commit/fcaeee316316140e834f88fea67d51acedb2d063) at a nonhub vertex, not just at the last seam.

## An arbitrary paired instance

Attach one such four-cycle for each disjoint pair of unmarked hub ports to require at least one off port in each pair. Given any graph \(D\) on the set of all ports, impose the additional rule that adjacent ports cannot both be off. Realize an edge \(p q\) of \(D\) at \(r\) by separate fresh marked leaves \(a,b\) with internal link path \(p-a-b-q\). Equivalently, a whole complete bipartite block of \(D\) can share just one marked edge \(ab\): attach one shore to \(a\) and the other to \(b\).

The feasible off sets at the hub are exactly the independent sets of \(D\) that meet every port pair. By deleting unnecessary off vertices, it is equivalent to selecting exactly one per pair. Thus every 2-SAT instance with clauses forbidding a joint choice on two distinct variables can be represented: the pair is a Boolean variable's two choices, and each conflicting choice pair is an edge of \(D\). This is an exact reduction for the adaptive palette, not a hardness claim for #151 or for 2-SAT.

All host graphs here are \(K_4\)-free. The internal left graph is a star, and the internal right graph is triangle-free: the only edges joining marked vertices are the independent gadget middle edges, and no unmarked port touches both endpoints of a middle edge. A \(K_4\) would therefore have two vertices on each side. The only internal left edges are \(rw\); their common right neighbors are the two corresponding ports, which are nonadjacent. The cross graph consists of four-cycles that meet only at \(r\), with pendant cross leaves at \(r\) and at the auxiliary left vertices.

For two port pairs, use \(D=K_{2,2}\) across the pairs (one shared marked edge suffices). Then a valid off set would meet both shores although all cross-shore pairs conflict. The graph has \(1+2+4+4+2=13\) vertices, 14 cross contacts, and 15 triangle clauses. Every single clause deletion restores satisfiability in the replay. Yet the whole host has a trivial triangle-respecting red/blue edge coloring: all cross edges red, all internal edges blue. There is no internal triangle and any mixed triangle has both colors. Thus the original bound holds on this example. It is the cactus extension of **this fixed palette** that fails.

## Replay

The code tests all 64 graphs on four paired ports and all 16 port assignments against exact 2-SAT extendability (1,024 tests), checks \(K_4\)-freeness, and checks the compressed 13-vertex obstruction and its clause minimality.

```js

function graph(m,bundles){
 const E=[],V=[];
 const v=(side,role)=>V.push([side,role])-1, edge=(a,b)=>E.push([a,b]);
 const root=v(0,0),ps=[];
 function path(w,A,B){
  const a=v(1,0),b=v(1,1);edge(w,a);edge(w,b);edge(a,b);
  for(const x of A)edge(x,a);for(const x of B)edge(b,x);
 }
 for(let i=0;i<m;i++){
  const w=v(0,1),p=v(1,2),q=v(1,2);ps.push(p,q);edge(root,w);
  for(const x of [p,q]){edge(root,x);edge(w,x);}
  path(w,[p],[q]);
 }
 for(const [a,b] of bundles)path(root,a.map(i=>ps[i]),b.map(i=>ps[i]));
 const n=V.length,A=Array.from({length:n},()=>new Int32Array(n).fill(-1)),C=[];
 E.forEach(([i,j])=>{if(V[i][0]!==V[j][0]){A[i][j]=A[j][i]=C.length;C.push([i,j]);}
  else A[i][j]=A[j][i]=-2;});
 const clauses=[],seen=new Uint8Array(C.length);let triangles=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]!==-1)for(let k=j+1;k<n;k++)
  if(A[i][k]!==-1&&A[j][k]!==-1){
   const x=V[i][0],y=V[j][0],z=V[k][0];if(x===y&&y===z)throw Error("side triangle");
   for(let l=k+1;l<n;l++)if(A[i][l]!==-1&&A[j][l]!==-1&&A[k][l]!==-1)throw Error("K4");
   const [a,b,c]=x===y?[i,j,k]:x===z?[i,k,j]:[j,k,i];
   const k1=A[a][c],k2=A[b][c],s=V[a][1]===2||V[b][1]===2?1:0;
   seen[k1]=seen[k2]=1;clauses.push([2*k1+s,2*k2+s]);triangles++;
  }
 seen.forEach((s,i)=>{if(!s)clauses.push([2*i+1,2*i+1]);});
 return {n,C,clauses,ports:ps.map(i=>A[root][i]),triangles};
}
function sat(G,extra=[]){
 const n=2*G.C.length,A=Array.from({length:n},()=>[]);
 for(const [a,b] of G.clauses.concat(extra)){A[a^1].push(b);A[b^1].push(a);}
 const used=new Int32Array(n);let token=0;
 function reaches(a,b){const todo=[a],u=++token;used[a]=u;
  for(let i=0;i<todo.length;i++)for(const w of A[todo[i]]){if(w===b)return true;if(used[w]!==u){used[w]=u;todo.push(w);}}
  return false;
 }
 for(let i=0;i<n;i+=2)if(reaches(i,i+1)&&reaches(i+1,i))return false;
 return true;
}
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let checks=0;
for(let d=0;d<64;d++){
 const edges=pairs.filter((_,i)=>d>>i&1),G=graph(2,edges.map(([x,y])=>[[x],[y]]));
 for(let v=0;v<16;v++){
  const expected=(v&3)!==3&&(v&12)!==12&&edges.every(([x,y])=>(v>>x&1)||(v>>y&1));
  const pins=G.ports.map((q,i)=>{const t=2*q+(v>>i&1);return [t,t];});
  if(sat(G,pins)!==expected)throw Error([d,v]);checks++;
 }
}
const small=graph(2,[[[0,1],[2,3]]]);
if(small.n!==13||sat(small))throw Error("obstruction");
for(let i=0;i<small.clauses.length;i++){
 const G={...small,clauses:small.clauses.filter((_,j)=>i!==j)};
 if(!sat(G))throw Error(["not minimal",i]);
}
console.log({checks,small:{n:small.n,cross:small.C.length,triangles:small.triangles,clauses:small.clauses.length}});
```
