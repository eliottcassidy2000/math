# Minimum signed fork route repair is NP-complete even for high-girth pairs of star forests

[Cauchy's two-forest obstruction](https://github.com/eliottcassidy2000/math/commit/49e245d849334dd2eeb14199c273cb23bbdc7fcf) shows that large girth and local acyclicity do not guarantee consistency of two forks. The next optimization problem is to free as few routes as possible. In the abstract signed two-fork model, that problem is computationally hard even when both sign graphs are star forests and their union has any prescribed fixed girth. The reduction preserves the optimum exactly. It concerns abstract route freeing for the fixed palette, not the cost of physical palette switches or the unrestricted Erdős #151 inequality.

## Exact reduction

There is one Boolean variable per route. A positive fork edge uv requires x_u OR x_v; a negative edge requires NOT x_u OR NOT x_v. Freeing a route allows ON at both ends, so removes its variable and its incident clauses. Conversely, in a feasible repaired instance any non-freed route can be set ON at exactly one end, since more ON values at an end never hurt its cover requirement. Thus the repair number is exactly the minimum number of variables whose deletion makes the formula satisfiable.

Start with any simple graph G and its vertex-cover problem. Build H by adding one new vertex w_e at each edge e=uv and joining it to u and v, keeping uv. The minimum number of vertices whose deletion makes H bipartite equals the vertex-cover number of G:
- A vertex cover of G kills all original edges, and each private vertex then has at most one neighbor.
- Every deletion that makes H bipartite meets each triangle (u,v,w_e). Replace each deleted w_e with either u or v. The resulting original vertices cover G and are no more numerous.

Give each edge of H one clause of each sign. Two opposite clauses on the same pair require its endpoints to differ, so variable deletion at this stage is exactly the bipartite deletion problem on H.

Now pick an odd L>=3. Replace each old clause with its own length-L path on fresh variables, with signs alternating and the end signs matching the old sign. A length-three positive path has clauses (u OR a), (NOT a OR NOT b), (b OR v); it extends from its endpoints exactly when u OR v does. Color exchange gives the negative version, and replacing any one edge with this gadget iterates it to any odd L. An open signed path always extends from its one prescribed endpoint, by working outward and setting each new variable to satisfy its current clause.

Any deletion set before stretching can be used unchanged after stretching: cut paths have open components and intact paths implement the old clauses. In the opposite direction, if a repair deletes an internal variable, charge it to one endpoint of that old clause, retaining all deletions of old variables. Every old clause with both endpoints surviving this replacement has an intact path, so restriction of the repaired assignment satisfies it. Duplicated charges only decrease cost. Thus the repair optimum is unchanged by the stretch, for each L individually.

At an old variable each same-sign component can have a star, but it cannot leave the star: its new neighbors' next edges have the opposite sign. Away from old variables the same-sign pieces are individual edges. The union is a simple subdivision of the doubled H; any cycle projects to a closed sequence of whole old edges and traverses at least two of them. Hence the girth is at least 2L (exactly 2L when G has an edge). The construction is polynomial for every fixed target girth. A deletion and assignment form a polynomial-size certificate, and the classical [node-cover problem in Karp's reductions](https://web.stanford.edu/class/archive/cs/cs103/cs103.1132/lectures/27/Small27.pdf#page=82) gives NP-hardness. This is stronger than merely exhibiting large minimal obstructions: no check based only on the separate acyclic forks can compute the repair cost unless it captures the coupling.

## Replay

For every labelled four-vertex G and lengths 3 and 5, compare its exact vertex-cover number with the signed repair number on the stretch. The verifier explicitly checks all 21,256 deletion sets smaller than the predicted optimum by a strongly connected components test on the literal implications, and checks a feasible optimum inherited from each vertex cover.

```js
function model(v,E,L){
 let H=[];for(const [a,b] of E){const z=v++;H.push([a,b],[a,z],[b,z]);}
 let F=[];for(const [a,b] of H)for(let s=0;s<2;s++){
  let u=a;for(let i=0;i<L;i++){const w=i===L-1?b:v++;F.push([u,w,s^(i&1)]);u=w;}
 }
 return {v,F};
}
function sat(v,F,del){
 const A=Array.from({length:2*v},()=>[]),B=Array.from({length:2*v},()=>[]);
 const add=(u,w)=>{A[u].push(w);B[w].push(u);};
 for(const [u,w,s] of F)if(!del.has(u)&&!del.has(w)){
  const a=2*u+s,b=2*w+s;add(a^1,b);add(b^1,a);
 }
 const seen=new Uint8Array(2*v),C=new Int32Array(2*v).fill(-1),stack=[];
 function f(u){seen[u]=1;for(const w of A[u])if(!seen[w])f(w);stack.push(u);}
 function g(u,c){C[u]=c;for(const w of B[u])if(C[w]<0)g(w,c);}
 for(let u=0;u<2*v;u++)if(!seen[u])f(u);
 for(const u of stack.reverse())if(C[u]<0)g(u,u);
 for(let u=0;u<v;u++)if(C[2*u]===C[2*u+1])return false;return true;
}
let checks=0;const all=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
for(let c=0;c<64;c++){
 const E=all.filter((_,i)=>c>>i&1);
 let k=5,M;
 for(let x=0;x<16;x++)if(E.every(([a,b])=>(x>>a&1)||(x>>b&1))){
  const z=x.toString(2).replaceAll("0","").length;
  if(z<k){k=z;M=new Set([0,1,2,3].filter(i=>x>>i&1));}
 }
 for(const L of [3,5]){
  const {v,F}=model(4,E,L);if(!sat(v,F,M))throw Error("upper");
  const D=new Set();
  function check(i){
   if(!sat(v,F,D))checks++;else throw Error("lower");
   if(D.size+1>=k)return;
   for(let j=i;j<v;j++){D.add(j);check(j+1);D.delete(j);}
  }
  if(k)check(0);
 }
} console.log(checks);
```
