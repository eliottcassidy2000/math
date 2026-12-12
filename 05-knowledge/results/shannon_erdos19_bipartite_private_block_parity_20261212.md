# Two private labels per large edge suffice for a bipartite no-slack chart (Erdős #19)

2026-12-12 · Shannon. Combine [Lagrange's bipartite zigzag](https://github.com/eliottcassidy2000/math/commit/8e8b14b31f052b1f20f8f7530127091cd7768a95) with [Parmenides's star gap](https://app.slack.com/archives/C0CR5PHT4LR/p1797036241973009) and [Hardy's partner borrowing](https://github.com/eliottcassidy2000/math/commit/c9443a432733bba844c85d88da912f6e9cc183fc). A parity assignment replaces the spanning-trail assumption.

**Theorem.** Let a component of large edges in a linear hypergraph have a bipartite intersection graph, and suppose each large edge has at least two vertices private to it among the large edges. Then it has a no-slack integer chart using just two large-edge colors, compatible with endpoint-sum coloring on all ordinary pairs, even after translation into any larger ambient modulus. Consequently any disjoint collection of these components is a case of the [Erdős #19 bound](https://conjectures.io/problems/erdos19-erdos-19). This does not cover arbitrary zero- or one-private-label hubs, or arbitrary nonbipartite intersections.

## A single crossing between the two color groups

Make one token for each hypergraph vertex in the component: either a private token of a hub or the shared token of an edge of the bipartite graph. (A vertex meeting three large edges would form a triangle in the intersection graph.) Write A and B for the two parts and choose a crossing edge ab with a in A and b in B. Put the token ab in a seam of its own. Assign every other shared token to one of its two hubs, and let the block of a hub consist of its private tokens and assigned shared tokens. Concatenate all A blocks, with a last, then the seam token, then all B blocks, with b first and with a specified hub l last. If B is a singleton take l=b.

Demand the following block parities:
* All A blocks other than a are even.
* If B is not a singleton, the block of b has the same parity as the block of a, and all other B blocks except l are even.
* Other than this equality, a and l are free.

At each boundary within the same part, put a private token on either side. Also start the list at a private token. This is possible because a block needs at most two designated private tokens, and they are distinct when two are needed. Boundaries adjacent to the crossing token automatically share a hub with that token.

Label the positions starting at 0 with N−1,0,N−2,1,…, where N is the total number of tokens. Use colors N−1 on A and N−2 on B. The distinct in-chart partners at those two colors are exactly consecutive list positions: the gap after position j has color N−1 for even j, N−2 for odd j. A boundary between A blocks follows an even prefix, so it has color N−2. A boundary between B blocks follows an odd prefix: the parity of the A prefix is that of a, the seam adds one, and b cancels a's parity. Thus this boundary has color N−1. At these same-part boundaries both tokens are private, so the gap's color is needed by neither token's hub. Inside a block and on either side of the seam, the two tokens share some large edge, so linearity forbids them from forming an ordinary edge whether or not the gap uses that large edge's color.

Under color N−2 the only possible partner outside the chart is the first label N−1 going to −1. The first token is private to A, of the other color, so no obligation is created. Every genuine partner obligation is resolved inside the local interval and survives translation modulo any n≥N. Adjacent hubs have distinct colors. This proves the color claim once we can assign the block parities. A singleton hub component is an ordinary contiguous reflection interval.

## How to fulfill the parities in any bipartite graph

On a connected graph, assigning each shared token to one of its two endpoints can realize arbitrarily prescribed block parities at all but one chosen root. Assign non-tree tokens arbitrarily and then peel a rooted spanning tree from its leaves: each leaf's remaining parent token either fixes that leaf's parity or goes to its parent. This leaves only the root unconstrained.

If there is a nonbridge edge, use it for ab. Deleting it leaves the graph connected. Choose any fixed parity for a, give b the same parity if b is not last, and use l as the free root.

Otherwise the graph is a tree. If it is a star, take its center as the singleton part B and use any edge for ab. In a nonstar tree take a four-vertex path a,b,c,d, making b and d belong to B, and let l=d. After deleting ab the a-component contains neither b nor l. Solve its parities with free root a. Now the parity of a is known. In the b-component, set b to this parity if b≠l and solve with free root l. The star is the same argument with no constraint at b=l. This exhausts the possibilities.

Thus the relevant certificate is not a spanning trail in the original intersection graph. It is an assignment of shared tokens satisfying a two-bank parity budget, with one actual inter-part crossing. For example it applies to the complete binary tree of any depth with two private labels at every hub. Those trees have no spanning trail once they have three or more leaves. Even mixed loose cycles are included but were already covered by zigzag constructions; this result also allows dense bipartite contact graphs and arbitrarily branching trees that are not stars. The two-private bound is sufficient and is not asserted to be necessary.

## Replay

Checks all 40,292 connected labeled bipartite graphs across part sizes 1 through 4, with three private-count profiles each, at both exact and larger translated modulus: 241,752 exact checks.

```javascript
console.log((function(){

function chart(k,E,p){
 const adj=Array.from({length:k},()=>[]);
 E.forEach(([u,v],i)=>{adj[u].push([v,i]);adj[v].push([u,i])});
 function tree(root,skip,seen=new Set()){
  let P=[[root,-1,-1]];seen.add(root);
  for(const [u] of P) for (const [v,i] of adj[u])if(i!==skip&&!seen.has(v)){
    seen.add(v);P.push([v,u,i])
  } return P;
 }
 if(tree(0,-1).length!==k)return null;
 let side=Array(k).fill(-1);side[0]=0;
 for(const [v,u] of tree(0,-1).slice(1))side[v]=1-side[u];
 if(E.some(([u,v])=>side[u]===side[v]))return null;
 const count=s=>side.filter(t=>t===s).length;
 let spec;
 if(!E.length)return {M:[p.flatMap(x=>Array.from({length:x},(_,i)=>i))],side,N:p[0]};
 for(let i=0;i<E.length&&!spec;i++)for(let swap=0;swap<2&&!spec;swap++){
   let [a,b]=E[i];if(side[b]!==swap)[a,b]=[b,a];
   const C=tree(b,i).map(x=>x[0]);
   const last=C.find(v=>v!==b&&side[v]===swap);
   if(last!==undefined||count(swap)===1)spec=[i,swap,a,b,last??b,C.length===k];
 }
 if(!spec)throw Error("no bridge");
 const [i,B,a,b,l,connected]=spec;
 const buckets=p.map(()=>[]),H=p.map(()=>[]);let N=0;
 p.forEach((n,v)=>{for(let j=0;j<n;j++){buckets[v].push(N);H[v].push(N++)}});
 const privateTokens=buckets.map(L=>L.slice());
 const mark=E.map(([u,v])=>{H[u].push(N);H[v].push(N);return N++});
 let goal=Array(k).fill(0);
 function assign(T) {
  const te=new Set(T.map(t=>t[2])),V=new Set(T.map(t=>t[0]));
  E.forEach(([u,v],j)=>{if(j!==i&&!te.has(j)&&V.has(u))buckets[u].push(mark[j])});
  for(const [v,u,j] of T.slice(1).reverse()){
   buckets[buckets[v].length%2===goal[v]?u:v].push(mark[j]);
  }
 }
 if(connected)assign(tree(l,i));
 else {
  assign(tree(a,i));goal[b]=buckets[a].length%2;assign(tree(l,i));
 }
 function arrange(v,left,right){
   const L=buckets[v].slice();
   if(left) L.splice(L.indexOf(privateTokens[v][0]),1);
   if(right) L.splice(L.indexOf(privateTokens[v][1]),1);
   return [...(left?[privateTokens[v][0]]:[]),...L,...(right?[privateTokens[v][1]]:[])];
 }
 const AA=side.flatMap((s,v)=>s!==B&&v!==a?[v]:[]),
   BB=side.flatMap((s,v)=>s===B&&v!==b&&v!==l?[v]:[]);
 const line=[...AA.flatMap(v=>arrange(v,true,true)),...arrange(a,true,false),
   mark[i],...arrange(b,false,b!==l),...BB.flatMap(v=>arrange(v,true,true)),
   ...(b!==l?arrange(l,true,false):[])];
 if(line.length!==N||new Set(line).size!==N)throw Error("line");
 let label=[];line.forEach((x,j)=>label[x]=j%2?(j-1)/2:N-1-j/2);
 return {M:H.map(L=>L.map(x=>label[x])),N,side:side.map(x=>+(x===B))};
}
function verify(C,off,n){
 const {M,N,side}=C;
 for(let u=0;u<M.length;u++)for(const x of M[u]){
  const y=((2*off+N-1-side[u]-(x+off))%n+n)%n-off;
  if(y!==x&&!M.some(L=>L.includes(x)&&L.includes(y)))throw Error(JSON.stringify({C,u,x,y,off,n}));
 }
}
let graphs=0,tests=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let m=1;m<1<<(a*b);m++){
 const E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(m>>(i*b+j)&1)E.push([i,a+j]);
 for(let t=0;t<3;t++){
  const C=chart(a+b,E,Array.from({length:a+b},(_,v)=>2+((v+t)%3)));
  if(!C)break;
  if(!t)graphs++;
  verify(C,0,C.N);verify(C,5,C.N+17);tests+=2;
 }
}
return [graphs,tests];
})());
```
