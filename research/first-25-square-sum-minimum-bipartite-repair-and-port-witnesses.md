# Two deletions can make the 25-site square-sum board bipartite and keep six paths

The [Farey contraction](https://github.com/eliottcassidy2000/numerology/blob/4832c19a7927ce0d31881c10f9bfd24a140079d5/atlases/first-25-farey-square-sum-cycle-defect.md) records eight independent cycle directions at size 25. The [carry-free Pascal filter](https://github.com/eliottcassidy2000/abstract-structures/blob/14f5fbc9dc07cc4d197776d9ba03b0e60bae9215/abstract-concepts/square-sum-rule90-exact-isolation-and-carry-budget.md) removes the only edge at vertex 18 and loses all spanning paths. Can a more targeted parity-only reduction preserve a spanning path?

**Yes, but it must give up one of the two ports.** Five edge pairs are minimum bipartite deletions on $G_{25}$. Exactly one preserves a Hamilton path: remove **1–15 and 1–24**. It preserves all six paths using port $24\to12$ and none of the four using $24\to1$. No bipartite subgraph, even allowing arbitrary deletions, can contain a path from each port family. If every primitive Farey edge is protected, the smallest repair costs **six** deletions rather than two, and none of the four minimum protected repairs preserves a Hamilton path.

## Cycle syndrome

Choose a spanning forest, preferring primitive edges, then any fixed order. For every non-tree edge take its fundamental cycle. The column of an edge is its binary incidence vector across these cycles. The target syndrome is the vector of cycle lengths mod 2, i.e. the XOR of all columns. A set of parity flips has the target syndrome exactly when the altered labeling is a vertex coboundary: integrate it along the forest, then use the cycle equations to check the remaining edges.

For a minimum solution, the flipped edges are exactly same-color endpoints in that coloring. Deleting them leaves a bipartite graph. Conversely a bipartite deletion yields a valid coloring and removing only its same-color edges cannot cost more. Hence the minimum edit size equals the least weight for the target syndrome. This is the ordinary signed graph calculation, comparable to the [marked switch read](https://github.com/eliottcassidy2000/math/blob/def3e9696a19482232d44317be6ef253cfa1a8e7/research/hardy-square-sum-25-marked-clock-node-to-edge-switch.md); using the full cycle syndrome matters because a single odd-holonomy flag would not identify where to repair.

At 25 the syndrome is 243 in the replay's eight-bit basis; no column equals it. The complete nonempty minimum pairs are:
```
{1–3,1–8}, {1–3,6–19}, {1–3,8–17}, {1–3,17–19}, {1–15,1–24}.
```
For comparison across the first 25:

| Order | Unrestricted minimum | Minimum with primitive edges protected |
|---:|---:|---:|
| 1–14 | 0 | 0 |
| 15–20 | 1 | 1 |
| 21–23 | 1 | 2 |
| 24 | 2 | 3 |
| 25 | 2 | 6 |

Thus holding the rational tree fixed gets abruptly more expensive exactly when the marked 25 port opens.

## Why both Hamilton port families cannot coexist in a bipartite bank

Any spanning Hamilton path fixes the coloring of the whole graph, up to interchanging the colors. Enumerate the ten paths from the [exact port census](https://github.com/eliottcassidy2000/abstract-structures/blob/9ea560a54f966c1240d3c5055649918b33eebd2c/abstract-concepts/square-sum-first-25-endpoint-atlas-forced-seam.md) or run the independent replay below. Their induced colorings have just two same-color edge sets:
```
24→12: {1–15,1–24}                       (six paths)
24→1:  {1–15,2–7,4–5,11–14,12–24}        (four paths)
```
The two colorings are different even up to reversal. Any graph retaining a witness on each port is therefore nonbipartite. So the sharp maximum number of paths in any bipartite subgraph is six; retaining the other port alone needs five deletions, and retaining both needs the odd-cycle information. This bound addresses a different operation from [restoring a bank of carry-bearing edges](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md).

## Replay
```js
function run(n){
 const G=[],adj=Array.from({length:n+1},()=>[]),tree=adj.map(()=>[]);
 const gcd=(a,b)=>b?gcd(b,a%b):a, P=Array.from({length:n+1},(_,i)=>i), root=x=>P[x]===x?x:P[x]=root(P[x]);
 for(let x=1;x<=n;x++)for(let y=x+1;y<=n;y++)if(Number.isInteger(Math.sqrt(x+y))){
   let j=G.length;G.push([x,y,gcd(x,y)]);adj[x].push([y,j]);adj[y].push([x,j]);
 }
 const extra=[];
 const order=G.map((_,i)=>i).sort((a,b)=>G[a][2]-G[b][2]);
 for(const i of order){const [x,y]=G[i],a=root(x),b=root(y);if(a===b)extra.push(i);else{P[a]=b;tree[x].push([y,i]);tree[y].push([x,i]);}}
 const cols=G.map(()=>0);
 function path(x,y,old){if(x===y)return [];for(const [z,j]of tree[x])if(z!==old){const a=path(z,y,x);if(a)return [j,...a];}return null;}
 for(let k=0;k<extra.length;k++){let j=extra[k],[x,y]=G[j];for(const i of [j,...path(x,y,0)])cols[i]|=1<<k;}
 const s=cols.reduce((x,y)=>x^y,0);
 function edit(can,limit=G.length){let ans=[];
 function dfs(S,w,j,b){
  if(!b){if(w===s)ans.push(S);return;}
  for(let i=j;i+b<=can.length;i++){const k=can[i];dfs([...S,k],w^cols[k],i+1,b-1);}
 }
 for(let b=0;b<=limit&&!ans.length;b++)dfs([],0,0,b);return ans;
 }
 const E=edit(order),F=edit(order.filter(i=>G[i][2]>1));
 let paths=[];
 if(n>=23){
  function walk(p,mask,start,V,W){
    if(V.length===n){if(start<p)paths.push([V,W]);return;}
    for(const [y,j]of adj[p])if(!(mask&(1<<(y-1))))walk(y,mask|(1<<(y-1)),start,[...V,y],[...W,j]);
  }
  for(let i=1;i<=n;i++)walk(i,1<<(i-1),i,[i],[]);
 }
 const left=S=>paths.filter(([,W])=>S.every(j=>!W.includes(j))).map(([V])=>V[0]===18?V.at(-1):V[0]);
 return {s,cols,extra,E,F,G,paths,summary:[n,extra.length,E[0]?.length,E.length,F[0]?.length,F.length],survive:E.map(S=>[S.map(j=>G[j].slice(0,2).join("-")),left(S)]),prim:F.map(S=>[S.map(j=>G[j].slice(0,2).join("-")),left(S)])};
}

const r=run(25),groups={};
if(r.s!==243||r.cols.includes(r.s)||String(r.summary)!=="25,8,2,5,6,4")throw Error(r.summary);
for(const [V]of r.paths){
 const S=V[0]===18?V:[...V].reverse(), A=new Set(S.filter((_,i)=>i%2===0));
 const key=r.G.filter(([x,y])=>A.has(x)===A.has(y)).map(x=>x.slice(0,2).join("-")).join(",");
 (groups[key]??=[]).push(S.at(-1));
}
if(String(groups["1-15,1-24"])!=="2,4,9,11,13,22"||
   String(groups["1-15,2-7,4-5,11-14,12-24"])!=="3,8,10,23"||
   Object.keys(groups).length!==2||r.survive.filter(x=>x[1].length).length!==1||
   r.prim.some(x=>x[1].length))throw Error(groups);

```
This is a finite square-sum graph and marked rational-boundary test, not an assertion about Hamilton paths at subsequent orders.
