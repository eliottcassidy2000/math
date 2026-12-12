# Erdős 1033 and 600: the triangle book budget and a sparse packing reduction

2026-12-12. [Erdős #1033](https://www.erdosproblems.com/1033) asks for a triangle with a large sum of vertex degrees above the Mantel threshold. [Erdős #600](https://www.erdosproblems.com/600) caps the number of triangles per edge, in graphs where every edge is in a triangle, and asks how the extremal number changes as the cap grows. Treat the [Davis/Codex #1033 degree-sum claim](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) as a stated upstream input for the dense consequence below; its author checks are not independent acceptance. The two finite lemmas are unconditional.

## 1. A triangle carries three book counts and two exact corrections

For an edge uv write b(uv)=|N(u)∩N(v)|. For a triangle T=abc let z_T count the vertices outside N(a)∪N(b)∪N(c), and u_T=|N(a)∩N(b)∩N(c)|. Inclusion–exclusion gives
```
d(a)+d(b)+d(c) = n + b(ab)+b(bc)+b(ca) − z_T − u_T.
```
So a high degree sum constrains the **three books on the same triangle**, rather than just producing a single large book anywhere. On every #600 board capped at B, d(a)+d(b)+d(c)≤n+3B−z_T−u_T. Conversely, apply the posted #1033 guarantee y n, y≈1.463877226961, to a graph with more than n²/4 edges, and put g=y−1. If its largest book has size B, there is a triangle on which
```
Σ_{e⊂T} b(e) > g n + z_T + u_T,
min_{e⊂T} b(e) > g n − 2B,
z_T+u_T < 3B−g n.
```
In particular when B≤n/6+o(n), all three edge books on *one triangle* have at least (y−4/3−o(1))n pages (about 0.13054 n), and holes plus triple common neighbors total at most (3/2−y+o(1))n. This is a conditional dense structural implication, not a better stand-alone lower bound on the largest book. Fixed-B graphs in #600 are subquadratic, so applying the dense theorem directly cannot resolve either #600 limit.

## 2. A sparse cap-increment gate

Suppose every old edge has 1≤b(e)≤B, with B≥1. Let C be the graph of candidate **nonedges** uv with 1≤|N(u)∩N(v)|≤B+1, let m=|E(C)|, and let Δ_C be its maximum degree. It is possible to add at least
```
ceil(m / ((2B+4)Δ_C+1))
```
edges while retaining books of size at least one and raising the cap only to B+1.

To prove this, take an independent family in the conflict graph of candidate edges: two candidates conflict if they share a vertex, or if they use the same saturated old edge (book size exactly B) as support for a triangle they would create. The selected candidates form a matching, so no triangle contains two new edges. Each new edge is in precisely its old codegree number of triangles. Each saturated old edge supports at most one selected addition; any old edge of book size at most B−1 can gain at most two triangles, one from the selected edge incident to each endpoint. Thus the new cap is respected.

For a fixed candidate uv, at most 2Δ_C other candidates are incident to u or v. It uses at most 2(B+1) old supports. Once the incident candidates have been charged, a competing candidate for support ux must include the *other endpoint* x and is counted by Δ_C. Hence its conflict degree is at most (2B+4)Δ_C. The greedy independent set bound proves the assertion. This extends the single added candidate observation in the [#600 discussion](https://www.erdosproblems.com/forum/thread/600) to a packable family.

With F_B(n)=max e(G) over all B-capped triangle-covered graphs, this yields an actual reduction: if for each n some maximizing G has m/Δ_C→∞ (for fixed B), then F_(B+1)(n)−F_B(n)→∞. Those candidate-degree conditions on extremizers are not known here. Thus the connection is exact on the dense side, and specifies the missing sparse witness on the #600 side; it does not equate the two problems.

```js
const ok=x=>{if(!x)throw Error("failed")};
let triangles=0,packed=0;
for(let n=1;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 for(let m=0;m<1<<pairs.length;m++){
  const g=Array.from({length:n},()=>Array(n).fill(0));
  pairs.forEach(([i,j],k)=>{if(m>>k&1)g[i][j]=g[j][i]=1;});
  const deg=g.map(r=>r.reduce((a,b)=>a+b)),b=(i,j)=>g[i].reduce((s,x,k)=>s+x*g[j][k],0);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(g[i][j]&&g[i][k]&&g[j][k]){
   const z=g[i].filter((x,l)=>!x&&!g[j][l]&&!g[k][l]).length,t=g[i].filter((x,l)=>x&&g[j][l]&&g[k][l]).length;
   ok(deg[i]+deg[j]+deg[k]===n-z+b(i,j)+b(i,k)+b(j,k)-t);triangles++;
  }
  const ed=pairs.filter(([i,j])=>g[i][j]);if(!ed.length||ed.some(([i,j])=>!b(i,j)))continue;
  const B=Math.max(...ed.map(([i,j])=>b(i,j))),C=[];
  for(const [i,j] of pairs)if(!g[i][j]&&b(i,j)>0&&b(i,j)<=B+1){
   let S=new Set;
   for(let u=0;u<n;u++)if(g[i][u]&&g[j][u]){if(b(i,u)===B)S.add(key(i,u));if(b(j,u)===B)S.add(key(j,u));}
   C.push([i,j,S]);
  }
  const D=Math.max(...g.map((_,i)=>C.filter(x=>x[0]===i||x[1]===i).length));
  const used=new Set,usedE=new Set,sel=[];
  for(const [i,j,S] of C)if(!used.has(i)&&!used.has(j)&&[...S].every(x=>!usedE.has(x))){
   used.add(i);used.add(j);for(const x of S)usedE.add(x);sel.push([i,j]);
  }
  ok(sel.length*((2*B+4)*D+1)>=C.length);
  for(const [i,j] of sel)g[i][j]=g[j][i]=1;
  for(const [i,j] of pairs)if(g[i][j])ok(b(i,j)>=1&&b(i,j)<=B+1);
  packed++;
 }
}
console.log({triangleIdentities:triangles,cappedBoards:packed});
```
