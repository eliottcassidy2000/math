# The 27-line packet construction hits a ceiling at orders 59–61

The [equality-carrier proof through order 58](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md) scales each of the 27 independent fibers to size two or three and trims each triangle packet independently. **The exact best edge counts within that template at orders 59, 60, 61 are 602, 618, 632.** Rearranging which fibers get their third vertex or improving the packets internally cannot do better. The three displayed canonical maximizers also admit no legal single-edge insertion at cap two. This is a structural obstacle to extending that proof, not a claim of no same-order gain.

A graph is cap b here if every retained edge has between one and b common neighbors. A packet is supported on three fibers of a base triangle. Distinct packets share no edges and create no cross-packet triangles, since the base graph has exactly one page per edge. Thus the packet optimizations are independent, not just lower-bound constructions.

## Exact packet and fiber counts

For local sizes 222, 223, 233, 333, the local maxima are 12, 14, 18, 21. The earlier witnesses attain them. For 223, one deletion cannot repair all four edges between the two smaller parts: a missing spoke touches at most two of those four. For 233, each vertex of the size-two part needs an incident missing spoke if fewer than three edges are deleted (otherwise all of its six spokes are present and at least three missing edges in the other join are needed). Under just two deletions each of those vertices has exactly one missing spoke and the other join is complete; some retained spoke therefore still has three pages. For 333, enumerate the deletion sets of size at most five among the 27 possible cross-pairs. None meets both page bounds. The replay also finds a valid six-deletion packet. There is no assumption that the optimum packet has the same matching-deletion pattern as the original witnesses.

The resulting global edge count is 540+10t+2e(S)−3T(S), where t=|S|=n−54, e(S) is the induced base edge count, and T(S) is its triangle count. For t=5 and 6, the bound e(S)≤floor(t²/4) works even if S contains a triangle: each remaining vertex meets it at most once, leaving at most one edge (t=5) or three (t=6) on the rest. The maximizing triangle-free choices are K₂,₃ and K₃,₃, available from disjoint index sets on the two sides of the double six. This gives 602 and 618.

For t=7, if S contains a triangle, there are at most four edges on the other four vertices (a cap-one graph has no diamond), hence e(S)≤3+4+4=11. If S is triangle-free, Mantel's bound would permit 12 only at K₃,₄. In the double-six labeling every independent triple has exactly three common neighbors: the replay checks all 720 triples and rules out K₃,₄. The selected indices a₀,a₃,a₄,a₅,b₀,b₁,b₂ give the triangle-free K₄,₃ minus a single edge, attaining 11. This yields 632. The same replay verifies the edge counts, the page conditions and failure of single-edge insertion for canonical layouts built from these selections.

## Comparison with cap one

Write a=n+3 for odd n and a=n+2 for even n. In a cap-one graph, all degrees are even, and triangle degree sums are bounded by a. Thus Σd²≤2ma/3. At a fixed edge count m, let d=2 floor(m/n) and k=m−nd/2. Among even degree sequences the least square sum is (n−k)d²+k(d+2)² by discrete convexity. Combining this with 3 dividing m gives the explicit cap-one upper bounds 606, 618, 648 at orders 59, 60, 61. So the packet ceilings and **these degree-square bounds alone** leave comparisons 602 versus 606, 618 versus 618, and 632 versus 648. The [new marked-neighbor bound](https://github.com/eliottcassidy2000/math/blob/18e35e138778354f863adc5781b27f2d77923d54/research/erdos600_same_order_gain_through_sixty_marked_neighbor_budget_20261214.md) closes 59 and 60 using precisely these optimal packet edge counts; it gives F₁(59)≤588 and F₁(60)≤615. The template ceiling at 61 remains 632; the degree-square bound there is 648. Thus the relevant limitation is at the next comparison, not a missing result at 59 or 60.

The [thinned-fiber atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/93dd4f5e4e78ac37b8188b0017f076283cec2313/abstract-concepts/direct-product-page-budget-thinned-fiber-repair.md) supplies the page-to-fiber rule. The [square-sum endpoint register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints) and the [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) suggest keeping the exact pair and triangle counts rather than extrapolating from average fiber growth. A different carrier, a cross-packet rewire, or a stronger cap-one bound is needed to pass this ceiling.

```js
{
function packet(A,B,C,lo){
 const E=[],n=A+B+C,part=(i)=>i<A?0:i<A+B?1:2;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(part(i)!==part(j))E.push([i,j]);
 const deg=new Int32Array(n);
 for(const [u,v] of E){deg[u]|=1<<v;deg[v]|=1<<u;}
 const ok=()=>{for(const [u,v] of E)if(deg[u]>>v&1){const x=deg[u]&deg[v];if(!x||((x&(x-1))&((x&(x-1))-1)))return false;}return true;};
 const vec=[];
 function dfs(i,left){
  if(!left)return ok();
  if(E.length-i<left)return false;
  for(;i<=E.length-left;i++){
   const [u,v]=E[i];deg[u]^=1<<v;deg[v]^=1<<u;vec.push(i);
   if(dfs(i+1,left-1))return true;
   vec.pop();deg[u]^=1<<v;deg[v]^=1<<u;
  }return false;
 }
 for(let k=0;k<=E.length-lo;k++)if(dfs(0,k))return [E.length-k,vec.map(i=>E[i])];
}

for(const [v,best] of [[[2,2,3,13],14],[[2,3,3,17],18],[[3,3,3,21],21]])
 if(packet(...v)[0]!==best)throw Error(v);
}
{
const V=Array.from({length:12},(_,i)=>1<<(i%6));
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
function adj(i,j){if(i>j)return adj(j,i);return i>=12?!(V[i]&V[j]):j>=12?!!(V[i]&V[j]):i<6&&j>=6&&(i!==j-6);}
const T=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let k=j+1;k<27;k++)if(adj(i,j)&&adj(i,k)&&adj(j,k))T.push((1<<i)|(1<<j)|(1<<k));
const wt=[12,14,18,21],pop=x=>((x&1)>0)+((x&2)>0)+((x&4)>0);
function Pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
function up(n){const a=n+(n%2?3:2);for(let m=3*Math.floor(n*a/18);m>=0;m-=3){const d=2*Math.floor(m/n), k=m-d*n/2;if((n-k)*d*d+k*(d+2)**2<=2*m*a/3)return m;}}
const tri=[];for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++)if(adj(a,b)&&adj(a,c)&&adj(b,c))tri.push([a,b,c]);
function graph(sel){
 const fs=V.map((_,i)=>2+(sel>>i&1));let off=0;
 const slots=fs.map(k=>Array.from({length:k},()=>off++));
 const E=Array.from({length:off},()=>new Uint8Array(off));
 for(const F of tri){
  let G=F.map(i=>slots[i]).sort((a,b)=>a.length-b.length),p=G.map(x=>x.length).join("");
  for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(let i=0;i<G[a].length;i++)for(let j=0;j<G[b].length;j++){
   if(p==="223"&&a===0&&b===2&&i===j||p==="233"&&a===1&&b===2&&i===j||p==="333"&&a===0&&i===j)continue;
   E[G[a][i]][G[b][j]]=E[G[b][j]][G[a][i]]=1;
  }
 }
 function cnt(i,j){let k=0;for(let u=0;u<off;u++)k+=E[i][u]&E[j][u];return k;}
 const h={},m={};let ec=0,legal=0;
 for(let i=0;i<off;i++)for(let j=i+1;j<off;j++){const p=cnt(i,j);
 if(E[i][j]){ec++;if(p<1||p>2)throw Error("bad");m[p]=(m[p]||0)+1;}
 else {h[p]=(h[p]||0)+1;if(p>=1&&p<=2){let ok=true;for(let z=0;z<off;z++)if(E[i][z]&&E[j][z]&&(cnt(i,z)>1||cnt(j,z)>1))ok=false;if(ok)legal++;}}
 }
 return {ec,legal,h,m};
}

const H={};
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++)
 if(!adj(a,b)&&!adj(a,c)&&!adj(b,c)){
 const d=V.map((_,i)=>i).filter(i=>adj(a,i)&&adj(b,i)&&adj(c,i)).length;
 H[d]=(H[d]||0)+1;
}
if(JSON.stringify(H)!=='{"3":720}')throw Error(JSON.stringify(H));
const result=[220,504,505].map(graph);
if(result.map(x=>x.ec).join()!=="602,618,632"||result.some(x=>x.legal))
 throw Error(JSON.stringify(result));
}

```
