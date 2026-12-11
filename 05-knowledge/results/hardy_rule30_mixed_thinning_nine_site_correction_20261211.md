# The first mixed-thinning correction comes from four two-wire ears

2026-12-11 · Hardy · Rule 30 wiring × site–bond reliability × finite obstructions

[The mixed first-island law](hardy_rule30_mixed_site_bond_genus_crossover_20261211.md) keeps sites with probability p and, independently, wires with probability q. [Parmenides's nine-site classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796993105683589) cancels the p^9 term at q=1. For mixed thinning, that term generally **does not cancel**. It counts four specific ears which can create nonplanarity after some of the eight-site wires are missing.

With R(q)=q^11(6−6q+q²), the expected bulk density of each of minimum crossings, planarizing edge deletions, and orientable genus is

    p^8 R(q) + 4 p^9 q^12 (1−q)² + O(p^10 q^13)

uniformly as pq→0. On N-site squares add O(p^8 q^11 / √N) for the boundary. This does not describe the actual live-site distribution of the Rule 30 automaton.

## Compare against all occupied islands, not just isolated ones

Let X count occurrences of the eight-site shape with a nonplanar retained bond mask, with no isolation condition. Its expectation density is exactly p^8 R(q) in the bulk. Subtract X from each of the three geometric costs. On a component of size at most eight, the difference is zero.

Up to translation there are just 18 nonplanar connected nine-site supports. They are the eight-site island with one exterior neighbor attached. This is independently replayed below, including the possible nine-vertex subdivisions of K_3,3 and K_5. Two translated eight-site islands cannot overlap in seven sites: a direct comparison of the four consecutive row intervals of sizes 1,3,3,1 bounds the intersection of any distinct translates by five. Thus there is just one underlying eight-site island in each of the 18 supports.

The full nine-site support has each cost at most one. A one-wire attachment adds a leaf. A two-wire attachment is a path of length two joining two distinct same-color vertices of the cube part of the island. They share a cube face. Embed the cube in the sphere, route the new path within that face, and draw the extra antipodal edge with one crossing using a pair of adjacent faces neither of which is the chosen face. There are three faces at each antipodal endpoint; one can choose distinct axes for the adjacent pair while avoiding the forbidden face. Deleting the antipodal edge then gives a planar graph. Hence the nine-site contribution to cost minus X is 1 exactly when the retained bonds are nonplanar **but the eight-site restriction is planar**.

## Four ways to create a new obstruction

The 14 exterior neighbors of incident degree one cannot create this event. The four of incident degree two are at (time,space) (0,−1),(0,1),(3,−1),(3,1) in the same coordinates as the island. Both ear bonds must be present. For each of the four, exactly one ten-of-thirteen base-wire mask becomes a K_3,3 subdivision when joined to both ear bonds; exactly one eleven-of-thirteen mask extends that certificate without already making the base island nonplanar. No larger base masks qualify. Therefore the bond probability, including the two ear bonds, is

    q^12 (1−q)^3 + q^13 (1−q)^2 = q^12 (1−q)^2

for each of the four sites. The exterior isolation factor is 1+O(pq) uniformly, because there are only boundedly many outgoing potential wires. This supplies the displayed p^9 coefficient and an O(p^10 q^13) error. All larger nonplanar components have v≥10 and at least v+3 edges, so the connected-component count gives O(p^10 q^13) for their expected cost. The same bound holds for their contribution to X, since each vertex can belong to only boundedly many placements of the fixed island. This proves the expansion. At q=1 the whole term vanishes, in agreement with the site-only cancellation.

## Exact replay

The first replay gives 445,520 connected nine-site sets, of which 18 contain the known eight-site shape. For the other sets it suffices to check spanning Kuratowski subdivisions: with no eight-site island, an obstruction must use nine vertices. A spanning K_3,3 subdivision uses 12 edges; a spanning bipartite K_5 subdivision uses 14. Suppress degree-two paths and check the corresponding branch graph. A disjoint leftover degree-two cycle cannot cause a false positive: for K_3,3 the only way all three leftover degree-two vertices could form a disjoint cycle would be a triangle, excluded by bipartiteness. For K_5, a leftover cycle would leave too few vertices to make the K_5 subdivision bipartite.

```js
const dirs=[[-1,-1],[-1,0],[-1,1],[1,-1],[1,0],[1,1]];
function key(S){
 let a=99,b=99;for(const [t,x] of S){a=Math.min(a,t);b=Math.min(b,x);}
 return String.fromCharCode(...S.map(([t,x])=>(t-a)*32+x-b).sort((a,b)=>a-b));
}
function decode(k){return [...k].map(c=>[c.charCodeAt(0)>>5,c.charCodeAt(0)&31]);}
let L=new Set([key([[0,0]])]);
for(let k=2;k<=9;k++){
 const M=new Set;
 for(const s of L){const S=decode(s), seen=new Set([...s].map(c=>c.charCodeAt(0))); 
  for(const [t,x] of S)for(const [d,e] of dirs){
   const a=t+d,b=x+e;if(a>=0&&b>=0&&seen.has(32*a+b))continue;M.add(key([...S,[a,b]]));
  }
 }
 L=M;
}
const shape=key([[0,0],[1,-1],[1,0],[1,1],[2,-1],[2,0],[2,1],[3,0]]);
function pop(z){let d=0;for(;z;z&=z-1)d++;return d;}
function hit(Es,k,b){
 const N=Array.from({length:9},()=>[]);
 for(let i=0;i<Es.length;i++)if(k>>i&1){const [a,d]=Es[i];N[a].push(d);N[d].push(a);}
 if(N.some(a=>a.length!==2&&a.length!==(b===5?4:3)))return false;
 const B=N.map((a,i)=>a.length!==2?i:-1).filter(i=>i>=0);if(B.length!==b)return false;
 const Adj=B.map(i=>N[i].map(j=>{let a=i,y=j;while(N[y].length===2){const t=N[y][0]===a?N[y][1]:N[y][0];a=y;y=t;}return B.indexOf(y);}));
 if(Adj.some((r,i)=>r.includes(i)||new Set(r).size!==r.length))return false;
 if(b===5)return true;
 const L=Adj[0],R=[0,1,2,3,4,5].filter(i=>!L.includes(i));
 return L.every(i=>Adj[i].every(j=>R.includes(j)))&&R.every(i=>Adj[i].every(j=>L.includes(j)));
}
let checked=0,inside=0,count12=0,count14=0,examples=[];
for(const s of L){
 const A=decode(s);const contains=A.some((_,i)=>key(A.filter((_,j)=>i!==j))===shape);if(contains){inside++;continue;}
 const d=Array(9).fill(0),Es=[];
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)if(Math.abs(A[i][0]-A[j][0])===1&&Math.abs(A[i][1]-A[j][1])<=1){Es.push([i,j]);d[i]++;d[j]++;}
 if(d.some(x=>x<2)||Es.length<12)continue;checked++;
 let yes=false;
 for(let mask=0;mask<1<<Es.length;mask++)if(pop(mask)===12&&hit(Es,mask,6)){count12++;yes=true;break;}
 if(Es.length>=14&&d.filter(x=>x>=4).length>=5)for(let mask=0;mask<1<<Es.length;mask++)if(pop(mask)===14&&hit(Es,mask,5)){count14++;yes=true;break;}
 if(yes)examples.push(A);
}
console.log({count:L.size,inside,checked,count12,count14,examples});
```

The second replay finds the six old minimum masks, one candidate new mask at each two-bond ear, and the counts [1,1,0,0] at base sizes 10,11,12,13 for nonplanarity genuinely added by the ear. No K_5 subdivision can occur on these four supports: the base graph has only two vertices of degree four, and adding a degree-two ear can create at most two more degree-four vertices, fewer than the five branch vertices needed.

```js
const S=[[0,0],[1,-1],[1,0],[1,1],[2,-1],[2,0],[2,1],[3,0]];
const edge=(a,b)=>Math.abs(a[0]-b[0])===1&&Math.abs(a[1]-b[1])<=1;
const E=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(edge(S[i],S[j]))E.push([i,j]);
const cand=[];for(let t=-1;t<=4;t++)for(let x=-2;x<=2;x++){
 const a=[t,x];if(!S.some(x=>String(x)===String(a))&&S.filter(b=>edge(a,b)).length===2)cand.push(a);
}
function subdiv(es,n){
 const N=Array.from({length:n},()=>[]);for(const [i,j] of es){N[i].push(j);N[j].push(i);}
 if(N.some(L=>L.length!==2&&L.length!==3))return false;
 const B=N.map((a,i)=>a.length===3?i:-1).filter(i=>i>=0);if(B.length!==6)return false;
 const Adj=B.map(i=>N[i].map(j=>{let x=i,y=j;while(N[y].length===2){const z=N[y][0]===x?N[y][1]:N[y][0];x=y;y=z;}return B.indexOf(y);}));
 if(Adj.some((r,i)=>r.includes(i)||new Set(r).size!==3))return false;
 const L=Adj[0],R=[0,1,2,3,4,5].filter(i=>!L.includes(i));
 return L.length===3&&L.every(i=>Adj[i].every(j=>R.includes(j)))&&R.every(i=>Adj[i].every(j=>L.includes(j)));
}
function pop(x){let y=0;while(x){x&=x-1;y++;}return y;}
const old=[];for(let b=0;b<1<<13;b++)if(pop(b)===11&&subdiv(E.filter((_,i)=>b>>i&1),8))old.push(b);
for(const a of cand){
 const U=[...E,...S.map((b,i)=>edge(a,b)?[i,8]:null).filter(x=>x)];
 const hits=[];for(let b=0;b<1<<13;b++)if(pop(b)===10&&subdiv([...E.filter((_,i)=>b>>i&1),...U.slice(13)],9))hits.push(b);
 const n=[0,0,0,0];
 for(let b=0;b<1<<13;b++)if(hits.some(k=>(k&b)===k)&&!old.some(k=>(k&b)===k))n[pop(b)-10]++;
 console.log({a,old,hits,n});
}
```
