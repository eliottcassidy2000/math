# Binary trap separation under triangle edits

On the 81-point affine-polar base of the [Erdős #600 cover model](https://www.erdosproblems.com/600), use Hamming distance on the 270 old triangles to compare binary triangle-flat voltages: one triangle edit changes a nonzero even pair of its three edge bits. Distinct trapped representatives are at distance at least ten. The distance is attained: changing gauge at one vertex flips the two incident edges in each of its ten triangles, giving a second representative of the trivial trap. Distance ten here is sharp for representatives, not necessarily for distinct gauge classes.

This does not rule out a connected binary trap. It treats the nonlinear trap set as a code, rather than using only the [linear parity measurements](https://github.com/eliottcassidy2000/math/blob/cbb5be740a1aa7a81b14044d5c7277d7f4f5cccb/05-knowledge/results/littlewood_erdos600_binary_parity_ten_direction_bank_20261212.md). In particular, it is not a claim that a trap space is linear.

## Forbidden difference weights

Every old edge belongs to exactly one old triangle, so the space of flat edge-bit assignments is a product of 270 four-element alphabets. Its distance is the number of coordinates changed. Over each base gap, push an assignment through the six length-two routes. In a trap the six-bit route word has weight 0, 3 or 6. Two such words cannot have XOR of weight 1 or 5: if both have weight 3, the XOR weight is even, and otherwise the possible weights are 0, 3 and 6. Thus any distance counterexample would give a nonzero difference supported on at most nine triangles with none of its 2,430 route words of weight 1 or 5.

At an edited triangle the two changed edges have a common vertex; call it the marked vertex. Translations and linear isometries act transitively on marked triangles. Translate the mark to zero, then a marked triangle is exactly the line with the two other vertices at $u,-u$, for a nonzero singular vector $u$. Nonparallel singular $u,v$ have nonsingular difference. Otherwise $u,v$ would be adjacent and have the two distinct common neighbors $0,u+v$, whereas an old edge has only one. Reflection in $u-v$ then maps $u$ to $v$; parallel directions are handled by negation. Hence a putative counterexample can be assumed to use the edit at zero on $\{0,(1,0,0,0),(2,0,0,0)\}$.

## Exhaustive finite certificate

Each edit flips exactly one route on each of 72 gaps. An old edge occurs as part of a route for 18 gaps at each endpoint, for 36 total. For the two changed edges of a triangle these gap sets are disjoint: if the common marked endpoint is an endpoint in both routes, the target would be a second common neighbor of the opposite edge. Otherwise the two opposite vertices would themselves have to form the gap, but they are adjacent. Thus no future single edit can clear more than 72 currently forbidden gap words. Direct generation of the 810 triangle edits gives a further bound: any edit on a triangle other than the anchor touches at most 24 of the 72 initially forbidden anchor gaps. These cuts in the search are necessary conditions, not heuristics.

At each search node choose a currently forbidden gap with fewest remaining candidate edits that touch it. Any completion must use at least one of them. Branch on the first such edit included in the final set, excluding previous branch candidates as long as the branch is active; advancing or undoing an edit simply XORs its six-bit masks in the affected gaps. One triangle cannot be used twice, because the representation is already by the nonzero differences on its distinct triangles. If only one edit remains, test that it touches every forbidden gap and evaluate the result. The replay reports 822,663 visited recursive nodes at budget nine and no solution.

Disjoint Hamming balls of radius four around trapped representatives therefore give the unconditional bound $1/17,628,173,371$ on the fraction of all flat binary signatures that can be traps. The same fraction applies to gauge classes, because the gauge action is free after quotienting out constant potentials and every class has the same number of representatives. This sparsity statement cannot by itself exclude connected traps.

## Replay

```js
const make = G=>{
const N=G.length, nn=G.map(r=>r.flatMap((b,i)=>b?[i]:[])), gaps=[], edges=[], byEdge=new Map();
const en=(a,b)=>Math.min(a,b)*N+Math.max(a,b);
for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)if(G[x][y]){edges.push(en(x,y));byEdge.set(en(x,y),[]);} else {const i=gaps.length,z=nn[x].filter(z=>G[y][z]); gaps.push([x,y]);for(let j=0;j<z.length;j++){byEdge.get(en(x,z[j]))?.push([i,j]);byEdge.get(en(y,z[j]))?.push([i,j]);}}
byEdge.clear();for(let x of edges)byEdge.set(x,[]);
for(let i=0;i<gaps.length;i++){const [x,y]=gaps[i],z=nn[x].filter(z=>G[y][z]);for(let j=0;j<z.length;j++){byEdge.get(en(x,z[j])).push([i,j]);byEdge.get(en(y,z[j])).push([i,j]);}}
const tri=[];for(let x=0;x<N;x++)for(let y of nn[x])if(x<y){const z=nn[x].find(z=>G[y][z]);if(y<z)tri.push([x,y,z]);}
const togg=[];for(let t=0;t<tri.length;t++)for(let j=0;j<3;j++){const v=tri[t][j],other=tri[t].filter(x=>x!==v);let cols=new Map();for(const x of other)for(const [i,k] of byEdge.get(en(v,x)))cols.set(i,(cols.get(i)??0)^(1<<k));for(const [i,m] of cols)if(!m)cols.delete(i);togg.push({t,v,cols});}
return {tog:togg,gaps,tri};
};
const search = (tog,gaps,max)=>{
const inc=gaps.map(()=>[]);tog.forEach((o,i)=>{for(const [j,m] of o.cols)inc[j].push(i)});
const sizes=Array.from({length:64},(_,i)=>i.toString(2).replace(/0/g,"").length), bad=m=>sizes[m]===1||sizes[m]===5;
const current=new Uint8Array(gaps.length), forbid=new Uint8Array(tog.length/3), banned=new Uint8Array(tog.length), violations=new Set(), chosen=[], A=new Set([...tog[0].cols].filter(([,m])=>bad(m)).map(([j])=>j)), touched=new Int16Array(gaps.length);
const ca=tog.map(o=>[...o.cols.keys()].filter(j=>A.has(j)));let nodes=0,H=0;const adj=(i,mode)=>{const o=tog[i];for(const [j,m] of o.cols){if(i!==0&&A.has(j)){if(!touched[j]&&mode===1)H++;touched[j]+=mode;if(!touched[j]&&mode===-1)H--;}current[j]^=m;if(bad(current[j]))violations.add(j);else violations.delete(j);}forbid[o.t]^=1;};
function walk(k){nodes++;if(!violations.size)return chosen.slice();if(!k||violations.size>72*k||H+24*k<A.size)return null;
let b=null;for(const j of violations){const c=inc[j].filter(i=>!forbid[tog[i].t]&&!banned[i]);if(b===null||c.length<b.length)b=c;if(b.length<=1)break;}if(!b?.length)return null;
if(k===1){for(const i of b){if([...violations].some(j=>!tog[i].cols.has(j)))continue;adj(i,1);const good=!violations.size;adj(i,-1);if(good)return [...chosen,i];}return null;}
b.sort((i,j)=>ca[j].length-ca[i].length);
for(const i of b){adj(i,1);chosen.push(i);const w=walk(k-1);if(w)return w;chosen.pop();adj(i,-1);banned[i]=1;}for(const i of b)banned[i]=0;return null;}
adj(0,1);chosen.push(0);const sol=walk(max-1);return {max,sol,nodes};};
const V=Array.from({length:81},(_,i)=>[1,3,9,27].map(j=>Math.floor(i/j)%3));
const G=V.map((x,i)=>V.map((y,j)=>{const [a,b,c,d]=x.map((z,k)=>z-y[k]);return i!==j && (a*b+c*c+d*d)%3===0;}));
const {tog,gaps,tri}=make(G);
if(tri.length!==270 || gaps.length!==2430 || tog.length!==810) throw Error("board");
if(tog.some(o=>o.cols.size!==72 || [...o.cols.values()].some(m=>m&(m-1))))throw Error("wrong toggle support");
if(tri[0].join()!=="0,1,2" || tog[0].v!==0) throw Error("wrong anchor");
const A=new Set(tog[0].cols.keys());
if(Math.max(...tog.slice(3).map(o=>[...o.cols.keys()].filter(j=>A.has(j)).length))!==24)throw Error("anchor overlap");
const result=search(tog,gaps,9);
console.log(result);
if(result.sol!==null || result.nodes!==822663)throw Error("separation replay failed");
```
