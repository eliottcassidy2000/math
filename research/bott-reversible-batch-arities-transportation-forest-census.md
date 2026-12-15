# Count trees supporting both orders of arbitrary batch arities

Extend [Neményi's exact two-versus-b classification](https://github.com/eliottcassidy2000/math/commit/93311c0f9a884b06c124d44fc202d0b96b12d17d). Here a,b≥2 and N=ab. A spent-lie repair tree supports both batch arities (a,b) and (b,a) exactly when it can be partitioned into a connected blocks of size b and also into b connected blocks of size a. This follows from tightness of the product of the two signature capacities. Each equal-size partition, when it exists, is unique: a cut edge has a side divisible by the block size, and an uncut edge has one block straddling it with a strictly partial contribution on either side.

## The overlap is a transportation forest

Name the blocks of size b by a left vertices, the blocks of size a by b right vertices. Nonempty intersections are connected (an intersection of subtrees of a tree is a subtree) and are the atoms. Join two opposite block names by an incidence edge e of weight s_e equal to their atom size. Then:

- The incidence graph is a forest with no isolated vertices. Margins are b at every left vertex and a at every right vertex.
- Its components correspond exactly to the original tree components after removing the cuts common to both partitions.
- Within each incidence tree, the weights are forced. Removing an incidence edge, take the side containing its left endpoint. If this side contains x left names and y right names, then s_e=bx−ay. Therefore the admissibility test is exact integrality and positivity at each edge, and balance on each component (the margins are integers).

Indeed if q original edges are cut by both partitions, their union cuts a+b−2−q edges and leaves a+b−1−q atoms. Within each component after removing the q common cuts, adjacent atoms share one block name, so the incidence graph there is connected. The converse holds because a shared name is connected before any common edge is traversed. Thus the incidence graph has a+b vertices, a+b−1−q edges and q+1 components, proving it is a forest. The weight identity follows by canceling internal margins on either shore. Conversely, positivity and the component balance suffice: sum the flow out of each vertex using its branches to recover the prescribed margin.

## Formula and inverse construction

For an admissible labeled incidence forest H, let M_i be the sum of its atom weights in component i. Define W(w_1,…,w_t)=(Σw_i)^(t−2)∏w_i for t≥2 and W(w_1)=1. This is weighted Cayley: each tree edge in the contracted graph chooses independently an endpoint in each weighted vertex.

The contribution of H to the census, before removing the artificial names of both partitions, is

    N! / ∏_e s_e! · ∏_e Cayley(s_e)
      · ∏_{v∈H} W((s_e)_{e∋v}) · W((M_i)_i).

Here Cayley(s)=s^(s−2) for s≥2, and Cayley(1)=1. Assign labels to atoms, choose their internal trees, use a weighted connector among the atoms incident to each block vertex, then use a weighted connector among the incidence components. The connector edges of one block cannot be those of another block: distinct atoms share at most one block name. A connector path in a block keeps the weight of that partition and cuts the other partition. Within an incidence component the construction is connected and the number of connecting edges is (#atoms−1), so it is a tree. The last connector edges cross both partitions. This constructs exactly the input setup, with weights and choices uniquely recovered from the named partitions. Sum over H and divide by a!b!, since both partitions are unique without the auxiliary names. This count concerns all labeled original trees, not isomorphism classes of supports.

When gcd(a,b)=1 the incidence graph has one component. If a|b, every positive weight is a multiple of a, and each right margin is a; thus every right block lies inside a left block, and the graph consists of a disjoint stars. This explains precisely why noncoprime orders can have common cuts, without assuming that all noncoprime orders are nested.

### First new short-width family: a=3

Write b=3q+r. For r=0 the previous nesting applies and there are b!/(q!)^3 labeled support forests. For r=1,2 the support tree has exactly two units of degree excess on the right. The only possibilities are one degree-three right vertex or two degree-two right vertices. In the first case the connector weights are all one, possible only at r=1, with b!/(q!)^3 supports. In the second case the two connectors form a path across the three left blocks. The end weights are r, the two middle weights are 3−r. For r=1 the leaf counts on left are q,q,q−1 (central last), giving 3b!/(q!²(q−1)!) supports. For r=2 each has q leaf neighbors, giving 3b!/(q!)³ supports. Each support type has one common weight contribution in the formula above. In particular the counts do not require enumerating the N^(N−2) original trees.

| a,b | Admissible named supports | Labeled original trees |
|---|---:|---:|
| 2,3 | 6 | 360 |
| 2,4 | 6 | 80,640 |
| 2,5 | 30 | 11,340,000 |
| 3,3 | 6 | 1,837,080 |
| 3,4 | 96 | 2,963,822,400 |
| 3,5 | 360 | 44,134,009,920,000 |
| 3,6 | 90 | 5,907,090,077,336,448,000 |
| 3,7 | 4,410 | 79,012,890,471,021,867,360,000 |
| 4,4 | 24 | 11,285,563,441,152,000 |

Archive transfers: [the simplex-in-cube tournament archive](https://github.com/eliottcassidy2000/math/commit/e9a82f3546f790f3326aca4565f1d841b69c17a9) suggests retaining the common refinement rather than just corner counts; [transportation hostility](https://github.com/eliottcassidy2000/math/commit/2cba7c8913bd7820dadb8d48e381fd24a1911b80) motivates fixed demands versus allowable support; [signed Schur donor-color Cayley dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/90edb3f3fb786854542834aa70f3828b496195e9) suggests preserving weighted ports through the final connector. None makes a claim about prime-array carries.

## Reproduce the finite table

This exhaustive support replay uses 32-bit masks, so restrict it to the displayed small cases. The closed formula above is not so restricted.

```js
const count = (a,b)=>{
 const n=a*b,f=Array(n+1).fill(1n);for(let j=1;j<=n;j++)f[j]=BigInt(j)*f[j-1];
 const power=(z,e)=>BigInt(z)**BigInt(e);
 const cay=s=>s.length<=1?1n:power(s.reduce((x,y)=>x+y,0),s.length-2)*s.reduce((x,y)=>x*BigInt(y),1n);
 let exact=0n,count=0;
 for(let mask=1;mask<2**n;mask++){
  const g=Array.from({length:a+b},()=>[]), E=[], p=Array.from({length:a+b},(_,i)=>i);
  const find=i=>p[i]===i?i:find(p[i]);
  let ok=true;for(let j=0;j<n;j++)if(mask&(1<<j)){
   const u=Math.floor(j/b),v=a+j%b, U=find(u),V=find(v);
   if(U===V){ok=false;break;}p[U]=V;g[u].push(E.length);g[v].push(E.length);E.push([u,v]);}
  if(!ok||g.some(x=>x.length===0))continue;
  const w=new Array(E.length),masses=[],seen=new Set();
  const dfs=(i,par)=>{seen.add(i);let z=i<a?b:-a;
   for(const q of g[i])if(q!==par){const [u,v]=E[q],j=i===u?v:u,t=dfs(j,q);w[q]=j<a?t:-t;if(w[q]<=0)ok=false;z+=t;}return z;};
  for(let i=0;i<a+b;i++)if(!seen.has(i)){const old=new Set(seen);if(dfs(i,-1)!==0)ok=false;if(ok)masses.push(b*[...seen].filter(j=>j<a&&!old.has(j)).length);}
  if(!ok)continue;
  let z=f[n]/w.reduce((x,y)=>x*f[y],1n);
  for(const s of w)if(s>=2)z*=power(s,s-2);
  for(const l of g)z*=cay(l.map(j=>w[j]));
  z*=cay(masses);exact+=z;count++;
 }
 if(exact%(f[a]*f[b])!==0n)throw Error("nonintegral");
 return [count,String(exact/(f[a]*f[b]))];
};
for(const [a,b] of [[2,3],[2,4],[2,5],[3,3],[3,4],[3,5],[3,6],[3,7],[4,4]])console.log(a,b,...count(a,b));
```
