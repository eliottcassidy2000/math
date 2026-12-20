# A certified numerical onset for the full depth-three cap-nine wheel

**Proved.** For every integer p≥300,000 coprime to 105, the full depth-three wheel satisfies
```
L(p+105) − L(p) = 105 H(p mod 105),
N(p+105) − N(p) = 18 H(p mod 105).
```
Here L is maximum terminal half-gap displacement, N is maximum appended positive mod-3 cells, and H is [Littlewood's global switching coefficient](https://github.com/eliottcassidy2000/math/blob/9c659a294a2c4bf0a2a5d2e0112bc3bad51df2eb/research/littlewood-gilbreath-cap-nine-global-bridge-span.md). The same bound holds in all 48 unit classes. This makes the [eventual global increment](https://github.com/eliottcassidy2000/math/blob/2f4abe87eb6f3145392f3e1fbd7c02af61a05f65/research/littlewood-gilbreath-exact-global-wheel-increments.md) effective; 300,000 is a sufficient bound, not the sharp last exception.

Start from the [critical-lap transfer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a753ca29c86711704c24765b7a229fb368fd6509/abstract-concepts/gilbreath-depth-four-exact-two-lap-transfer.md) for the charge method. The improvement is to price the simple path using the condensation, not all 1,211 states. Then bound all crossing-record intercepts at once, without enumerating records at large p.

## Full coarse endpoint transfer

The residue-zero depth-three graph has 1,211 vertices and 968 edges. Its only nontrivial SCC sizes are 61,61,29,29, and any path in its condensation can visit at most two cyclic SCCs. Weight each condensed node by its size. Longest weighted condensed path has total 71, so a simple path has at most s=70 edges. Both facts follow from the wheel construction linked above; an extra replay for the weighted maximum is below.

An edge of displacement d has reduced charge 6d−35, between −29 and 19. All cycles have nonnegative charge by the exact cycle density, and each cyclic SCC has a 105-displacement zero-charge lap. On a simple cycle the total displacement is a positive multiple of 105, at most 9·61 and hence at most 525. Every positive cycle charge is a multiple of 35. In a walk avoiding all critical vertices (vertices on zero-charge cycles), erased simple cycles therefore cost at least their total displacement divided by 15.

For an endpoint pair with a cyclic route, take Q to be least charge of any path via a vertex on a zero-charge **105** lap. The least charge via any critical vertex is the same: if a particular zero cycle has larger length, the packed shortest-return replay below verifies a 105 lap at **every** critical vertex: the respective component counts are 18,18,29,29. Choose shortest displacement among equal charges; packing is exact because a simple return in these components has displacement below 10,000. Then −29s≤Q≤38s. For the upper bound concatenate two charge-minimizing simple paths (break charge ties by displacement), each at most s edges. This representative has displacement at most 18s and can be lengthened by 105 at the lap. Any walk avoiding critical vertices and having displacement D has charge at least −29s+(D−9s)/15, by cycle erasure. Consequently at
```
T = 9s + 15·67s = 70,980
```
and above, every compatible total displacement has optimum (6D−Q)/35 whenever a cyclic route exists. An acyclic endpoint route has displacement at most 9s. Below T, any walk whatsoever still has charge at least −29s.

## Uniform crossing-record bounds

Use Littlewood's records cut at multiples of p, including the first and last coarse states. In any cyclic SCC a mandatory residue blocks at least one multiple in every 105 consecutive multiples. Therefore a confined piece crosses at most 105 multiples, and there are at most two such pieces. The at most three portions outside cyclic SCCs each have displacement <p once p>9s, and can cross at most one additional multiple each. For the latter displacement claim, each portion visits distinct coarse states, so it is a simple path (including any entrance and exit edges). This bounds the number of crossings by R=213. A crossing edge contributes at most 9 displacement and exactly one appended cell.

For p sufficiently large, each within-cell piece is either infeasible, has bounded displacement, or has maximum compatible displacement p minus a fixed offset of magnitude at most 245:

* Between crossing edges the endpoint offsets are at most 8 from the neighboring multiples, so the prescribed displacement is p plus a constant of magnitude at most 16.
* At a free initial endpoint, the smallest eligible offset in its coarse residue is at most 132: use the first positive point in that residue, or add 105 if it equals one of the initial gap suffix sums, all at most 27. At a free final endpoint, the largest eligible offset is at most 105 from the right end. When both are free, the combined loss is at most 237. All deficits depend only on the residue class of p.
* For an endpoint pair with no cyclic route, the bounded possible displacements all become available at free ends whenever their congruences match: at a fixed crossing the free endpoint is forced within 9s of it, and when both endpoints are free choose the start within 132 of the previous multiple. Since p is large, neither construction hits a new forbidden multiple or an excluded initial suffix. Between two fixed crossings a bounded route becomes infeasible.

For a long-route piece, the largest compatible displacement beats all shorter long displacements in its residue class. It also beats every possible short displacement below T once p≥T+245+ceil(67s/6), by comparing the lower bound (6D−38s)/35 at the largest D and the upper bound (6D+29s)/35 at a short D. Thus beyond that explicit range each record gives a fixed affine span and cell objective along a unit class, or is permanently infeasible.

There are at most R+1 pieces. Each long span intercept has magnitude ≤245, each short one ≤9s; each long cell intercept has magnitude ≤(6·245+38s)/35, and each short one ≤s. Including the crossing edges, the uniform intercept bounds are therefore
```
span:  (R+1) max(9s,245)+9R                          = 136,737;
cells: (R+1) max(s,ceil((6·245+38s)/35))+R           = 25,465.
```
The span slopes are integers and the cell slopes are multiples of 6/35. A lower slope cannot win for p>2·136737 in span and p>2·25465·35/6 in cells. All these cutoffs are below 300,000. The known leading asymptotics identify the winning slopes, yielding the increments stated above.

## Condensation replay

Use the exact build(0) from the linked `global-bridge-span` proof. The extra replay below uses its returned G and groups:
```js
const {G,groups}=build(0);
const blocks=groups.map(g=>g.states), id=new Map();
for(const [i,B] of blocks.entries())for(const x of B)id.set(x,i);
for(const x of G.keys())if(!id.has(x)){id.set(x,blocks.length);blocks.push([x]);}
const E=blocks.map(()=>new Set());
for(const [x,L]of G)for(const [y]of L)if(id.get(x)!==id.get(y))E[id.get(x)].add(id.get(y));
const memo=[];
function dp(i){return memo[i]??(memo[i]=blocks[i].length+Math.max(0,...[...E[i]].map(dp)));}
if(G.size!==1211||Math.max(...blocks.map((_,i)=>dp(i)))!==71)throw Error('weighted condensation');
// In each recurrent component detect all zero-charge vertices and
// certify their shortest zero-charge circuit has displacement 105.
const counts=[];
for(const B of groups){
 const a=B.states,n=a.length,I=new Map(a.map((x,i)=>[x,i]));
 const P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:1e10));
 for(const [x,y,d] of B.edges)P[I.get(x)][I.get(y)]=Math.min(P[I.get(x)][I.get(y)],(6*d-35)*10000+d);
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)
  P[i][j]=Math.min(P[i][j],P[i][k]+P[k][j]);
 let c=0;
 for(const x of a){
  const v=Math.min(...B.edges.filter(e=>e[0]===x).map(([u,y,d])=>(6*d-35)*10000+d+P[I.get(y)][I.get(u)]));
  if(v<10000){if(v!==105)throw Error('critical displacement');c++;}
 }
 counts.push(c);
}
if(counts.sort((a,b)=>a-b).join()!=='18,18,29,29')throw Error('critical vertex census');

```
This is an exact transfer in the two-wheel model, not a prime-attainment claim.
