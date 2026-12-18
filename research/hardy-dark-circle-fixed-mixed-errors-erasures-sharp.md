# Sharp fixed dark-circle bank with mixed errors and erasures

Take a clean anchor star on the circle and m≥3 other labels. Choose the fixed bank of **extra** pairs before learning which label, if any, is antipodal. At most t extra answers may be wrong and e others missing at known positions. No pair is repeated. The exact minimum number of extra reads is
```
ceil(m(2t+e+2)/2),  when m≥2t+e+3;
impossible otherwise.
```
Add m for the clean anchor readings. The [fixed one-kind error result](https://github.com/eliottcassidy2000/math/blob/6d26d60d99cf33948dc2faf813a2f91b5b671fe6/research/dark-circle-anchor-fixed-pair-read-errors-optimal-cycle-powers.md) is the even-degree case of the construction when e=0; odd erasure budgets require an additional long-chord pattern, not simply another cycle power.

## Exact cut criterion

Once the anchor distances are known, all labels other than the possible antipode have an unresolved side bit (up to common reversal). An informative extra pair reads their XOR. An antipode's side is unneeded and every extra pair involving it is uninformative. Changing a set of bits changes exactly the read edges across its cut. Thus the XOR bank corrects t errors and e erasures if and only if the minimum cut has size at least d=2t+e+1. The same must hold after any one comparison vertex is removed, since every label is a possible antipode, with remaining radii distinct. Erasing arbitrary coordinates and corrupting unknown ones gives precisely the distance test 2t+e<distance.

Therefore each vertex needs degree at least d+1 before the possible deletion (delete any neighbor of a minimum-degree vertex). This gives ceil(m(d+1)/2), and a simple graph cannot meet the degree bound unless m≥d+2. The constructions below have vertex-connectivity at least d+1 and attain the edge count, so deleting any possible antipode leaves vertex-connectivity at least d, hence edge-connectivity at least d. The cut criterion is satisfied.

## Sharp bank construction

Write D=d+1. Start with a comparison cycle in any label order and query all pairs at cyclic distances 1 through floor(D/2). For even D=2k this suffices. For odd D=2k+1 add:
- at even m=2s, the s antipodal pairs of the **query cycle**;
- at odd m=2s+1, the s+1 pairs (i,i+s) for 0≤i≤s.

These query-cycle positions do not refer to the physical antipode. The odd additions are distinct and their count is exactly what the degree lower bound requires. Removing fewer than 2k cycle vertices cannot disconnect the base bank: separation needs two missing cyclic runs of length at least k. Removing exactly 2k can only disconnect it into two surviving consecutive intervals separated by exactly k missing vertices on each side. Let A be the shorter interval. For even m the antipode of the first vertex of A lies in the other interval. For odd m both possible farthest neighbors of every vertex of A lie in the other interval: if A is indexed 0,…,a−1, the other interval is a+k,…,a+k+b−1, with b≥a+1 and s=(a+b−1)/2+k. The two farthest positions are obtained by adding s or s+1 modulo m. Every vertex has at least one of those long queried pairs, regardless of the shift of the odd long-chord pattern. This proves the asserted connectivity and completes the mixed-fault bound.

For one wrong extra answer and one known erasure, the first feasible size is m=6: it needs all 15 extras. At m=7 the sharp count is 18, using the distance-two cycle power with four extra long chords. This optimization is for the fixed bank with a clean anchor; it does not resolve feedback budgets or faults on anchor responses.

## Replay

Checks 66 optimal-size graphs and 81,924 vertex-deletion masks through m=13.
```js
function harary(n,d){
 const E=new Set(),add=(u,v)=>E.add(Math.min(u,v)*n+Math.max(u,v));
 const k=Math.floor(d/2),s=Math.floor(n/2);
 for(let i=0;i<n;i++)for(let j=1;j<=k;j++)add(i,(i+j)%n);
 if(d&1)for(let i=0;i<s+(n&1);i++)add(i,i+s);
 return [...E].map(v=>[Math.floor(v/n),v%n]);
}
function pop(a){let n=0;for(;a;a&=a-1)n++;return n;}
let graphs=0,masks=0;
for(let n=3;n<=13;n++)for(let d=1;d<n;d++){
 if(d===1)continue;
 const E=harary(n,d);
 if(E.length!==Math.ceil(n*d/2))throw Error("budget");
 for(let mask=0;mask<1<<n;mask++)if(pop(mask)<d){
  const alive=((1<<n)-1)^mask;let seen=alive&-alive,old;
  do{old=seen;for(const [a,b] of E){
   if((seen>>a&1)&&(alive>>b&1))seen|=1<<b;
   if((seen>>b&1)&&(alive>>a&1))seen|=1<<a;
  }}while(seen!==old);
  if(seen!==alive)throw Error([n,d,mask]);masks++;
 }
 graphs++;
}
console.log({graphs,masks});
```
