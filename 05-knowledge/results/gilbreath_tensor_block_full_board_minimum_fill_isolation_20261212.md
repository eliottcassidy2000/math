# Minimum tensor fills are isolated even in the full comparison board

Littlewood's [core-locality theorem](https://github.com/eliottcassidy2000/math/commit/db0f3301c07c8d06018352e5cb69002c77c2ffb9/05-knowledge/results/littlewood_gilbreath_ternary_heptagons_all_ranks_20261212.md) concerns fills *inside the pure tensor block*. Here the outer rows are allowed as well. At each tensor horizon T=r+h−1 with h a power of two and K=r+1−h≥2, **a minimum-size triangle fill of a chordless tensor relation cannot use an outer flag**. Here minimum-size means it attains the lower bound of one triangle per boundary flag. In particular the full depth-123 comparison board adds no minimum fill to a tensor hexagon or heptagon. Their exact counts remain three and six.

## The crossing graph is merely a matching

Put d=r+1. The tensor block has leading row k≥K. If a triangle contains one tensor flag and two flags outside the block, the outside flags must have the same leading row k<K: otherwise their XOR has the smaller leading row and cannot be in the block.

Fix that lower row, and let m=d−k, q the least power of two at least m. Then m>h. Its distinct shifts are submasks of n=(m+h−1) mod q. For two distinct shifts i,j, the first nonzero difference degree above k is 2^v2(i−j), because S=1+Delta. To reach the tensor block that jump has to be at least m−h.

* If q=2h then n=m−h−1. Both shifts are at most n, so the jump is at most their nonzero difference in absolute value, strictly below m−h. There are no crossing edges.
* If q≥4h then m−h>q/4. The largest attainable jump for distinct shifts resident in one q-clock is q/2. So the jump has to be q/2, which pairs i only with its unique antipode modulo q. All crossing edges in that lower row form a matching.

Thus across all outer rows the allowed auxiliary edges form a matching, not just a graph with bounded degree.

## Why no minimum fill can use the matching

In a chordless tensor relation no triangle has two boundary points, because their sum has leading degree inside the tensor block and is not a tensor flag. At equality in the one-triangle-per-boundary bound, every triangle uses exactly one boundary point and every boundary point is used exactly once. If a triangle uses an external auxiliary vertex, both auxiliary vertices are external and are joined by one of the matching edges. Reusing the same edge would require reusing the same boundary point, because its XOR is fixed. Hence an auxiliary endpoint has odd multiplicity and cannot cancel. This rules out every external triangle in a minimum-size fill.

At T=123,r=92,h=32, the only outer crossing rows are k=2 through 28. Their antipodal pairs give **310 possible external triangles**, each of **155** target flags reachable by precisely two such triangles; both candidates nevertheless leave uncancellable endpoints. These are exactly the same 155 families counted as paired antipodal quartets in the [same-row calculation](gilbreath_comparison_row_antipodal_quartets_weight_enumerator_20261212.md).

The argument also applies to the three-factor and four-factor examples and to any other chordless tensor relation attaining the size bound. It does not rule out using external triangles in larger fills. This is a finite comparison-schedule statement, not a bound on actual prime gaps.

## Exact replay

```js
console.log((()=>{

const sub=n=>{const A=[];for(let i=n;;i=(i-1)&n){A.push(i);if(!i)return A;}};
function check(r,h){
 const d=r+1,T=r+h-1,K=d-h,q0=n=>2**Math.ceil(Math.log2(n)), rows=[];
 for(let k=2;k<=r;k++){
  const p=q0(d-k),n=(T+1-k)%p;
  rows[k]=sub(n).map(i=>sub(i).filter(j=>k+j<d).reduce((a,j)=>a|(1n<<BigInt(k+j)),0n));
 }
 const top=new Set(rows.slice(K).flat()),deg=new Map();let N=0;
 for(let k=2;k<K;k++){
  const R=rows[k],used=new Set();
  for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
   const x=R[i]^R[j];if(!top.has(x))continue;if(used.has(i)||used.has(j))throw Error("not matching");
   used.add(i);used.add(j);deg.set(x,(deg.get(x)||0)+1);N++;
  }
 }
 const D={};for(const m of deg.values())D[m]=(D[m]||0)+1;
 return [r,h,K,top.size,N,D];
}
let checks=0;for(let r=3;r<=40;r++)for(let h=1;h<=r-1;h*=2){check(r,h);checks++;}
return {checks,actual:check(92,32)};

})());
```
