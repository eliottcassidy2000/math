# The three-hole Gilbreath conflicts save exactly one adaptive read

Take the [82 five-block roughness systems](https://github.com/eliottcassidy2000/math/blob/9d89de28381bfd8c2cb158053e566c4fb8c23bca/research/gilbreath-five-roughness-minimal-forbidden-triples.md). Strip the individually forbidden holes, then suppose a tester receives an unknown subset of the remaining holes. One read asks for membership of one named hole. The task is simply deciding whether the selected holes together with the marks form an admissible tuple. It is **not** finding a safe residue class, testing primality, or learning the full subset.

| Optimal fixed reads | Optimal adaptive reads (worst case) | Placements |
|---:|---:|---:|
|0|0|46|
|2|2|20|
|3|3|4|
|4|4|4|
|6|5|8|

Only the eight genuine triple-conflict placements benefit. For the forward all-A-plus-C placement, label the two pair-only holes x,y, their common neighbor z, the two block-2 holes in both triples u,v, and the other block-5 hole w. Thus the minimal incompatibilities are xz,yz,uvz,uvw. All six coordinates are essential: for each variable, set the other members of any minimal conflict containing it to one and all other coordinates to zero. Changing the selected variable changes the outcome. That makes a fixed bank need six reads.

Read z first. If it is absent, only uvw matters; if present, test x∨y∨uv using at most four more reads. This gives five. It cannot be done in four: the unique multilinear polynomial of the rejection indicator has the degree-five monomial zxyuv with coefficient +1 (write it as z[1−(1−x)(1−y)(1−uv)]+(1−z)uvw). Every deterministic decision tree of depth d gives a polynomial of degree at most d by summing its rejecting path indicators. Reflection and switch variants have the same logical form.

The shortest cap-163 pair has two pair conflicts with a common vertex, so its budget is 3 in both modes. The nearest placement has a K₂,₂ conflict graph, giving (x∨y)(u∨v) with degree four and no adaptive saving. These comparisons distinguish the number of independently admissible rough holes from the cost of checking membership in the admissibility complex.

## Full-census replay

Use the linked conflict replay, with its 82 placement states z, primes and minimalForbidden function. For every placement, the fixed cost is the number of vertices in any minimal conflict. The adaptive recursion tracks named yes/no sets. Möbius inversion supplies the independent degree lower bound, which matches the minimax answer throughout this census.

```js
function budget(edges){
const I=[...new Set(edges.flat().map(String))];
const E=edges.map(e=>e.reduce((b,x)=>b|1<<I.indexOf(String(x)),0));
if(I.length>20)throw Error("mask");
const truth=Array.from({length:1<<I.length},(_,x)=>+E.some(e=>(x&e)===e));
const dp=new Map();
function D(y,n){
 const k=y+(n<<I.length);if(dp.has(k))return dp.get(k);
 if(E.some(e=>(y&e)===e)||E.every(e=>n&e))return 0;
 let q=I.length;
 for(let j=0;j<I.length;j++){const b=1<<j;if((y|n)&b)continue;q=Math.min(q,1+Math.max(D(y|b,n),D(y,n|b)));}
 dp.set(k,q);return q;
}
const W=truth.slice();
for(let j=0;j<I.length;j++){const b=1<<j;for(let i=0;i<W.length;i++)if(i&b)W[i]-=W[i^b];}
const degree=Math.max(0,...W.map((w,i)=>w?i.toString(2).replaceAll("0","").length:0));
return [I.length,D(0,0),degree];
}
let budgets={};
for(const g of z){
 const A=g.types.flatMap((k,i)=>X[k].map(x=>x+g.starts[i]));
 const E=minimalForbidden(primes,A,g.U).map(([m])=>g.U.filter((_,i)=>m>>BigInt(i)&1n));
 const [f,d,r]=budget(E);if(d!==r)throw Error("degree bound not attained");
 const k=f+":"+d;budgets[k]=(budgets[k]??0)+1;
}
if(String(Object.keys(budgets).sort())!=="0:0,2:2,3:3,4:4,6:5"||
 [budgets["0:0"],budgets["2:2"],budgets["3:3"],budgets["4:4"],budgets["6:5"]].join()!=="46,20,4,4,8")
  throw Error("read budget census");
```
