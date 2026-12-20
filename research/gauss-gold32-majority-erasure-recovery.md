# One surviving Gold32 bridge regenerates the entire register under comparison majority

Combine [Hadamard's median completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) with [Heraclitus's bridge erasure law](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md). Keep both optimal components, but retain an arbitrary subset of the named bridges. Under named-comparison majority:

| Starting bridge subset | Closure at 55 | Closure at 56 or 57 |
|---|---:|---:|
| Empty | 136 vertices, 2 components | 68 vertices, 2 components |
| Any nonempty subset | 140 vertices, connected | 70 vertices, connected |

Most importantly, **each erased legal bridge can be regenerated in a single vote from three legal orders using any one surviving bridge**. No cycle-valued input is needed. If there is no bridge, no number of comparisons or votes can synthesize one this way.

Write the core schedules as [ax] c b [ef], a c x b [ef], [abc] [xef], where (a,b,c,x,e,f)=(340,782,1564,543,603,1865). For the target bridge orientation w of e/f and of the optional tail pair, take the optimal orders a x c b [ef]_w and a c b x [ef]_w with the tail also set to w. They agree in all coordinates except whether x precedes c and whether x precedes b. Their majority with the survivor takes both these bits from the survivor, and everything else from the two optimal orders. It is exactly the target bridge. Equivalently: every bridge lies in a square or edge of one-round recovery; erasure can damage the available swap metric without damaging this algebraic reconstruction.

The two phase bits are equal on all optimal orders. Equality of named bits is preserved by majority, so the empty bridge bank can never reach the mixed phase. For closure counts, the small phase stays unchanged and the large phase fills both hexagons independently. More explicitly, put P=[c before x], Q=[b before x], R=[x before a], and let T encode deviations from the fixed small-core comparisons inside abc and between x and e,f. The closed family has Q<=P, R<=1-P, each T_i<=Q, and add P=Q in the empty case. All these constraints are implications between signed bits, preserved by majority. There are 4 small and 64 large core orientations, plus 2 in the mixed phase if present. The independent tail pair doubles the counts. The phase gap implies that no single-comparison edge joins the components in the empty case.

## Wider dictionary

For any unconstrained n-name block, the majority closure of its transitive orientations consists of *all* tournaments on the block. A prescription on any two edges extends to a total order because two directed edges cannot form a directed cycle. For any target restriction on k>=3 edges, take three different edges to omit, realize the three (k-1)-edge restrictions by induction, and take majority. This yields the full target on k edges. Thus any block-gluing dictionary that adds the majority operation must distinguish a total-order state, a cyclic tournament state, and a missing phase bit. None of these finite combinatorial constructions implies an arithmetic rank result.

## Exact replay

```js
const perm=s=>s.length?[...s].flatMap((x,i)=>perm(s.slice(0,i)+s.slice(i+1)).map(w=>x+w)):[""];
const prod=(...A)=>A.reduce((u,v)=>u.flatMap(x=>v.map(y=>x+y)),[""]);
const med=(a,b,c)=>(a&b)|(a&c)|(b&c);
for(const tail of [[""],["uv","vu"]]){
 const names="abcxef"+(tail.length===2?"uv":"");
 const mask=s=>{let k=0,m=0;for(let i of names)for(let j of names)if(i<j)m|=(s.indexOf(i)<s.indexOf(j))<<k++;return m;};
 const small=prod(perm("ax"),["cb"],perm("ef"),tail).map(mask);
 const large=prod(perm("abc"),perm("xef"),tail).map(mask);
 const bridge=prod(["acxb"],perm("ef"),tail).map(mask);
 for(let b=0;b<(1<<bridge.length);b++){
  const survivors=bridge.filter((_,i)=>b>>i&1);
  for(const u of survivors)for(const v of bridge)
   if(!small.some(s=>large.some(t=>med(u,s,t)===v)))throw Error("one vote");
  const C=new Set([...small,...large,...survivors]);
  for(let old=0;old!==C.size;){
   old=C.size;const v=[...C];
   for(let i=0;i<v.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)C.add(med(v[i],v[j],v[k]));
  }
  if(C.size!==(b?70:68)*tail.length||bridge.some(v=>C.has(v)!==!!b))throw Error("closure");
 }
}
```
