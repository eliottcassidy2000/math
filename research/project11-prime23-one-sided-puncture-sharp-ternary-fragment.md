# One missing zero edge plus one ternary fragment identifies the prime-23 chart

The [puncture comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/43ec56d8ed71f308a6e5f0b034ff4cfe6cf66505/sources/project11-prime23-punctured-pair-histogram-decoder.md) gives 472 clean reports for the 506 moving charts if only one zero edge is omitted. The [transient overwrite extension](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d2a90d268dd8c04ba9133b077e5a9174ee91de40/sources/project11-p23-transient-overwrite-two-budget-law.md) asks whether a smaller named fragment repairs that clean loss.

**Exactly one ternary symbol suffices and one bit cannot suffice.** Orient the displacement d and omit {0,d}, keeping the other zero edge in the anonymous histogram. The spare fragment is just the color of the charge at the **retained** neighbor −d, normalized by d in the field:

| Color | Values of q(−d)/d mod 23 |
|:--:|:--|
| 0 | 0,10,12,15,18,19 |
| 1 | 1,2,3,5,6,7,9,11,13,21 |
| 2 | 4,8,14,16,17,20,22 |

Thus one does not have to return another labeled charge value, or restore the whole pair histogram. The ternary label names only a color of a retained edge endpoint. It is a clean guarantee, not a theorem with a wrong fragment or a physical overwrite.

## Exact explanation

Normalize to d=1 (dilation transforms all charges by the common factor d). Of 472 histograms, 440 have one chart, 30 have two, and two have three. The size-three fibers rule out *every* one-bit postprocessing, even a bit depending on the entire hidden chart. Put an edge between two possible values of q(−1) whenever two colliding charts take those values. There are 36 conflicting chart pairs and 30 distinct edges of this value graph. No loop occurs. The six triangles include {0,3,22}; the coloring above separates all edges. By contrast, merely naming q(+1) is not sufficient, even at full precision: some same-histogram charts have equal q(+1). So the opposite neighbor is important.

This is a minimal alphabet statement on these 506 clean charts. It is the same combinatorial mechanism as the [shared-round color constraint](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56552d352992d6747dde0b62873fdf8845688949/research/project11-frobenius-common-extension-rounds-sperner-and-tetrahedron.md) at the graph level: enforce unequal labels *only* across actual confusability edges. It does not transfer the round budget to histogram noise or the terminal Witt witness.

## Replay

```js
const p=23, V=Array.from({length:p},(_,i)=>i), U=V.slice(1), M=x=>(x%p+p)%p;
const inv=[0,...U.map(x=>U.find(y=>x*y%p===1))];
const H=[2,11,20,21,22], pop=x=>x===0?5:x===8?2:H.includes(x)?0:1;
const ell=V.map(x=>{let z=1,v=0;for(const j of U){z=z*x%p;v=M(v+z*inv[j])}return v});
const G=V.map(c=>c?M(U.reduce((s,d)=>s+pop(d)*c*ell[d*inv[c]%p],0)):0);
const rows=U.flatMap(t=>V.map(a=>({t,a,q:V.map(c=>M(t*(G[M(a+c*inv[t])]-G[a])))})));

const colors=[
 [0,10,12,15,18,19],
 [1,2,3,5,6,7,9,11,13,21],
 [4,8,14,16,17,20,22]
];
const col=V.map(a=>colors.findIndex(s=>s.includes(a)));
const ix=new Map();
for(const r of rows){
 const key=U.map(c=>{const a=r.q[c],b=r.q[M(c+1)];
  return 23*Math.min(a,b)+Math.max(a,b);
 }).sort((a,b)=>a-b).join(",");
 if(!ix.has(key))ix.set(key,[]);
 ix.get(key).push([r.q[22],r.q[1]]);
}
const sizes={},edge=new Set();
let all=0,badOpposite=0;
for(const a of ix.values()){
 sizes[a.length]=(sizes[a.length]??0)+1;
 for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){
  ++all;
  const [p,r]=a[i],[q,s]=a[j];
  if(r===s)++badOpposite;
  if(col[p]===col[q])throw Error("same color");
  edge.add([p,q].sort((u,v)=>u-v).join(","));
 }
}
if(JSON.stringify(sizes)!=='{"1":440,"2":30,"3":2}'||
   all!==36||edge.size!==30||!badOpposite)throw Error("census");
```

## The coarser targets need even less

For packet budget exactly two histograms are ambiguous. The retained-neighbor value conflicts are precisely {8,9} and {15,21}. Thus the single membership bit q(−d)/d∈{9,21} is both sufficient and necessary for this coarser target; no fragment at all is needed for the spare flag. This is not the answer to the whole-chart recovery problem, whose size-three ambiguity fibers persist.

To verify, also retain each pair's source row r when constructing the lists in the replay. Across comparisons with different pop(r.a), the set of sorted endpoints q(−1) is exactly the two named pairs. Across comparisons with different indicators G(r.a)=7 there are no edges.
