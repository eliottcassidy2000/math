# The full Fano scale-four hole costs exactly 24 negative rows

Let D be the [forced septenary triple transport](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md). The [nonnegative invariant classification](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md) leaves a hole at 4D even though 8D and 12D have nonnegative lifts. In a signed integral lift invariant under all 168 Fano relabelings, measure negative mass by the sum of the absolute multiplicities of individual negative rows.

**At 4D the minimum negative mass is 24, and there are exactly two attaining signed invariant lifts.** Each has 180 positive rows counting multiplicities and one whole 24-row negative orbit. Write [p] for the sum of the distinct relabelings of the permutation p; then the two exact identities are

    4D = [1237564]+[1254637]+2[1367452]+[2143576]−[1256437],
    4D = [1237564]+[1256437]+2[1367452]+[1432765]−[2143576].

Both equations mean equality after applying triple transport. Signs are orbit coefficients, not signs on arcs or on cells. This sharpens the capacity obstruction at scale four, not the existence question for an unscaled nonnegative bank. In particular it is distinct from the [unscaled signed lift without full symmetry](https://github.com/eliottcassidy2000/math/blob/2810d86983f9c9f9a2f3a8d4b9e28a6c4e8d9756/research/hardy-septenary39-unscaled-signed-lattice-realization.md).

## Exact replay

Use the linked nonnegative classification's replay through creation of the 46-column map C. Subtracting a negative orbit is equivalent to adding its column to the nonnegative demand. At budget 24 only three orbits can be negative: sizes 8, 24, 24. Thus there are only six possible negative parts, including empty. For each, forbid its orbits on the positive side (use net coefficients), then choose any unfilled cell and branch over all individually capacity-compatible columns that hit it. Every completion must use one of those columns; each branch reduces the nonnegative total demand. The shortest candidate list gives the following tiny exhaustive replay. Repeated orderings are identified as the same multiset.

```js

const A=[...C].map(([name,c])=>({name,c,size:c.reduce((a,b)=>a+b)/35}));
const short=A.filter(a=>a.size<=24).map(a=>[a.name,a.size]);
const cases=[[],[1],[1,1],[1,1,1],[0],[2]];
const output=[];
for(const indices of cases){
 const negative=indices.map(i=>short[i][0]), blocked=new Set(negative);
 const R=Array.from(desired,v=>4*v);
 for(const q of negative)C.get(q).forEach((v,k)=>R[k]+=v);
 const P=A.filter(a=>!blocked.has(a.name));
 const W=new Set(),used=[];let nodes=0;
 function f(){
  nodes++;
  const live=P.filter(({c})=>c.every((v,k)=>v<=R[k]));
  let best;
  for(let k=0;k<R.length;k++)if(R[k]){
   const hit=live.filter(({c})=>c[k]>0);
   if(!hit.length)return;
   if(!best||hit.length<best.length)best=hit;
  }
  if(!best){W.add(used.slice().sort().join(","));return;}
  for(const {name,c} of best){
   c.forEach((v,k)=>R[k]-=v);used.push(name);
   f();
   used.pop();c.forEach((v,k)=>R[k]+=v);
  }
 }
 f();output.push([negative,nodes,[...W].sort()]);
}
const expected=[
 [[],6,[]],
 [["1367452"],10,[]],
 [["1367452","1367452"],12,[]],
 [["1367452","1367452","1367452"],14,[]],
 [["1256437"],16,["1237564,1254637,1367452,1367452,2143576"]],
 [["2143576"],14,["1237564,1256437,1367452,1367452,1432765"]]
];
if(JSON.stringify(short)!=='[["1256437",24],["1367452",8],["2143576",24]]'||
 JSON.stringify(output)!==JSON.stringify(expected))throw Error("signed lift census");
console.log(output);

```
