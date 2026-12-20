# The fifth erasure of the 24-lane elliptic trace bank

The explicit [24-lane bank](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md) used in [Shannon's four-erasure optimum](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md) fails on exactly **129 of the 42,504** possible five-erasure masks. Each bad mask affects **exactly one** named CM row. With the rows fixed, one extra lane repairs at most **57** of these masks, uniquely at lane 96. Two extra lanes repair at most **92**, for exactly two pairs: (96,153) and (153,292). These are extension optima for this fixed bank and named basis, not a lower bound for arbitrary 26-lane banks, and not BSD.

## Exact overlap test

Suppose the ambient binary code has minimum distance at least seven, every named row has weight seven, and its named outside projections have minimum distance at least five. Let E be a five-site erasure. It can damage a name r only if E avoids the support R of r and some word projects to exactly E outside R. This gives precisely one nonzero quotient word at that name, since the projection has kernel the span of r.

Let names r,s both fail, and pick words u,v projecting to E off R,S respectively. The word u+v is supported in R∪S, so its projection off R is contained in S∖R. The same is true of u+v+s, and these projected weights sum to at most seven. At least one is zero, because two nonzero projected words would have weights at least five each. Therefore u+v lies in the span of r,s. After toggling r on one lift and s on the other, the two witnesses coincide: a codeword supported in E∪(R∩S), with E retained. Ambient distance seven and the pair intersection cap two then force R∩S to have exactly two sites and the common word to occupy both. Conversely any weight-seven word of this form gives both failures. In fact if three or more names fail, the common seven-word is the same: at each failed name its other lift has weight ten (toggle a weight-seven name intersecting it in two sites). Thus every multi-name loss requires a *single* two-site core shared by all failing names in that word.

For the stated bank, the nine per-name counts are 13,15,14,15,15,15,15,13,14 and their support sets are pairwise disjoint. To repair one tight projection with new lane x, its named row bit must be zero and the competing word bit must be one. The latter bit is independent of the representative because the named bit is zero. Thus a repair is a named edge-union objective, as in the [prime guard ledger](https://github.com/eliottcassidy2000/math/blob/52224a717d918b9cae744a9906c495d09de8c153/research/weil-gilbreath-two-erasure-fixed-start-edge-frontiers.md), not a sum of two independent repair sizes. The [matched-cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps supports before contraction; the [named projection circuit criterion](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md) explains why whole-code distance is insufficient. Here the tight weight-seven cover forces the hidden two-site core.

## Replay

All 487 unused nonzero labels and all their unordered pairs are included. The repair universe consists of the five masks on the *original* lanes, as appropriate for extension: full five-erasure safety would in particular repair all of them. Other masks are not asserted safe.

```js
const C=[274,417,262,280,288,448,128,9,18,40,80,37,75,98,196,81,46,5,2,152,160,132,17,332];

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function evalBank(C){
const W=Array.from({length:512},(_,u)=>C.reduce((s,c,j)=>s|((pc(u&c)%2)<<j),0));
const D=new Map();
for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(!(u>>i&1)){const a=W[u]&~W[1<<i];if(pc(a)!==5)continue;D.set(a,(D.get(a)||0)|(1<<i));}
const hist={},byName=Array(9).fill(0),joint=Array.from({length:9},()=>Array(9).fill(0));
for(const [,v] of D){hist[pc(v)]=(hist[pc(v)]||0)+1;for(let i=0;i<9;i++)if(v>>i&1){byName[i]++;for(let j=i+1;j<9;j++)if(v>>j&1)joint[i][j]++;}}
hist[0]=42504-D.size;
return {hist,byName,joint,witness:[...D].filter(([k,v])=>pc(v)>=3),minAmbient:Math.min(...W.slice(1).map(pc))};
}

const A=evalBank(C);
const B=(()=>{

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const W=Array.from({length:512},(_,u)=>C.reduce((s,c,j)=>s|((pc(u&c)%2)<<j),0));
const F=[];
for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(!(u>>i&1)&&pc(W[u]&~W[1<<i])===5)F.push([i,u]);
const A=Array.from({length:511},(_,i)=>i+1).filter(x=>!C.includes(x)).map(x=>{
 let m=0n;F.forEach(([i,u],j)=>{if(!(x>>i&1)&&(pc(x&u)&1))m|=1n<<BigInt(j)});return [x,m];
});
const count=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let best=0,one=[],best2=0,two=[];
for(let i=0;i<A.length;i++){let n=count(A[i][1]);if(n>best){best=n;one=[]}if(n===best)one.push(A[i][0]);for(let j=i+1;j<A.length;j++){let d=count(A[i][1]|A[j][1]);if(d>best2){best2=d;two=[]}if(d===best2)two.push([A[i][0],A[j][0]])}}
return {best,one,best2,two,total:F.length,A:A.length};
})();
if(String(A.byName)!=="13,15,14,15,15,15,15,13,14"||A.hist[0]!==42375||A.hist[1]!==129||
   Object.keys(A.hist).length!==2||A.minAmbient!==7||
   B.best!==57||String(B.one)!=="96"||B.best2!==92||JSON.stringify(B.two)!=="[[96,153],[153,292]]")throw Error("certificate");
console.log(A,B);
```
