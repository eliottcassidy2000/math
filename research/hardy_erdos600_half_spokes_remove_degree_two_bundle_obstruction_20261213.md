# Erdős #600: split the donor pair to remove every degree-two bundle obstruction

[Weil’s paid graft](https://github.com/eliottcassidy2000/math/blob/6106a32c832299bf3708eb19d177033bf10524ef/research/erdos600-two-link-paid-graft-hall-expansion.md) moves both endpoints of chosen donor pairs. [Euler’s one-shore reduction](https://github.com/eliottcassidy2000/each-problem/commit/57d06cbea64d0a0111cad8d6bc639a3292ff390e) leaves neutral small parallel bundles under the rule requiring whole pairs. The atlas's [guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) suggests exposing the two slots of each pair separately. With this change even the sealed bundles pay, without reversing donor and recipient.

**Theorem.** For a cap-one extremizer at order n, put g=F₂(n)−F₁(n). At any ordered central edge, the number m of donor pairs having **exactly two** recipient-pair contacts is at most 29(g+3)/4. No degree bound is required on the other donors or the recipient shore. This does not show that a central edge with many such pairs must exist.

## The unpaid half-spoke move

Use Weil's notation: x is the prospective hub, w the old donor hub, A the link pairs of x and B the link pairs of w after removing their unique common triangle. Each occupied A–B panel is a matching on the two actual endpoints. Remove the central triangle. For a single B-pair with exactly two recipient contacts:

1. If one donor endpoint touches both recipient pairs, insert **only** its x-spoke. Its two old contacts give exactly two pages, no old x-spoke is used twice, and its donor partner need not move.
2. Otherwise the two occupied panels are single edges incident to opposite donor endpoints. Insert **both** x-spokes. Each gets one page through its old contact and one through the donor partner. No old recipient x-spoke gets more than one extra page.

All surviving old edges retain their original page, since only complete triangles were deleted in the cap-one graph. Old edges not incident to x gain at most one page through x. Selected donors are allowed to come from several disjoint recipient-pair neighborhoods: their endpoints cannot meet across distinct B-pairs because the link of w is a matching. Therefore case 1 or 2 gives at least one edge of pre-central gain per selected donor, with no payments. In particular every isolated degree-two bundle gives a positive pre-central gain, including all-full panels and the all-single pattern where all contacts are concentrated on one endpoint. This is not an improvement of the whole-pair test; it is a different move.

## Linear bound without counting the exceptional bundles

On the active recipient pairs form the loopless multigraph L, suppressing precisely the m degree-two donors to edges. Other donors need not move. Let v be the number of active recipients, ν a maximum matching size in the underlying simple graph, and h=g+3. The matching selects ν donors with disjoint recipient-pair neighborhoods. The unpaid endpoint move gives ν≤h.

Let T be the 2ν endpoints of a maximum matching, a vertex cover. Pay for the recipient pairs in T, move every internal donor and, for each outside active recipient, one incident crossing donor. This satisfies the coarser pair-matching rule and gives pre-central gain
```
2(|E(L[T])|+v−2ν)−6ν ≥ 2v−8ν,
```
since |E(L[T])|≥ν. Therefore v≤h/2+4ν≤9h/2. Finally pay for all v active recipients and move all m selected donors, giving 2m−3v≤h. Combining yields 4m≤29h.

This does not settle [Erdős #600](https://www.erdosproblems.com/600). It rules out a dense supply of degree-two donors on a bounded-gap subsequence even on an ordered central edge with arbitrarily many higher-degree donors. The next case is degree three: a donor endpoint with three surviving contacts is overloaded, and the zero-payment argument is no longer automatic.

## Exact endpoint census for triple bundles

Each occupied two-by-two panel has six nonempty matching choices. The replay enumerates all 6^6=46,656 labeled bundles. Compare the best pre-central gain in either direction using only whole pairs versus arbitrary endpoints, allowing recipient payments. In this census 8,992 labeled cases are neutral for whole pairs, but all gain at least one with endpoint selection.
```js

const masks=[1,2,4,8,6,9];
function gain(A,B,C,full){
 let best=0, proof=null;
 for(let D=0;D<1<<A;D++)for(let R=1;R<1<<(2*B);R++){
  if(full&&Array.from({length:B},(_,i)=>R>>(2*i)&3).some(x=>x===1||x===2))continue;
  const T=C.map((row,a)=>(D>>(a>>1)&1)?0:row&R);
  if(T.some(t=>t&&(t&(t-1))))continue;
  let g=0, good=true;
  for(let i=0;i<2*B;i++)if((R>>i)&1){
    let b=(R>>(i^1))&1;
    for(const t of T)b+=(t>>i)&1;
    if(b<1||b>2){good=false;break;}
    g++;
  }
  for(let m=D;m;m&=m-1)g-=3;
  if(good&&g>best){best=g;proof=[D,R];}
 }
 return [best,proof];
}
const results={}, witnesses={};
let types=0;
for(let j=0;j<6**6;j++){
 let t=j,P=[];
 for(let i=0;i<6;i++){P.push(masks[t%6]);t=Math.floor(t/6);}
 const C=[0,0,0,0],Q=[0,0,0,0,0,0];
 for(let a=0;a<2;a++)for(let b=0;b<3;b++)for(let x=0;x<2;x++)for(let y=0;y<2;y++)
  if((P[a*3+b]>>(2*x+y))&1){C[2*a+x]|=1<<(2*b+y);Q[2*b+y]|=1<<(2*a+x);}
 const one=Math.max(gain(2,3,C,true)[0],gain(3,2,Q,true)[0]);
 const g=gain(2,3,C,false), h=gain(3,2,Q,false), two=Math.max(g[0],h[0]);
 const key=one+":"+two;
 results[key]=(results[key]||0)+1;
 witnesses[key]??=[P,g,h];
 types++;
}

if(types!==46656 || Object.keys(results).some(k=>k.endsWith(":0"))||
 (results["0:1"]+results["0:2"]+results["0:3"])!==8992)
 throw Error("bundle census");
```

## Allowing fewer than two contacts (same constant)

Independently, [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/d95e54cfc441e19d2b13535bfd26496827225339/abstract-concepts/single-spoke-cover-and-rainbow-contact-alternation.md) obtains a linear estimate including donors with at most two recipient contacts. Here the same 29/4 constant works for the inclusive count. Move all m₀ zero-contact donor pairs for free before the central cost; their contacts are empty, so this gain 2m₀ can be included in any of the following repairs. Set h'=g+3−2m₀≥0. Encode a one-contact donor as a loop at its recipient. An unpaid loop can move both endpoints, since its one panel is an endpoint matching. For a maximum matching allowing loops (a loop uses just its single vertex), ν≤h', and its vertex set T covers all edges and loops. We still have |T|≤2ν and |E(L[T])|≥ν. Every active vertex outside T has a crossing edge to T; it cannot have a loop by maximality. Therefore the cover-payment gain is at least 2|E(L[T])|+2(v−|T|)−3|T|≥2v−8ν, just as before. Paying all active recipients moves every loop and nonloop. Thus m₁+m₂≤(29/4)h', and in particular **4(m₀+m₁+m₂)≤29(g+3)**. The degree-three obstruction remains.
