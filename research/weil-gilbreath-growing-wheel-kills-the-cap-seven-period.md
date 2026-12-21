# One extra wheel prime kills the full cap-seven period

The [four-site span-18 construction](https://github.com/eliottcassidy2000/math/blob/cf318fcf71782695bb0dd5b78f099c0f3dc12212/research/weil-gilbreath-wheel1155-quartet-period-and-sharp-gap-cap.md) needs half-gap cap 7 to carry one period of span 1155 on the wheel for 3,5,7,11. It **cannot** carry even one period after adjoining 13, regardless of the fourth-row word, seams, gadget menu or choice of connectors. This also applies to the larger primitive menu, the full observation fibers, and the [missing-corner tensor](https://github.com/eliottcassidy2000/math/blob/55f78be9be6427bf42cee7535af412f87792f1ce/research/shannon-gilbreath-wheel1155-span39-missing-corner-tensor.md), since the obstruction occurs before reading any label.

Given the allowed half-positions s with 527+2s coprime to the wheel, join two positions if their positive difference is at most C. Across a gap > C no increasing path crosses. Within any component all consecutive allowed vertices give a path, so the longest possible half-span is exactly the largest distance from the right endpoint of one forbidden gap to the left endpoint of the next, cyclically. This is a full state-independent obstruction, not loss from optimizing in a particular marked skeleton. The residue map s↦527+2s is bijective on the odd wheel, so the test covers all phases.

| Last wheel prime | Cap 6 | Cap 7 | Cap 8 | Cap 9 | Cap 10 | Cap 11 |
|---|---:|---:|---:|---:|---:|---:|
| 13 | 653 | 1096 | 2183 | 9439 | 9439 | unbounded |
| 17 | 641 | 1095 | 1914 | 9439 | 9439 | 39469 |

With 13 and cap 7 there are 22 breaks per 15015; the two maximal components have ends (5310,6406) and (8082,9178). Any chain consisting only of primes greater than 13, with gaps at most 14, lies inside one component, hence has total span at most 2192 in the actual integers. The wheel bound is sharp only for wheel-admissible integers. Cap 8 restores *room for a crossing of that width*, not the old fiber or actual primality. At cap 11 the prime-13 wheel allows arbitrary widths; adding 17 closes even that carrier. Removing vertices accounts for the change in connectivity, without changing the algebraic seam rule.

```js
const rows=[
 [13,6,80,653],[13,7,22,1096],[13,8,10,2183],[13,9,2,9439],
 [13,10,2,9439],[13,11,0,Infinity],
 [17,6,2338,641],[17,7,932,1095],[17,8,500,1914],
 [17,9,124,9439],[17,10,100,9439],[17,11,22,39469],[17,12,2,217127]
];
function wheel(p,C){
 const P=p===13?[3,5,7,11,13]:[3,5,7,11,13,17], W=P.reduce((a,b)=>a*b,1);
 const V=Array.from({length:W},(_,i)=>i).filter(s=>P.every(q=>(527+2*s)%q));
 const B=V.flatMap((s,i)=>{const t=V[i+1]??V[0]+W;return t-s>C?[[s,t]]:[]});
 const spans=B.map(([s,t],i)=>[t,B[i+1]?.[0]??B[0][0]+W]);
 const best=B.length?Math.max(...spans.map(([s,t])=>t-s)):Infinity;
 return [B.length,best,spans.filter(([s,t])=>t-s===best)];
}
for(const [p,C,k,m] of rows){
 const [n,b]=wheel(p,C);if(n!==k||b!==m)throw Error("wheel");
}
if(JSON.stringify(wheel(13,7)[2])!=="[[5310,6406],[8082,9178]]")throw Error("endpoints");
```
