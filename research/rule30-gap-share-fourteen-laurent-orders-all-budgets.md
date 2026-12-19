# Fourteen exact Laurent orders for all Rule 30 gap-share budgets

The [two-state basis change](https://github.com/eliottcassidy2000/math/blob/58a22c93494e78b8a7c887cfb0875ce44d37286d/research/rule30-gap-share-all-budget-onset-by-two-state-basis.md) settles the onset by keeping normalized Laurent degrees 36–39. Keeping degrees **26–39** in the same basis shows something beyond the leading term: the full retained vector is eventually *polynomial along each cost class modulo four*. Its sixth forward difference at stride four vanishes for every exact slack b≥11. Some terms at degree 26 really need degree five, so mere periodicity of the four-order band does not persist deeper.

Here normalized degree d means ordinary Laurent degree 3b+d in the exact-cost series. For even b≥12, its top three coefficients (d=39,38,37) are all 1. At d=36 the coefficient is −1 for b≡0 mod 4 and 7 for b≡2 mod 4. For odd b≥11 the leading normalized degree is 34 and its coefficient, with b measured from 11 or 13, is respectively
```
b=11+4j: −16−8j,
b=13+4j:  22+8j.
```
For example an order that grows faster is d=26 at b=11+4j: its Newton coefficients are (−140,433,390,−416,−528,−128) in the basis binomial(j,k). Thus these are all-budget signed corrections, not extra leading terms inferred from growth rates.

## Replay extension and induction

Use the linked proof's exact graph construction, two-state conjugacy and `band` implementation. Replace its final checks after constructing the transformed atoms B with the following. Pruning to the fourteen orders remains exact by the same continuation potential. For costs above the zero-cost initial state, the carried vector obeys a linear recurrence with the largest atom cost 17, and its coefficients do not depend on accumulated cost after normalization. The sixth stride-four difference obeys that recurrence for all b≥17. Seventeen consecutive zero vectors starting at b=11 therefore propagate forever (the first new one is b=28). All claims about scalar coefficients come from the terminal linear readout.

~~~js
const X=band(B,60,3,26);
const diff=(a,b)=>{
 const z=new Map(a);
 for(const [k,c] of b)z.set(k,(z.get(k)??0n)-c);
 for(const [k,c] of z)if(!c)z.delete(k);
 return z;
};
let L=X.L;
for(let j=0;j<6;j++)L=L.slice(4).map((a,b)=>diff(a,L[b]));
if(X.maxslack!==17||X.top!==39||L.slice(11,28).some(x=>x.size))
 throw Error("deep-band recurrence");
function newton(b,d){
 let v=Array.from({length:6},(_,j)=>BigInt(X.out[b+4*j].find(([e])=>e===d)?.[1]??"0"));
 const z=[];while(v.length){z.push(String(v[0]));v=v.slice(1).map((c,i)=>c-v[i]);}
 return z.join();
}
if(newton(11,34)!=="-16,-8,0,0,0,0"||newton(13,34)!=="22,8,0,0,0,0"||
   newton(11,26)!=="-140,433,390,-416,-528,-128")throw Error("coefficients");
for(let b=11;b<15;b++){
 if(b%2)for(let d=35;d<=39;d++){if(newton(b,d)!=="0,0,0,0,0,0")throw Error("odd top");}
 else {
  for(let d=37;d<=39;d++)if(newton(b,d)!=="1,0,0,0,0,0")throw Error("even leading");
  if(newton(b,36)!==(b%4===0?"-1":"7")+",0,0,0,0,0")throw Error("even fourth");
 }
}
~~~

This refines the graded count in the finite alternating-center strip. It does not resolve alternation of the actual singleton center.