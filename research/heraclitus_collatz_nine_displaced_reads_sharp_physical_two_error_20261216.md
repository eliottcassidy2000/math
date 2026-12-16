# Nine displaced products give sharp two-error repair in the unchanged square

Keep the [fourteen T=1373 minus reads](https://github.com/eliottcassidy2000/math/blob/bd555e9a396179bd98dc65de32197da9aa2bdcb4/research/collatz-moving-ratio-square-divisor-targets.md) and the square of side 17917453517. **Nine** fresh physical products suffice to distinguish all twenty named tables after two adversarial bit errors. Nine is optimal among fixed banks of additional distinct products in this square. This closes the displaced gap between [Euclid's lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/a09fd29d15ba249437ddf1cb0f8580ee65ab2ac4/abstract-concepts/collatz-reserve-triangle-exact-product-floor-and-nine-read-repair-bound.md) and [Weil's ten centered reads on the full square](https://github.com/eliottcassidy2000/math/blob/1fa43cdd748d2f5a295408cc233eef000e8a9161/research/weil-collatz-two-lie-nine-centered-physical-reads.md). No reserve triangle is pinned, nor is this a bound for adaptive reads or Collatz descent.

Each named twin pair already has distance three, and the first nine twins together need 18 new distinctions. On all positive integer products through the square limit, all twin masks distinguish at most two of those nine. The key is **not** that a displaced read can distinguish only two twins overall. Two of the queries below each distinguish three: their extra distinction is the tenth twin, at the 4032 and 7488 boundary strips. These two reads supply precisely the two otherwise missing distinctions. The nine base-twin edges form two cycles (one triangle and one hexagon) on the first nine twin labels, so every one of those labels is touched twice. The cross-pair constraints are independently checked, giving minimum distance exactly five on all 190 pairs.

The twin with coefficient 129 gets two fresh shared reads from the 3612 and 7611 boundary strips, both within the original phase cap of 7708. All nine pairs below are literal; the products were found by first matching quotient words and then finding factors, but the replay does not trust the factor search.

## Exact replay

Append to the JS replay in the linked fourteen-read construction (which defines `P,M,U`). Twin pair i is tables i and i+10, indexed from zero. Interval traversal tests the entire square via jumps to the next multiple of a named modulus. With N=vU, the largest added ceiling label `ceil(4P/N)` is 7611.

```js
{
 const pairs=[["16533308046","17394824655"],["10424440310","13092816634"],["12705512990","16493990936"],["11572287599","15960631465"],["11309159497","16986867672"],["16516891523","17258834099"],["13758627063","15665436797"],["15828294610","17875977587"],["9791031852","15560736583"]];
 const add=pairs.map(([a,b])=>{a=BigInt(a);b=BigInt(b);
   if(a<1n||b<1n||a>U||b>U)throw Error("square");
   return a*b;
 });
 if(new Set([...P,...add]).size!==23)throw Error("reuse");
 if(add.some(p=>4n*p>7611n*v*U))throw Error("phase label");
 const twin=(p,i)=>Number((p/M[i]^p/M[i+10])&1n);
 for(let i=0;i<10;i++){
   if(P.reduce((d,p)=>d+twin(p,i),0)!==3)throw Error("original twins");
   if(add.reduce((d,p)=>d+twin(p,i),0)!==2)throw Error("repair twins");
 }
 let D=Infinity;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
   D=Math.min(D,[...P,...add].reduce((d,p)=>d+Number((p/M[i]^p/M[j])&1n),0));
 if(D!==5)throw Error("full table distance");
 let intervals=0;
 for(let p=1n;p<=U*U;){
   if(Array.from({length:9},(_,i)=>twin(p,i)).reduce((a,b)=>a+b,0)>2)throw Error("budget");
   p=M.reduce((next,d)=>{const t=(p/d+1n)*d;return t<next?t:next;},U*U+1n);
   intervals++;
 }
 if(intervals!==1671)throw Error("whole square");
}
```
