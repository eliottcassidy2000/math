# One wrong contiguous parity answer costs exactly 18 total span

Use the [12-input rise-clock witness](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) with low-toggle alternatives of weight at most three. Fixed distinct contiguous XOR probes must separate the actual word from every one of the 299 alternatives at distance ≥3 to handle one silently wrong answer (or two announced erasures). The least total span, over any number of probes, is **18**. It is attained by exactly **eleven** banks: four of size nine, six of size ten, and one of size eleven. With exactly eight probes, the least span is **19**, attained by a unique bank. These statements optimize span; they do not settle the least feasible number of probes at unbounded span.

One nine-probe bank at span 18 is
```
[4,4] [9,9] [12,12]
[1,2] [3,4] [11,12]
[1,3] [2,4] [10,12]
```
The unique size-eight optimum uses [4,4], [12,12], [1,2], [3,4], [11,12], [1,3], [1,4], [9,12]. The one-erasure comparison is [span 11](https://github.com/eliottcassidy2000/math/blob/4d54a9c85c088ab2287437507726a333f67a1bd0/research/gilbreath-pascal-rise-clock-one-erasure-span-frontier.md).

**Exact finite proof.** Each interval has a 299-bit mask of the bad words it excludes. Accumulate coverage once, twice, and three times, in that order using the old coverage masks for each addition. Search span to cap 18 at all feasible cardinalities, or cap 19 at size eight. Fewer than six probes can never work: removing two would leave fewer than four equations, allowing a weight-at-most-three solution by choosing a column basis. More than 18 probes necessarily cost more than 18. The listed witnesses show the caps attain their optima. Reuse arrays E and all from the linked one-erasure replay; its E is sorted by length and uses fields b (exclusion mask) and w (length).
```js
function triple(k,cap){
 let best=cap,count=0;
 function f(i,A,B,C,d,w){
  if(!d){if(C===all){if(w<best){best=w;count=0;}count++;}return;}
  if(i>E.length-d||w+d*E[i].w>best)return;
  for(let j=i;j<=E.length-d&&w+d*E[j].w<=best;j++){
   const e=E[j].b,a=A|e,b=B|(A&e),c=C|(B&e);
   if(d===3&&a!==all||d===2&&b!==all||d===1&&c!==all)continue;
   f(j+1,a,b,c,d-1,w+E[j].w);
  }
 }
 f(0,0n,0n,0n,k,0);return [best,count];
}
for(let k=6;k<=18;k++){
 const [z,n]=triple(k,18),want={9:4,10:6,11:1}[k]??0;
 if(z!==18||n!==want)throw Error([k,z,n]);
}
if(String(triple(8,19))!=="19,1")throw Error("size eight");
```
The report format is parity of an interval of the binary starting row, not a raw prime-gap instrument. This is a finite witness compiler.
