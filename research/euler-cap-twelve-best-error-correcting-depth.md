# Binary depth 109 is the most error-tolerant full-row read of the 32 cap-twelve shapes

The [32 admissible cap-twelve shapes](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md) remain distinguishable by their exact binary rows from depth 68 through 122, by the [shape-collapse census](https://github.com/eliottcassidy2000/math/blob/0c4a386fe6be3a4a578394f493baf84dbc3dc3de/research/gilbreath-cap-twelve-extremal-xor-shape-collapse.md). The most robust full-row read in this interval is **depth 109**, with minimum Hamming distance 11, attained by four pairs. Thus it distinguishes all 32 shapes in the presence of five arbitrary erroneous bits, and some six-bit corruptions cannot be uniquely decoded. No other binary depth recovers the shape with five arbitrary errors. This concerns observing the whole row, not choosing a short error-correcting probe bank.

At reset depth 68 the minimum distance is 4 (one guaranteed correction). At depth 96 it drops to 2 (no guaranteed correction). At depth 77 it is 10 (four). The depth-109 row has length 55, compared with 96 cells at depth 68. A later read can therefore be both shorter and more robust, before the first information-losing merger at depth 123. The nonlinear triangle enters the calculation only through the already-certified binary reset; the exact distances use its named Lucas submasks.

## Exact replay

Run the wheel code with the extended list through 163, as in the first link, keeping its final map A. Append:

~~~js
const shapes=[...A.values()], result=[];
if(shapes.length!==32)throw Error("unexpected shape census");
for(let d=68;d<=122;d++){
 const rows=shapes.map(w=>Array.from({length:164-d},(_,i)=>{
  let z=0;
  for(let j=d+1;;j=(j-1)&(d+1)){
    z^=(w[i+j]>>1)&1;
    if(j===0)break;
  }
  return z;
 }));
 let min=Infinity, pairs=0;
 for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++){
  const w=rows[i].filter((b,k)=>b!==rows[j][k]).length;
  if(w<min){min=w;pairs=0;}
  if(w===min)pairs++;
 }
 result.push([d,min,pairs]);
}
if(JSON.stringify(result.filter(([,m])=>m>=11))!=="[[109,11,4]]" ||
   result[0][1]!==4 || result[96-68][1]!==2 || result[77-68][1]!==10)
 throw Error(JSON.stringify(result));
~~~

A binary code with minimum distance $D$ corrects every adversarial error of weight at most $\lfloor(D-1)/2\rfloor$: Hamming balls of that radius are disjoint, and at the next radius some pair overlaps. The result is for the certified finite shape family, whose realizations by actual consecutive primes remain conditional; it is also not a statement about Rule 30.
