# From the fixed origin, joint quartic alias requests can add 12,912 checkpoints

The [joint quartic wheel](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md) has 81 legal maximal settings. The [arbitrary-start gap census](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md) asks how long the wheel can run after an arbitrary checkpoint. Here the origin is fixed: let j start at 1 in f(j)=j⁴+3j. Maximize the first stopping index over intercepts b, or compare multiple settings at the **same** intercept.

Each maximal setting requests a valid subset E of the new offsets and duplicates exactly the owners not requested. In increasing owner order the requests are (60,62,66,68,−30,−28,−24,−22), numbered by mask bits 0 through 7.

## Exact fixed-origin results

For E empty the worst first index is 1,152. For nonempty E it is **exactly the maximum of the singleton worst indices** in the following table:
```
request pair    60 / −30   62 / −28   66 / −24   68 / −22
worst first j     11985       6850      15012       9997
```
Over all 81 settings the histogram of these maxima is 1,2,6,18,54 at 1,152; 6,850; 9,997; 11,985; 15,012. Thus every setting and intercept stops by 15,012 from this particular origin, and it is sharp. For example intercept 4,633 requesting 66 first stops at 15,012. Compare indices to indices: allowing a different starting j can change the maximal gap between successive stops, which is the quantity treated in the cited arbitrary-start census.

**But optimizing the intercept and fixing it are different operations.** Pointwise at a common b, the joint first stop can be much later than all individual first stops. Compare a maximal E to the all-duplicated E empty setting and to each maximal one-request setting it contains. At b=14,437, requesting 60 on its own stops at 264 and 66 on its own at 582 (empty at 264). Requesting both first stops at **13,494**, a gap of **12,912** beyond the latest separate stop. This is the largest such positive difference among the 81 settings and all intercepts, and 276,461 tested (b,E) pairs have a positive difference. The maximal one-request settings duplicate all other owners; this comparison is not a claim that early valid stops can be glued.

## Exact finite method

On the full wheel W=15015, form R[t], the first positive j≤W with f(j)=t mod W (or no root). For each of the 224 covering shifts s and each b, look up R[s−b]. Compare this index only to settings supported by the *same* shift's combined mark mask. This proves exact minimality because every eligible shift is in the bank and the polynomial is W-periodic mod W. In contrast to testing existence, one cannot drop the factor 7: the root exists uniquely mod 7, and that CRT coordinate affects which full-wheel index is earliest. All products in the JavaScript replay are reduced after squaring to stay below the exact-integer limit.

```js
const result=(()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015,mod=(a,p)=>(a%p+p)%p;
let marks=[];for(let e=0;e<256;e++)if(((e>>4)&(e&15))===0)marks.push((255^e)|(e<<8));
const roots=new Int32Array(W).fill(-1);
for(let j=1;j<=W;j++){const t=(((j*j)%W)**2+3*j)%W;if(roots[t]<0)roots[t]=j;}
const good=[];
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let I=0;for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(s+D[i])%p===0))I|=1<<i;
  if(P.some(p=>(s+N[i])%p===0))I|=1<<(8+i);
 }
 good.push([s,marks.flatMap((e,k)=>(e&I)===e?[k]:[])]);
}
const idx=new Map(marks.map((v,i)=>[v>>8,i]));let excess=0,worst=null,fail=0;let max=0,ws=[],hist={},profiles=Array(marks.length).fill(0);
for(let b=0;b<W;b++){
 let best=new Int32Array(marks.length).fill(W+1);
 for(const [s,owners] of good){const j=roots[mod(s-b,W)];if(j>0)for(const k of owners)if(j<best[k])best[k]=j;}
 for(let k=0;k<best.length;k++){const t=best[k];let lower=best[idx.get(0)];for(let a=1;a<256;a*=2)if((marks[k]>>8)&a)lower=Math.max(lower,best[idx.get(a)]);if(t>lower)fail++;if(t-lower>excess){excess=t-lower;worst=[b,marks[k]>>8,lower,t];}if(t>W)throw Error("uncovered");profiles[k]=Math.max(profiles[k],t);
  if(t>max){max=t;ws=[];}if(t===max)ws.push([b,marks[k]>>8]);}
}
for(const [k,e] of marks.entries())hist[profiles[k]]=(hist[profiles[k]]||0)+1;
return {max,ws,hist,profiles,fail,excess,worst};
})();
let i=0;
for(let m=0;m<256;m++)if(((m>>4)&(m&15))===0){
 let q=1152;for(let a=0;a<8;a++)if(m>>a&1)q=Math.max(q,[11985,6850,15012,9997][a%4]);
 if(q!==result.profiles[i++])throw Error("profile law");
}
if(result.max!==15012||result.ws.length!==54||result.fail!==276461||
   result.worst.join()!=="14437,5,582,13494")throw Error("joint delay");
console.log(result.hist,result.worst);
```

This is a modular first-checkpoint calculation, not a claim about actual prime runs or the Gilbreath apex.
