# All nine prime tapes occur, but five of these roots cannot anchor a complete additive board

Use the particular [nine verified roots in phase 271](https://github.com/eliottcassidy2000/math/blob/4f52cf997e891d3d6e7ded6097557e40fb7eab72/research/gilbreath-original-nine-crown-all-actual-fixed-phase-complete.md), one root per tape. An integer additive placement has the form r_i+c_j on the 3×3 board. A generating set of five pinned roots means their edges connect all six row and column vertices; equivalently they form a spanning tree of K3,3. This is the same bipartite graph whose forests disappear in the [local prime-safety expansion](https://github.com/eliottcassidy2000/math/blob/82f913c37902b653b2535ff2fa6f74be5311ea89/research/shannon-prime-safe-additive-chart-shortest-cycle-correlation.md), but here the tree serves as an integer coordinate system.

There are 81 possible generating pin sets. None completes to a positive additive board with the required prime sites. Of the 81 forced integer completions, only 21 have all roots positive. Of those, 20 have a required site divisible by 13, and the unique remaining board has two required sites divisible by 17, both at offset +66. Every spanning-tree completion agrees with the indicated witness roots at exactly its five pins; no extra given root agrees.

The exception at 13 pins the masks of indices {0,5,6,7,8} (row-major, zero-based). Its two divisibility failures at 17 are in cells 1 and 2. The integer completions stay within the original wheel phase, since the pinned roots all share it and each tree path alternates sums and differences. This sharp small-prime obstruction applies only to the listed root choices and connected pins; it neither excludes other occurrences nor settings with free integer parameters.

## Exact replay

```js
const X=[127405557782851n,308138266721941n,3116248935301n,
 48770735955751n,224845326361n,342251757811n,1192487514181n,
 5091332003248531n,2420506051n];
const W=['3263453436','3263615436','3263633436','3245453436','3245615436',
 '3245633436','3623453436','3623615436','3623633436'].map(w=>{
 let x=0n;return [x,...[...w].map(d=>x+=2n*BigInt(d))];});
let n=0,pos=0,hit13=0,hit17=0;
for(let b=0;b<512;b++){
 const I=X.map((_,i)=>i).filter(i=>b>>i&1);
 if(I.length!==5)continue;
 const v=[0n,null,null,null,null,null];
 for(let repeat=0;repeat<6;repeat++)for(let i of I){
  let a=i/3|0,c=3+i%3;
  if(v[a]!==null&&v[c]===null)v[c]=X[i]-v[a];
  if(v[c]!==null&&v[a]===null)v[a]=X[i]-v[c];
 }
 if(v.includes(null))continue;
 n++;const Y=X.map((_,i)=>v[i/3|0]+v[3+i%3]);
 if(Y.filter((x,i)=>x===X[i]).length!==5)throw Error('extra pin');
 if(Y.some(x=>x<=0n))continue;
 pos++;
 const H=(p)=>Y.flatMap((y,i)=>W[i].filter(z=>y+z>p&&(y+z)%p===0n)
                              .map(z=>[i,Number(z)]));
 if(H(13n).length){hit13++;continue;}
 if(b!==481||JSON.stringify(H(17n))!=='[[1,66],[2,66]]')throw Error('obstruction');
 hit17++;
}
if([n,pos,hit13,hit17].join()!=='81,21,20,1')throw Error('counts');
```

Thus separate occurrence of all nine tapes does not even supply this particular five-pin path to simultaneous integer additivity. The finite obstruction suggests keeping at least one additive degree of freedom when selecting which known roots to reuse.
