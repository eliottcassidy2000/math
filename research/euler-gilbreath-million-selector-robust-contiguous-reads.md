# A local two-test-prime selector can tolerate a wrong raw sum

The [same four-path block on both optimal five-test wheels](https://github.com/eliottcassidy2000/math/blob/b924d7e5f05c801bb6ecac3afaa1e60eb1c68950/research/gilbreath-million-wheel-shared-one-gap-gate-global-tv.md) selects one of three late outcomes: binary by 140, first binary at 143, or first binary at 146. Ask fixed questions that read an exact contiguous sum of the four local raw half-gaps at indices 733585–733588. No identical interval is read twice. With zero errors the minimum is 2; **one arbitrary wrong read costs exactly 5**, and one erased read costs exactly 3. The same banks work on both wheels because their local path table and its outcome map agree.

Use zero-based offsets 0,1,2,3 within the block. Its words and outcomes are (7,75,3,6) and (7,75,5,4) both early; (7,77,3,4) late at 146; and (9,75,3,4) late at 143. A bank with cross-outcome distance d separates any words from different outcomes in at least d answers. Distance 2 detects one wrong answer or tolerates one erasure. Distance 3 corrects one wrong answer, because their radius-one answer balls cannot intersect. Differences between the two early words need not be protected. These are local read budgets conditional on the wheel, not a new wheel-panel optimum.

| Minimum cross-outcome distance | Fewest distinct contiguous sums | Optimal banks |
|---:|---:|---:|
| 1 | 2 | 10 |
| 2 | 3 | 4 |
| 3 | 5 | 3 |
| 4 | 7 | 1 |

One five-read correcting bank uses [0,0], [0,1], [1,1], [1,2], [2,3]. Reading *only* the four individual gaps cannot correct a wrong result: every pair of distinct allowed words differs at exactly two coordinates. Overlapping sums add the distinguishing information without rereading the same interval. The whole four-gap sum is always 91 and is useless. Also no single unweighted subset sum, even allowing noncontiguous offsets, distinguishes the three outcomes.

## Exhaustive replay (512 banks per distance)

```js
const W=[[7,75,3,6],[7,75,5,4],[7,77,3,4],[9,75,3,4]],T=[0,0,2,1],B=[];
for(let i=0;i<4;i++)for(let j=i;j<4;j++)if(j-i<3)
 B.push([i,j,W.map(w=>w.slice(i,j+1).reduce((s,x)=>s+x,0))]);
const separate=(A,d)=>T.every((v,i)=>T.every((w,j)=>v===w||A.filter(r=>r[i]!==r[j]).length>=d));
const out=[];
for(let d=1;d<=4;d++){
 let best=Infinity,count=0;
 for(let m=0;m<1<<B.length;m++){
  const A=B.filter((_,i)=>m>>i&1);if(A.length>best||!separate(A.map(r=>r[2]),d))continue;
  if(A.length<best){best=A.length;count=0;}count++;
 }out.push([best,count]);
}
if(String(out)!=="2,10,3,4,5,3,7,1")throw Error(out);
for(let m=1;m<16;m++)if(separate([W.map(w=>w.reduce((s,x,i)=>s+((m>>i&1)?x:0),0))],1))
 throw Error("subset sum");
console.log(out);
```

This preserves a local deadline observable despite a noisy measurement. It does not assert fault tolerance for the entire prime wheel or an infinite supply of seeds.
