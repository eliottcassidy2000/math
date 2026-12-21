# A scarce four-space character cuts the row-155 uniform limit to 60 blocks

**FINITE-EXACT upper bound.** A repetition-free uniform balanced bank on the row-155 language has distance at most **2400**, not just 3000. Thus there can be at most **60** disjoint uniform 76-column blocks, regardless of seeds, trades, or relabelings. The bound need not be attained. It does not apply to nonuniform distances: in that model taking all 6004 normalized balanced cuts gives minimum distance 3030.

The [published word coordinates](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) have a four-dimensional difference space, e.g. with basis (16432, 16464, 16480, 16496). All 16 combinations lie in the difference set. Restrict each normalized cut to that space and encode its character by the four evaluations in this basis. Among all 6004 available balanced cuts, types 3 and 14 occur only 300 times each.

In a uniform distance-D bank, every nonzero vector in the four-space has cut weight D. If N is the bank's length, the Walsh transform of its restricted multiplicities is N at zero and N−2D everywhere else. Inversion gives multiplicity **D/8** at each nonzero restricted type, including 3 and 14. No repetition gives D/8≤300. This uses the same four-space that detects period divisibility, but here the relevant obstruction is the scarcity of a *nonzero* character among all physical cuts. No padding is needed.

The following exact replay verifies the input and inventories (type 0 also gives D≤2560 via its different Walsh coefficient). The [nine-copy certificate](https://github.com/eliottcassidy2000/math/blob/ccfa574db06cd059882285f3e034706d8bb2ab32/research/lagrange-gilbreath-row155-nine-disjoint-uniform-blocks.md) remains a lower bound. Nothing here certifies unbounded prime renewal.

```js
const W=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const B=[16432,16464,16480,16496];
const span=B.reduce((S,b)=>S.concat(S.map(x=>x^b)),[0]);
const diffs=new Set(W.flatMap(x=>W.map(y=>x^y)));
if(new Set(span).size!==16||span.some(x=>!diffs.has(x)))throw Error("not a four-space");
const bit=x=>{let n=0;for(;x;x&=x-1)n^=1;return n};
const H=Array(16).fill(0);
for(let m=0;m<32768;m++){
 if(W.reduce((s,x)=>s+bit(m&x),0)!==10)continue;
 H[B.reduce((s,x,j)=>s|(bit(x&m)<<j),0)]++;
}
if(H.join()!=="64,452,424,300,339,452,424,452,452,424,452,339,452,339,300,339")
 throw Error("inventory");
```
