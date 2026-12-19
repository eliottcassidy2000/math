# The all-A eight-hole conflict below 10^18

The [earlier all-A certificate](https://github.com/eliottcassidy2000/math/blob/17a610e8185d10f3bfae85c3c42db36b6f680f2e/research/hadamard-gilbreath-eight-hole-conflict-and-dominance.md) kept five named tapes together modulo every prime except 103. Here the same holes and 103 digits survive with spread **911645100599543310**. The labeled starts are `0, 911645100599543310, 124453199258898510, 486815263119805620, 8519007378761880`; the block labels follow the old order, not numerical order.

Only the primes through 37 are pinned to common alignment. Use 41 and 43 differently: sample one mark-safe five-shift vector at each, including the eight chosen holes, then combine those two vectors coordinatewise with CRT. Check every remaining prime on the resulting physical tuple, rather than requiring those primes to use a specified residue. In units of (103\cdot37\#), the added quotients above the least 103 representatives are `0,1192,162,636,11`. This is a certified upper bound on spread, not a minimum. Unlike the smaller mixed-tape example, all five blocks here are identical before shifting.

```js
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;
});
const S=["0","911645100599543310","124453199258898510","486815263119805620","8519007378761880"].map(BigInt);
if(S.some((s,i)=>S.slice(0,i).some(t=>s-t<=292n&&t-s<=292n)))throw Error('overlap');
const marks=S.flatMap(s=>A.map(x=>s+BigInt(x)));
const H=[[2,150],[2,162],[5,190],[2,190],[3,58],[3,82],[1,190],[5,150]].map(([i,h])=>S[i-1]+BigInt(h));
const bad=T=>P.filter(p=>new Set(T.map(x=>x%BigInt(p))).size===p);
if(bad([...marks,...H]).join()!=='103'||
 H.some((_,i)=>bad([...marks,...H.filter((_,j)=>i!==j)]).length))
 throw Error('eight-hole certificate');

```

Exactly the full eight-site subset fails and only at 103. This is a CRT admissibility result, not a prime occurrence.
