# Twenty-six lanes suffice for four erased traces

The unrestricted four-erasure interval is now **23–26**, improving the [30-lane cut bank](https://github.com/eliottcassidy2000/math/blob/ac7df89f8244bcb135605c25777d88b551041f40/research/euler-elliptic-nine-cm-four-erasure-25-30.md). The lower bound is [the unrestricted 23](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md); [Euler excludes its six-sevens profile](https://github.com/eliottcassidy2000/math/blob/2481862df4c20bb3a4f5ae0b456424c640fbedea/research/euler-elliptic-four-erasures-23-six-seven-rows-excluded.md). This concerns determination from cofinite exact traces, not a finite rank test.

A binary code of minimum weight nine with a basis of nine weight-nine words has the named outside-distance property for four erasures. Indeed for a named row r, every other nonzero coset modulo r has a representative with at most four ones inside r (toggle r if necessary). If its outside weight is at most four, the representative has weight at most eight, a contradiction.

Use the [Piret code described in Grassl's tables](https://www.codetables.de/BKLC/BKLC.php?k=9&n=26&q=2): cycle the three nine-bit blocks of the row with supports {0}, {0,4,7}, {0,1,2,5,7,8} by the same shift, adjoin the all-ones middle block, then shorten at bit 26. It gives a length-26 dimension-nine code. The following nine hexadecimal masks lie in that code and form a weight-nine basis:

    3fe00   3a09803   1b420d   32861a   48ca23
    2344027 919446    123288c  1d04d01

The distinct nonzero lane labels, with the first CM character as low bit, are

    310 122 228 140 8 48 64 128 256 29 329 403 67
    129 309 91 197 141 32 20 364 170 272 322 386 34

Density is 26/512. This proof does not require knowing the code table's optimality; enumerate the 512 words of the displayed basis to check the minimum. The same replay checks an additional obstruction: **none of the 26 one-lane punctures supports a 25-lane bank, even after choosing a different basis**. Each puncture retains 12 through 16 eligible words, all of weight eight, spanning exactly eight dimensions. In the original selector coordinates the unique nonzero annihilator of those eligible words is the deleted column XOR 511, as happened in [Euler's distinct Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md). This does not rule out unrelated 25-lane banks.

```js
const B="3fe00 3a09803 1b420d 32861a 48ca23 2344027 919446 123288c 1d04d01"
  .split(" ").map(s=>parseInt(s,16));
const w=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const C=[0];for(const r of B)C.push(...C.map(c=>c^r));
if(B.some(r=>w(r)!==9)||new Set(C).size!==512||C.slice(1).some(c=>w(c)<9))throw Error("basis");
const L=Array.from({length:26},(_,j)=>B.reduce((a,r,i)=>a|(((r>>j)&1)<<i),0));
if(L.includes(0)||new Set(L).size!==26)throw Error("lanes");
for(let j=0;j<26;j++){
 const D=C.map(c=>c&~(1<<j)), S=[];
 if (new Set(D).size!==512) throw Error("puncture dimension");
 for(let i=1;i<512;i++)if(D.every(c=>!c||c===D[i]||w(c&~D[i])>=5))S.push(i);
 const T=Array.from({length:512},(_,i)=>i)
    .filter(t=>S.every(s=>w(t&s)%2===0));
 if(S.some(s=>w(D[s])!==8)||T.length!==2||T[1]!==(L[j]^511))throw Error(j);
}
```

The ingredient transferred from the [three-erasure Golay witness](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md) is the ability to toggle a named support without changing its outside word. The [exact three-erasure lower replay](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-exact-twenty-lanes.md) illustrates why puncture exclusions alone do not prove sharpness.
