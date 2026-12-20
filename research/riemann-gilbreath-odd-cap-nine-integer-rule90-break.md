# Adding gap 18 breaks the cap-seven integer Rule 90 reduction

The [four-step theorem for gaps 2, 6, 10, 14](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) cannot extend as written to the next alphabet, with gap 18. There is an integer cell equal to 8 at depth 8 on nine actual consecutive gaps starting at 12,276,809. This is not merely an admissible wheel word. It rules out any universal reduction to {0,4} by depth 8 for the enlarged alphabet: that two-valued alphabet is closed under absolute differences.

There is another obstruction: the whole reduced parity tape, the total span, and the starting residue modulo 30 do not determine the integer output, even at depth 7:

| Depth | First start and gaps | Second start and gaps | Integer outputs |
|---|---|---|---|
| 5 | 23297: 14 10 6 6 6 18 | 106367: 6 18 6 14 6 10 | 8, 0 |
| 6 | 62581: 10 6 6 14 10 6 6 | 1268731: 10 6 6 6 18 6 6 | 0, 8 |
| 7 | 2696051: 2 10 6 18 6 14 10 14 | 4486151: 18 2 6 10 6 6 18 14 | 0, 8 |

Here reduced parity is the bit ((g−2)/4) mod 2, not the original odd half-gap parity (which is constant). On the first difference row, divide by 4 and reduce mod 2 to obtain the XOR stencil of that reduced parity tape. The entire projected triangle is therefore equal on each pair, as are the total spans 60, 58 and 80 and the marked start residues 17, 1 and 11 mod 30. Keeping a parity tape plus the span and this wheel phase still misses a carry at depth 7. The [wall-tomography result](https://github.com/eliottcassidy2000/math/blob/a70834dbf889ddddee72fee9e17a3d754d8da5da/research/cauchy-gilbreath-one-sided-wall-parity-tomography.md) can recover the binary edit, but not this missing integer information; the [cap-seven switch graph](https://github.com/eliottcassidy2000/math/blob/1c5c8d88ceb4f9e1db1776431661ca7260b39c0d/research/hardy-gilbreath-68-gap-word-switch-components.md) is a separate comparison between a named wheel phase and an integer tape.

## Standalone certificate

Trial division suffices to check every marked prime and every skipped integer; the discovery scan is not needed. Run this exact integer JavaScript:

```js
const P=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const read=(s,g)=>{
  if(!P(s)) throw Error("start");
  for(const d of g){for(let j=1;j<d;j++)if(P(s+j))throw Error("skipped prime");s+=d;if(!P(s))throw Error("mark");}
  let a=g.slice();while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];
};
const pairs=[
 [[23297,[14,10,6,6,6,18],8],[106367,[6,18,6,14,6,10],0]],
 [[62581,[10,6,6,14,10,6,6],0],[1268731,[10,6,6,6,18,6,6],8]],
 [[2696051,[2,10,6,18,6,14,10,14],0],[4486151,[18,2,6,10,6,6,18,14],8]]
];
const mark=(s,g)=>[s%30,g.reduce((a,b)=>a+b,0),g.map(x=>((x-2)/4)%2).join("")].join("/");
for(const [a,b] of pairs) {
 if(mark(...a)!==mark(...b))throw Error("different receipts");
 for(const [s,g,v] of [a,b])if(read(s,g)!==v)throw Error("output");
}
if(read(12276809,[2,10,6,6,18,6,6,18,2])!==8)throw Error("depth eight");
```

This does not tell us whether a wider alphabet collapses at some later uniform depth, and it does not address the boundary at prime 2.
