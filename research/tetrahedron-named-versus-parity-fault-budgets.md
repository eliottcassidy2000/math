# The tetrahedron separates named reports from XOR reports

The [named Ferrers tetrahedron](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ea077bc07934e0896216a55127d2cfb72cb933f2/sources/ferrers-fault-feedback-all-subsets-and-fano.md) identifies arbitrary subsets of the six edges of K4 in five readouts with one wrong report. Each readout is a named intersection, not one bit. Replacing it by a single XOR changes the exact budget:

| Read menu and fault promise | Result |
|---|---|
| Four star and four face XORs, no faults | Cannot identify all edge subsets |
| Those eight XORs plus the six edge singletons, one wrong bit | **10 fixed or adaptive reads**, exact |
| Same menu, two wrong bits | Impossible even with all reads or feedback |
| Add two adjacent-edge XORs with different nonzero kernel restrictions, two wrong bits | Possible; exact **15 fixed reads** |

The last row classifies the least number of new parity-read types needed for two-error *feasibility*. It does not assert the optimal adaptive two-error count. All measurements in this model have separate fault owners; exact physical Collatz realizability is not claimed.

## The invisible two-dimensional space

For an edge subset x, let s_i be star parity at vertex i, let f_i be parity of the opposite face, and let T be total edge parity. Then f_i=s_i+T over F₂. The star word has even parity. If T=1 the eight named star/face *bits* have weight four; if T=0 they are two copies of the same even star word, so their weights can be 0,4,8.

The zero case is precisely the binary cycle space with even edge count. The cycle space of K4 has dimension three, and a triangle has odd parity; hence the zero case has dimension two. Its three nonzero members are the three four-cycles, each omitting one opposite edge pair. An edge singleton gives a nonzero functional on this two-dimensional space, identical for the two opposite edges. The three opposite pairs give the three distinct nonzero functionals. With every singleton the three invisible words each have weight four, so two errors can still alias any invisible word with zero. An adaptive strategy cannot avoid this: take any full report word lying in both two-error balls and answer each requested coordinate from it.

A single added linear parity cannot rescue two-error feasibility, since it vanishes on some nonzero vector of the invisible space. An added adjacent-edge XOR restricts to the sum of two distinct nonzero functionals, the third nonzero functional. Two XORs with independent restrictions hit all three nonzero invisible words, so their weights rise to at least five. Every word outside that space already has weight at least five from the eight geometry reads plus the singletons (at least four geometry hits and at least one singleton hit).

## Sharp budgets and replay

For one wrong bit and six independent hidden bits, an adaptive tree of depth n needs 64(n+1) distinct transcripts. For each secret there is a no-error transcript and one for each position of the one wrong bit; different secrets cannot share any of these. If a tree stops early, pad it to depth n with unused physical reads and keep its original decision. Since 64·10>2⁹, nine reads cannot work. The ten-read witness uses four stars, one face, and five singletons.

The two-edge extension allows twelve possible adjacent-edge XORs, in three classes of four by the restriction above. Of the 66 unordered pairs, 48 meet the independence test. For every one of them the finite replay below finds a 15-read witness and rejects every 14-read bank; a smaller fixed bank could otherwise be padded to 14. The replay calculates all 63 nonzero difference words directly.

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const star=Array.from({length:4},(_,i)=>E.reduce((s,e,j)=>s|(e.includes(i)?1<<j:0),0));
const all=[...star,...star.map(x=>63^x),...E.map((_,j)=>1<<j)];
const X=Array.from({length:63},(_,i)=>i+1);
const word=(q,x)=>q.reduce((w,m,i)=>w|((pop(m&x)&1)<<i),0);
const distance=(q,b)=>Math.min(...X.map(x=>pop(word(q,x)&b)));
if(pop(7967)!==10||distance(all,7967)!==3)throw Error('one error');
const extras=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
  if(E[i].some(v=>E[j].includes(v)))extras.push((1<<i)|(1<<j));
let viable=0;
for(let i=0;i<extras.length;i++)for(let j=i+1;j<extras.length;j++){
 const q=[...all,extras[i],extras[j]],B=(1<<16)-1;
 if(distance(q,B)<5)continue;
 viable++;
 if(!q.some((_,a)=>distance(q,B^(1<<a))>=5))throw Error('15 upper');
 for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)
   if(distance(q,B^(1<<a)^(1<<b))>=5)throw Error('14 lower');
}
if(viable!==48)throw Error('extension count');
```

This is a concrete obstruction to transferring the five-read tetrahedron directly to raw parities: the named reports preserve edge identities that the XOR reports erase. The invisible four-cycles identify exactly which new parity checks are useful. The result is a finite observer comparison, not a Collatz descent proof.
