# Three four-cubes and an eleven-bank island in Gilbreath readout reconfiguration

The [59 optimal banks](https://github.com/eliottcassidy2000/math/blob/0322201a6ae52af1069fd537860eca3373b99a77/research/heraclitus-gilbreath-all-optimal-fifteen-third-row-banks.md) of size 15 are not connected by single exchanges. As in the [positive-shell rotation problem](./littlewood-pollock-two-rotations-beat-prime-height-fence.md), it matters whether a path stays in the legal set at every intermediate move. Here legality means identifying the two forward inverse tapes using the 7-wheel, no span, and the specified third-row entries.

Join optimal banks if one read is replaced. The graph has **111 edges** and components of sizes **11, 16, 16, 16**. Each 16-bank component is a literal 4-cube: keep an 11-position core, then choose one from each of four named disjoint pairs. The three cubes all share the exchanges (1↔2),(7↔9),(15↔19), but their fourth exchanges are respectively (27↔28), (38↔39), and (38↔41). The 11-bank component has 15 edges and diameter 5; its degree counts are five of degree 2, five of degree 3, and one of degree 5.

Numbering the 11-bank island first and the three cubes in that stated order, the exact closest distance in number of replacements between endpoints is
```
0 2 3 2
2 0 4 2
3 4 0 4
2 2 4 0
```
This is not an in-graph distance between components. In an add/delete model where each operation adds or removes one read and every intermediate bank must still work, at least **17** slots are needed to connect all optima. A 16-slot cap forces consecutive visits to 15-position banks to be identical or single exchanges. **18** slots suffice by joining successive endpoints through their union, using distance-2 links among the first, second, and fourth components and a distance-3 link from the third to the first. Whether all four can be joined with 17 slots via nonminimal banks is left open.

## Replay of component and distance claims

The input is the complete list from the linked census, also reproduced by an independent witness-separation walk that started from the [38-support exact certificate](./littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md). This replay is the graph check; the complete-list certificate is in the linked census. All positions are zero-based.
```js
const B=[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,34,41,42],[1,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,9,10,12,14,15,18,23,27,30,31,36,41,42],[2,3,9,10,12,14,18,19,23,27,30,31,36,38,42],[2,3,7,10,12,14,15,18,23,27,30,31,36,38,42],[2,3,7,10,12,14,18,19,23,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,27,30,31,36,38,42],[1,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,7,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,27,30,31,36,38,42],[1,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,15,18,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,27,30,31,36,38,42],[2,3,7,10,12,18,19,22,24,28,30,31,36,38,42],[2,3,9,10,12,18,19,22,24,28,30,31,36,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,38,42],[1,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,7,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,38,42],[1,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,15,18,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,38,42],[2,3,7,10,12,14,18,19,23,25,28,36,37,39,42],[2,3,9,10,12,14,18,19,23,25,28,36,37,39,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,38,42],[1,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,7,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,38,42],[1,3,9,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,15,18,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,38,42],[2,3,7,10,12,18,19,22,23,26,30,31,36,41,42],[2,3,9,10,12,18,19,22,23,26,30,31,36,41,42]];
const dist=(a,b)=>a.filter(i=>!b.includes(i)).length;
const N=B.map((a,i)=>B.flatMap((b,j)=>dist(a,b)===1?[j]:[]));
const C=[], seen=new Set();
for(let i=0;i<B.length;i++)if(!seen.has(i)){
  const Q=[i]; seen.add(i);
  for(const j of Q)for(const k of N[j])if(!seen.has(k)){Q.push(k);seen.add(k);}
  C.push(Q);
}
console.log(C.map(Q=>[Q.length,Q.reduce((s,i)=>s+N[i].length,0)/2]));
console.log(C.map(Q=>C.map(R=>Math.min(...Q.flatMap(i=>R.map(j=>dist(B[i],B[j])))))));
for(const Q of C.filter(a=>a.length===16)){
 const core=B[Q[0]].filter(x=>Q.every(i=>B[i].includes(x)));
 const remainders=Q.map(i=>B[i].filter(x=>!core.includes(x)));
 const universe=[...new Set(remainders.flat())];
 const pairs=remainders[0].map(x=>[x,universe.find(y=>remainders.every(R=>R.includes(x)!==R.includes(y)))]);
 if(core.length!==11||new Set(pairs.flat()).size!==8||new Set(remainders.map(R=>pairs.map(([x])=>+R.includes(x)).join(""))).size!==16)throw Error("not a cube");
 console.log(core,pairs);
}
```

## Sharp buffer: 17 slots suffice

The remaining 17-slot question has a positive answer. Take

- A = 1, 3, 9, 10, 12, 14, 15, 18, 23, 27, 30, 31, 36, 38, 42 in the 11-bank island;
- B = 1, 3, 9, 10, 12, 14, 15, 18, 23, 25, 28, 36, 37, 38, 42 in the third component (the cube using the 38↔39 exchange);
- X = 1, 3, 9, 10, 12, 14, 15, 18, 23, 25, 28, 30, 31, 36, 38, 42 as an intermediate 16-read bank.

From A use **+25, −27, +28, +37, −30, −31** to reach B. Every intermediate bank contains A, X, or B, and none uses more than 17 reads. The only new validity test is X. The same local wheel-seven inverse walk as the [fifteen-pin replay](./littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md), with its bank replaced by X, visits 11341 nodes and yields exactly two tapes. A memoized rival-existence check using just prefix length, last three half-gaps, prefix offset mod 105, occupied wheel residues, and one mismatch bit also rejects every rival (3,553 states). With the distance-two connections above, this reaches all four components. Hence **exactly two spare slots** are needed in the add/delete model. No reading noise or consecutive-prime realization is assumed.
