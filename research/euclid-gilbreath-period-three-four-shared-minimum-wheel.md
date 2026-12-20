# One optimal 19-prime panel for 191 coarse periodic-core seams

[The period-three panel](https://github.com/eliottcassidy2000/math/blob/df8a475160dd3170f5763ca5601d0d3f2e62e0ca/research/gilbreath-three-phase-seams-optimal-coarse-prime-panel.md) uses seventeen primes. [The period-four panel](https://github.com/eliottcassidy2000/math/blob/268b2530a21bbd023bb4ff31bb2df6642837dfe8/research/gauss-gilbreath-period-four-five-test-optimal-common-wheel.md) uses five, including 47. Their combined optimum costs only **19**, with no 47 needed. These same panels also cover [the nine period-six and one period-eight windows](https://github.com/eliottcassidy2000/math/blob/82aff53275d99d956d5cc6ed37faaad9c1801a31/research/erdos-gilbreath-mixed-period-dyadic-extinction-and-coarse-seams.md), whose common test is {3,5}. So one panel certifies all **191** named unit-apex windows, given only the bands, parities, and endpoint primes. No periodicity is assumed for competing completions.

The least possible largest test prime is 2593. There are **12** exactly 19-prime panels with that optimal largest prime: start with the fixed 16-prime core

    {3,5,7,11,13,23,29,31,37,43,59,67,229,313,1567,2593},

and add one choice from each of

    {41,367,809}, {859,2153}, {1259,2137}.

## Lower certificates and replay

The period-three source gives 17 disjoint rejection lists. Add two disjoint period-four lists, {229,85439} and {1259,2137,3539,6007}; neither intersects the earlier 17 lists. A joint panel needs at least 19 primes. The period-three list {2593,2791} makes the smallest possible largest prime at least 2593. To replay the matching upper bound and exact minimax count:

1. Run the period-three source's JavaScript with final return `return {A,bank,dis}` to acquire its 409 lists and the 17 named witnesses. Extract `A.map(x=>x.o)` and `dis.map(x=>x.o)`.
2. Run `run()` from the period-four source and append its 174 `bad.map(x=>x[2])` lists. Append the two highlighted lists to the disjoint witness array `D`.
3. Run the following with `F` the union of the 583 rejection lists and `D` the 19 witnesses. Since any optimal-size panel must take exactly one test from each witness, just 24 candidate panels survive the maximum-prime ceiling. Exactly 12 hit every list. They all include 3 and 5, so the period-six/eight certificate needs nothing else.

```js
if(F.length!==583||D.length!==19||new Set(D.flat()).size!==D.flat().length)
 throw Error("bad packing");
let bank=[],ok=[];
function walk(j){
 if(j===D.length){
  if(F.every(A=>A.some(p=>bank.includes(p))))ok.push(bank.slice());return;
 }
 for(const p of D[j])if(p<=2593){bank.push(p);walk(j+1);bank.pop();}
}
walk(0);
if(ok.length!==12||ok.some(B=>![3,5].every(p=>B.includes(p))))throw Error("panel list");
```

This is finite arithmetic reuse across local certificates. It does not certify the long rooted row by a fixed small panel, or force the relevant periodic cores on future prime windows.
