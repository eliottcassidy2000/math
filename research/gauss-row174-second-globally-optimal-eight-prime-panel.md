# Swapping 13 for 17 gives a second globally optimal final-prefix panel

The pair **(17,7)** in [Euler's four-candidate reduction](./euler-row174-eight-prime-ceiling-four-possible-panels.md) works on the entire final 8,388,608-half-gap prefix. Using {3,5,7,11,17,61,809,5897} and only the supplied two-value bands, the exact linked-history replay found **zero nonbinary row-174 cells**. It forced the endpoint 148,948,157 without having been given it. The [same disjoint witness lower bound](./shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md) establishes global sharpness in both eight tests and ceiling 5897. The online extension below additionally matches the [complete online result for (13,7)](./erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md).

I checked the initial 1,024 half-gaps independently with the same panel and the online compiler. The initial replay reaches depth 34, and its endpoint is forced to 8171. For the full replay the latest already-arrived singleton is at rank 1024 and the correlated start collar at 848. The compiler checks all row-174 cells, retaining every block option that can finish. There are 5,943,742 closed blocks, 1,459,439,616 difference requests, 133,089,228 nontrivial memo pairs, and a maximum of 144 options within a block. The original 13-panel has fewer nontrivial memo pairs on this implementation; a second valid bank does not imply equal computational cost.

## Replay

Use [Shannon's published `onlineTail` and `fixedTail` source](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md), changing only the panel at the invocation. The proof applies to coarse bands generated from the exact sieve, not to exact gaps provided to the verifier. Both bootstrap and final results were run.
```js
const Q=[3,5,7,11,17,61,809,5897];
const a=onlineTail(Q,1024,1,0);
if(a.final!==34||a.positions.join()!=="8171"||a.steps!==31163)throw Error("base");
const b=fixedTail(Q,8388608,1024,174);
if(b.badCells.length||b.witnesses||b.positions.join()!=="148948157"||
   b.steps!==1459439616||b.pairs!==133089228||b.closures!==5943742)
 throw Error(JSON.stringify(b));
```

The [dual-seam online replay](./gauss-row174-four-optimal-panels-two-seams-zero-delay.md) clears two important regions for this bank and both 2003 banks. It is not a claim about the two 2003 variants.

## Complete zero-delay extension for 17/7

The same eight-test panel also passes **every intermediate append** through all 8,388,608 half-gaps. I ran the online compiler from the already-arrived rank-1024 singleton, with cutoff 174 and exact preceding 175-gap collar, after separately certifying the early prefix to depth 34. No provisional increase occurred. The online compiler keeps even histories that will later fail and uses no endpoint or lookahead. Every row-174 right edge is binary at arrival; earlier cells persist as prefixes grow. Peak open diagonal count 223, 2,321,624,406 difference requests, 126,011,782 nontrivial memo pairs, and 5,943,742 cutoff closures. The final position is forced to 148,948,157.

```js
const r=onlineTail([3,5,7,11,17,61,809,5897],8388608,1024,174);
if(r.provisional!==174||r.final!==174||r.positions.join()!=="148948157"||
   r.steps!==2321624406||r.peak!==223||r.closures!==5943742)
 throw Error(JSON.stringify(r));
```

This proof uses only the coarse fixture and eight prime tests. It gives a second full optimal zero-delay bank, not an analytic argument for unbounded tapes.
