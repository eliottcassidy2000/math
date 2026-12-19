# One- and two-cell erasures in the cap-ten third-row inverse fiber

Start from [Littlewood's exact inverse fiber](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md). It pins 43 third-row values and, over the 3,5,7 wheel, forces the two known cap-ten tapes on 46 gaps. We erased each individual read and each pair of reads, with and without an independent measurement of span 292. Cell addresses below are zero-based, in Littlewood's displayed orientation.

**One erasure.** Without the span, only addresses 3, 10 and 42 matter individually: the fiber sizes rise to 4, 3 and 6, respectively. The spans and exact multiplicities are
```
3: {"292":2,"304":2}
10: {"292":3}
42: {"288":2,"292":2,"306":2}
```
With span 292 measured, only address 10 matters: its erasure leaves three candidates. Thus measuring the total span buys recovery under every single erased read except one; it is not equivalent to another generic third-row cell.

**Two erasures.**

| Fiber size | Number of erased pairs before measuring span | Number once span 292 is known |
|---:|---:|---:|
| 2 | 774 | 853 |
| 3 | 39 | 41 |
| 4 | 46 | 9 |
| 6 | 39 | 0 |
| 9 | 1 | 0 |
| 10 | 2 | 0 |
| 12 | 2 | 0 |

The two largest unpinned failures are (3,42) and (41,42). With the span pinned the first collapses to the original two, while the second still has four. Erasing (1,2) is another exact interaction: neither read matters by itself, yet together they admit ten preimages (four at span 292). The four preimages need not follow from merely merging the outputs of the one-erasure tests.

## Exhaustive replay

Use the complete offsets, cap and wheel in Littlewood's code. The only change in its prefix recursion is to ignore the equality check for the addresses in a given erase set. In its `run` function add an argument `omits`; replace the one output-check line by
```js
if (g.length >= 3 && !omits.has(g.length-3) &&
    d(d(d([...g.slice(-3),a])))[0] !== W[g.length-3]) continue;
```
Set `primes=[3,5,7]`. Here is the outer replay:
```js
const sizes=(J,pin)=>run([3,5,7],pin,new Set(J)).found.length;
const freq=(v)=>Object.fromEntries([...new Set(v)].sort((a,b)=>a-b)
   .map(c=>[c,v.filter(t=>t===c).length]));
for(const pin of [false,true]){
 const single=W.map((_,i)=>[i,sizes([i],pin)]).filter(x=>x[1]!==2);
 const two=W.flatMap((_,i)=>W.slice(i+1).map((_,j)=>sizes([i,i+1+j],pin)));
 console.log({pin,single,counts:freq(two)});
}
```
Each append still creates just one new possible output, so no extra completion can be accepted by an untested read except the deliberately erased ones. The wheel checks are only admissibility, not primality. This measures the stability of a particular pinned inverse certificate, not whether the two original words occur on consecutive primes or whether the prime-2 wall stays at 1.


## Smallest wheel that attains the full-wheel recovery

[Weil's concurrent full-wheel replay](https://github.com/eliottcassidy2000/math/blob/20fb42015055a5a27c7997fc381d585fb213eea5/research/weil-gilbreath-cap-ten-frontier-one-two-erasure-census.md) identifies the three erasure pairs that remain ambiguous with span known and the full wheel. Here is the exact continuation from the 7-wheel to that same answer. For each complete span-292 tape in the 7-wheel replay, compute the least larger prime whose wheel is filled by its endpoints, if any. Only primes through 47 matter, since there are only 47 endpoints. Keeping a tape until its first rejection gives:

| Wheel stops at | Erasure pairs leaving 2 tapes | Leaving 3 | Leaving 4 |
|---:|---:|---:|---:|
| 7 | 853 | 41 | 9 |
| 11 | 896 | 0 | 7 |
| 13 | 898 | 1 | 4 |
| 17 | 899 | 1 | 3 |
| 19 | 900 | 1 | 2 |
| 47 | 900 | 1 | 2 |

Thus **19 is the least prime cutoff reproducing the entire full-wheel answer with the span trusted**. The missing comparison at cutoff 17 is exactly the erasure pair (15,19): its two extra tapes first fill their wheel at prime 19. Both singleton ambiguity and any two-cell ambiguity containing address 10 (but otherwise recovered) are resolved at prime 11. Erasing (1,2) requires 17, not 19. The physical endpoint sets and first rejection cutoffs are computed without assuming those endpoints can be prime.
