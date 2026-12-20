# All 128 doubly marked prime fibers require all sixteen lanes

The [800-million census](https://github.com/eliottcassidy2000/math/blob/47d8b8f1f2ee01381720deea24e39a3b07665e53/research/gauss-gilbreath-sixteen-lanes-double-phase-witnesses.md) leaves twelve singleton witnesses missing. Extending its exact segmented sieve to 1,500,000,000 closes all twelve. Every combination of starting odd-prime rank mod 16 and starting prime residue mod 16 now has the zero word and each singleton in the 16-lane, lag-32 panel. The final completion is **1,424,916,137**, in rank phase 3, prime residue 11, lane 10 (lanes zero-based).

Therefore, even if the observer is given both starting marks, every fiber has a zero transcript on which all sixteen bits must be read to certify zero against the permitted genuine prime panels. This is already a noiseless adaptive lower bound: if the zero transcript never reads lane j, the same transcript is consistent with the named singleton at j. It is a finite result, with no promise of additional endpoint data or Euler-tour conditions, and no conclusion about the integer Gilbreath wall.

The late completion ledger (phase, prime residue, lane, terminal prime), in increasing endpoint order, is

```
15  15  10  812425027
3  9  4  814200913
2  5  11  823545353
0  1  3  825603817
9  3  4  830607017
2  5  7  833617429
14  1  15  855626977
8  3  4  859488599
14  9  12  916115789
9  1  8  918062423
6  9  4  970414453
3  11  10  1424916137
```

## Replay

Take the linked segmented-sieve code, replace N by 1500000000, and replace its final assertion and output with:

```js
const last=Math.max(...tab.flat());
if(got!==2176 || full!==128 || missing.length!==0 ||
   first.join()!=="8,7,195455353" || last!==1424916137 ||
   tab[3*8+5][10]!==last) throw Error("extended replay");
console.log({first,got,full,last});
```

The sieve marks odd composites using every odd prime up to the square root of each segment end; the ring keeps exactly the latest 64 mod-16 labels, sufficient for a 48-prime panel. Each table cell records its first occurrence, so the largest cell endpoint is the first cutoff at which this specific all-fibers certificate is complete.
