# The genuine seed needs only 70 quartic reads at modulus seven

In the [true 4,080-half-gap seed](./littlewood-gilbreath-true-seed-minimum-residue-modulus.md) after 159,999,997, take the actual site residues modulo a fixed odd M. Permit each of the 510 disjoint eight-gap blocks to receive its own prefix of actual moments 0 through d. No pooled read, terminal ceiling, or information from about which sites are prime is included in this model.

At M=7 the **exact** optimum is **1,943 scalar moments**, versus 2,550 for quartic readings at every block. Only **70** blocks need the quartic; 290 stop at the cubic, 135 at the quadratic, 13 at the linear, and two at the sum. At M=13, the exact total is 1,349; only 63 need the cubic. The sampled prefix frontier is:
 
| M | Blocks needing maximum degree 0 / 1 / 2 / 3 / 4 | Total scalar moments |
|---:|---|---:|
| 7 | 2 / 13 / 135 / 290 / 70 | 1943 |
| 9 | 10 / 55 / 221 / 208 / 16 | 1695 |
| 11 | 23 / 100 / 259 / 125 / 3 | 1515 |
| 13 | 58 / 128 / 261 / 63 / 0 | 1349 |
| 17 | 156 / 183 / 160 / 11 / 0 | 1046 |
| 21 | 268 / 177 / 65 / 0 / 0 | 817 |
| 25 | 347 / 136 / 27 / 0 / 0 | 700 |
| 31 | 417 / 88 / 5 / 0 / 0 | 608 |
| 39 | 471 / 39 / 0 / 0 / 0 | 549 |
| 63 | 509 / 1 / 0 / 0 / 0 | 511 |
| 75 | 510 / 0 / 0 / 0 / 0 | 510 |

Minimality here means minimal **within prefixes at each block**, not over arbitrary weighted reads. For a block h, a competitor has differences M times the coefficients of (1−X)^(d+1)Q and all altered entries positive. The linked integer recursion enumerates exactly those Q. The first degree at which it finds no competitor is sufficient. It is also necessary because any surviving block competitor can be substituted at that block alone: degree zero is among the reads, so its terminal sum is unchanged and all subsequent sites are unchanged. A block with no reads at all is never determined by congruences alone; add M to one entry, which preserves all site residues. In the cases tested there is no competing tape at the selected depths; uniqueness of the genuine seed follows by the disjoint block partition.

## Reproduction

Run the sieve and `witness(h,d,M)` from the linked true-seed note on the same 4,080-gap interval. Then append:
```python
for M in (7,9,11,13,17,21,25,31,39,63,75):
    hist=[0]*7
    for j in range(0,4080,8):
        h=g[j:j+8]
        if max(h)<=M:
            hist[0]+=1
            continue
        # Existence of a competitor is decreasing as moments are added.
        a,b=1,6
        while a<b:
            d=(a+b)//2
            if witness(h,d,M) is None:
                b=d
            else:
                a=d+1
        assert witness(h,a,M) is None
        hist[a]+=1
    print(M,hist,sum((d+1)*n for d,n in enumerate(hist)))
```
The degree-zero shortcut is exact: if all entries are least positive representatives the sum forces each one, and otherwise one unit of residue carry can be relocated to another entry. For example M=63 needs just one linear moment in addition to the 510 block sums. This is a finite prefix budget for actual supplied data, not a claim that all those true data can be obtained without a sieve, nor a prime-adjacency or infinite Gilbreath result.
