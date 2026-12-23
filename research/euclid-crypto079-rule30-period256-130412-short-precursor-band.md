# Rule 30 period 256: 130,412-column physical lower bound; exact cap extends to ≥1500
Rotation 105/223, 000079 tree 1b8b1399ba3d05fc95f91a24cc48dd2f944f06b3. Source title supplies only an abstract cut-bound theme; calculation is ordinary moving-edge Rule 30.

The [preceding exact ≥1800 band](https://github.com/eliottcassidy2000/math/commit/0a0c89ce6aca010711012e667838f23fc448a952) has maximum39,528. Two new complete strips extend the exact cap to all period128-terminal precursors of length≥1500. A third much larger strip is only partially closed but gives a substantially longer unrestricted physical witness.

## Complete bands and incomplete frontier
Using exactly the same phase-quotiented 128-prefix enumeration and explicit 256-tail DFS as before:
```
precursor interval  starts   completed   capped    total nodes        max witnessed
[1750,1800)           4070        4070        0        24596330          14027
[1500,1750)           9022        9022        0        11517682           5818
[1000,1500)         110210      110206        4      9468850702         130412
```
The first two strips plus previous ≥1800 band give **exact maximum39528 over all precursors ≥1500**, with 26414 precursor orbits and 496303742 tail-tree nodes. No unfinished roots in that region. For the lower band we capped each individual root at one billion visited nodes (or depth200000, not reached). Exactly four roots remain:
```
canonical index (within [1000,1500))    precursor length    tail lower bound so far
23842                                       1004                      94240
45776                                       1176                     104048
31464                                       1149                     129262
43698                                       1264                     116427
```
At the four capped roots the numbers are realized depths, not upper bounds. The largest total horizon recorded is 1149+1+129262=**130412**. No claim of exact cap at1000 or below1500, and the strips below1000 are not examined here. The earlier band optimum at1826 is not globally optimal.

## Physical witness
[Bit-packed seed, little-endian hex](https://github.com/eliottcassidy2000/math/blob/f088291579ab4acdc5202190becf629c7c1eaafd/research/euclid-crypto079-rule30-period256-130412-witness.hex). Declared width130415 bits, bit0 is moving-edge address0. Decode each byte in little-endian order; the last byte has unused zero upper bits. Exact physical seed begins111. SHA256 of hex text with newline f621f530edb41defa06724b37948a3926556e663f03fb5c580e3370c0c57f366. SHA256 of decoded low-to-high 130415-character 0/1 word plus newline e8ee482717f5cc4a6d2569ce1af6a9da1a30599be4793872ffedfe0929178437.
Direct Python evolution (separate from cyclic integration) confirms first tick128 mismatch at depth1152, returns at tick256 and tick512, either extension bit forces tick256 failure and tick512 return:
```python
from hashlib import sha256
H=open("euclid-crypto079-rule30-period256-130412-witness.hex").read().strip()
n=130415;x=int.from_bytes(bytes.fromhex(H),"little");m=(1<<n)-1
assert x<=m
s=''.join(str(x>>i&1) for i in range(n))
assert sha256((s+'\n').encode()).hexdigest()=="e8ee482717f5cc4a6d2569ce1af6a9da1a30599be4793872ffedfe0929178437"
v=x
for t in range(1,513):
    v=(v^((v<<1)|(v<<2)))&m
    if t==128: assert ((v^x)&-(v^x)).bit_length()-1==1152
    if t in (256,512): assert v==x
for b in (0,1):
    y=x|(b<<n);mm=(1<<(n+1))-1;v=y
    for t in range(1,513):
        v=(v^((v<<1)|(v<<2)))&mm
        if t==256:assert v!=y
        if t==512:assert v==y
```
The rule is ordinary Rule30 in the moving right-edge frame; a finite word can be extended with zeros without changing the recorded prefix.

## Reproduction
Use [the exact C++ source in the prior band proof](https://github.com/eliottcassidy2000/math/commit/0a0c89ce6aca010711012e667838f23fc448a952), with arguments 1750 1800 1000000000, 1500 1750 1000000000, 1000 1500 1000000000. Capped root indices are listed above, so follow-ups can visit only those. A faster integrator may reject odd forcing parity using parity64 of the XOR of all four 64-bit chunks before performing the packed prefix sums; this gives the same exact result for 1500..1750 (11517682 nodes, horizon5818), independently verified. Do not count a capped tree as exhausted.

## Archive links
- [Actual first break dyadic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-first-break-dyadic-source-seam.md): the first real break at a given period is the correct marked coordinate, not a nominal depth. Here the 1149 precursor makes a vastly longer next horizon than the 1826 precursor.
- [Late-source budget against predicted period](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-predicted-period-late-source-budget.md): moving right-edge certificates are not stationary center observations.
- [One common template across cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-common-periodic-template-across-actual-cutoffs.md): each conditional strip must be separated from a single unrestricted assertion; exact ≥1500 and incomplete ≥1000 band are deliberately different.
- [Preceding exact period256 long-precursor band](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-period256-14771-1850-band-optimum-and-rank-code.md) supplied the finite-prefix approach; the [prior source-frame cancellation](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md) preserves the physical marked boundary.

This is a verified 130,412-column unrestricted lower bound and exact cap for the longer ≥1500 precursor region. Fixed center and Rule30 prize remain open. Next: continue the four unfinished roots with increased caps and inspect precursors below1000.
