# The 1440-phase witness has an exact ternary erasure checksum

For the [six-coordinate readout](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md), and in contrast to [repair by rereading coordinates](https://github.com/eliottcassidy2000/math/blob/a59974fee1998f3015073fca196c3e1fd9fb72d9/research/gilbreath-phase-readout-star-exact-adversarial-budgets.md), allow one separately stored checksum depending only on the seven-bit switch word. Read each of the six phase coordinates once. To recover the switch word after one announced erasure, **three checksum symbols are necessary and sufficient**, including if the erased reading is the checksum itself. This concerns the displayed optimal menu witness and assumes the checksum can be stored separately; it is not a claim about another prime phase.

Put an edge between two different words if they have successful projected vectors differing at just one of the six coordinates. This is precisely the one-erasure confusability graph. Any checksum must color this graph: erase the differing coordinate to see necessity. Conversely if a phase is erased, the distinct compatible words must have different colors; if the checksum is erased, the six phases already identify the word.

In the word labeling where bit j names which site is missing, the 392 edges have XOR masks 1,2,4,8,16,32,34,64. The edges of mask 2 occur only with bit 5 set. Edges of mask 32 or 34 have bit 5 clear at their smaller endpoint. The following three-color rule suffices:
```
color(w) = [parity(w & 93) + (bit5(w) ? 1+bit1(w) : 0)] mod 3.
```
Masks 1,4,8,16,64 change exactly the parity term. Mask 2 changes exactly the second term, by one. Masks 32 and 34 leave the parity term alone but cross from zero to a nonzero second term. And (0,32,34) is a triangle, so a binary checksum cannot work.

## Replay

Use the successful vector lists M from the six-coordinate readout certificate, in its listed prime order (13,19,23,29,31,41,43).
```python
from collections import Counter
E={(a,b) for a in range(128) for b in range(a+1,128)
   if any(sum(x!=y for x,y in zip(q[1:],r[1:]))==1
          for q in M[a] for r in M[b])}
assert Counter(a^b for a,b in E)=={1:64,2:32,4:64,8:64,16:40,32:32,34:32,64:64}
assert all(a&32 for a,b in E if (a^b)==2)
assert {(0,32),(0,34),(32,34)} <= E
def color(w):
    return ((w&93).bit_count()%2 + (1+((w>>1)&1) if w&32 else 0))%3
assert all(color(a)!=color(b) for a,b in E)
```

The obstruction is exactly the two ordinary switch directions (bits 1 and 5) and their coupled flip (mask 34): two binary directions make a ternary read necessary, despite an XOR description of every address. This repairs an announced erasure, not an incorrect unlabeled read.
