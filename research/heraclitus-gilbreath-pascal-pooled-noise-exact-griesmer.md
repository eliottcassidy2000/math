# Pooled parity under faults: an exact bound for the four-toggle plateau

Use [the actual twelve-input Pascal rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md): its toggle positions are 2,3,4,12, and a surviving (bad) toggle word has weight at most three. Here a fixed query can pool an arbitrary set of the twelve input coordinates by XOR, not necessarily an interval. Repeated queries are allowed. Compare the separate [sharp locality census](https://github.com/eliottcassidy2000/math/blob/fcfde4df652ba0def8eb53042b4fecdeef4ea133/research/euler-pascal-rise-clock-noisy-bottleneck-span.md) for distinct contiguous queries.

**Exact theorem.** With t silently wrong reports and e announced erasures, put D=2t+e+1. The minimum fixed pooled budget is
```
D + ceil(D/2) + ceil(D/4) + ceil(D/8).
```
In particular one lie costs **seven** pooled queries, compared with eight intervals. One lie plus one erasure costs eight; two lies cost eleven. At D≤4 no repeat is necessary.

## Why it is precisely a dimension-four code

The Pascal transform is invertible over F2, so any linear query in toggle coordinates is an available pooled query on input coordinates. For necessity keep just the actual word and the fifteen words made by deleting a nonempty subset of its four toggles. All fifteen are bad, and their report differences are exactly the image of the fifteen nonzero four-bit vectors under the query matrix restricted to those four columns. Separation under t lies and e erasures requires all these differences to have Hamming weight at least D. Indeed if a distance is at most 2t+e, erase up to e differences and split the rest as lies between the two hypotheses. Conversely, a dimension-four binary linear code of distance D gives a bank on the four named toggles only. Every weight-at-most-three word misses one of them, so the same distance now excludes **all** bad words, not just the fifteen deletions. This reasoning is about observation error on a parity diagnostic, not cryptographic protection.

For a self-contained length lower bound, choose a minimum nonzero codeword of weight d and puncture out its support. The kernel of this projection is exactly its span: another nonzero supported word of weight at least d would have to equal it. Each nonzero projected word has a lift whose weight inside the deleted positions is at most floor(d/2), by adding the chosen word if needed. Hence its outside weight is at least ceil(d/2). Iterating the dimension drop gives n≥d+ceil(d/2)+ceil(d/4)+ceil(d/8), which is at least the displayed expression at D.

## Constructions at every distance

For D=8q+r concatenate q copies of the four-row simplex generator (all fifteen nonzero columns in F2⁴), followed by a code at distance r. Each nonzero message in a simplex layer has weight eight. For r=0 nothing more is needed. The constructions for remaining r are:
- 1: four systematic reads.
- 2: those four plus their total parity.
- 3: the kernel of the 3×7 check matrix with all nonzero three-bit columns. It has dimension four, and a nonzero kernel word cannot have weight one or two.
- 4: append the parity bit to the distance-three code.
- 5: delete four simplex columns, three of which are a,b,a+b with a,b independent. No message reads all four deleted columns as ones.
- 6: delete just a,b,a+b, of which at most two read as ones.
- 7: delete one column.

Their lengths are respectively 4,5,7,8,11,12,14. They meet the lower bound and concatenate exactly because each ceiling gains a fixed amount per full eight-distance layer. The generators for r=3 and r=4 have distinct probe rows when read as evaluation on four information bits: repeated columns in either generator would imply a dual weight-two word, while every nonzero dual word of the seven-bit code has weight four (and the extra parity check and its translates in the eight-bit extension have weight at least four).

This result depends on the actual toggle word having weight exactly four for necessity. It does not give an adaptive lower bound or prove that the corresponding parity tape occurs with a prescribed arithmetic pattern on other prime blocks.
