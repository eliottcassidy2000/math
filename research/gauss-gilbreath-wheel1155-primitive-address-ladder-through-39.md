# Optimal primitive address ladder through span 39

Apply the [span-18 address replay](https://github.com/eliottcassidy2000/math/blob/07cfa1b32109097c2752c2b9936cff177bd663ac/research/gauss-gilbreath-wheel1155-primitive-optimum-addresses-18.md) at every primitive cutoff in the fixed wheel-1155 fourth-row frame. A packing counts only its nontrivial primitive intervals; the raw version additionally remembers the full local word list. Ordinary one-gap connectors are erased. The counts below refine the previously computed maximum *product*, a different observable.

| Cutoff | Physical addresses | Raw-alternative addresses | Lifts : physical frequency |
|---:|---:|---:|---|
| 1–11 | 1 | 1 | 1:1 |
| 12 | 72 | 72 | 1:72 |
| 13 | 288 | 288 | 1:288 |
| 14 | 512 | 512 | 1:512 |
| 15 | 64 | 64 | 1:64 |
| 16–17 | 128 | 128 | 1:128 |
| 18–19 | 768 | 2304 | 2:384, 4:384 |
| 20 | 1536 | 4608 | 2:768, 4:768 |
| 21–27 | 384 | 1152 | 2:192, 4:192 |
| 28–30 | 192 | 1152 | 4:96, 8:96 |
| 31–38 | 576 | 4608 | 4:192, 8:288, 16:96 |
| 39 | 288 | 2304 | 4:96, 8:144, 16:48 |

At 21 the optional 217–232 / 217–235 selector collapses to its first arm, and the two ternary windows 235–250 and 340–355 lengthen by six. At 28 the 508–520 / 502–520 selector is replaced by one compulsory 492–520 interval. That new interval always has **two** distinct legal ternary lists, so the physical count halves but the raw count does not change. The lists are
```
15433354,15433534,33451534
15451534,33433354,33433534
```
At 31 a two-option opening becomes three-option (adds 15–46), and the formerly forced interval 112–130 becomes a selector with alternative 120–151. At 39 the latter two choices collapse to the new single forced interval 112–151, halving both counts. At cutoffs 18,21,28,31–38,39, the respective products of the independent strict-overlap component sizes are 3·2^8, 3·2^7, 3·2^6, 9·2^6, 9·2^5 (component catalogs from the distinct physical words; equality with each physical count certifies independence).

Replay: in the pinned precursor to the span-18 script, replace the single condition `u+y<=18` by `u+y<=39` (only the primitive enumeration). Keep `inventory` from the address replay. For each K in 1..39 evaluate `inventory(K,true)`; its length is the raw count. Group those words by the interval labels, discarding the word-list suffix after each colon. For the independence check, intersect all resulting interval sets to obtain compulsory intervals; on the noncompulsory intervals take the components of overlap of interiors. Project each physical word to each component and multiply the distinct local counts. In the fixed wheel model only, this proves precisely which apparent local choices can be made independently. No assertion about prime realization is needed or implied.
