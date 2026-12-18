# A same-area exchange changes the chord-cap Hamilton count by exactly two

The [first-cell gap](./chord-arc-chan-pak-first-cell-exponential-gap.md) says that moving **monotonically** above the chord λ_ch costs order √H in the unmarked tournament readout. If a cell is exchanged instead of added, the situation is completely different: for **every R≥6**, there are two Young diagrams between λ_ch and λ_arc with the same area and Hamilton-path counts differing by exactly **2**. This is the smallest positive difference (the compiler's counts are odd).

## Even radii: an exchange within the first lattice layer

For first-layer cells (i,R+1−i) and (j,R+1−j) with i<j, the individual costs are those of the first-cell gap proof. There is only one interaction: the old cell (i,R+1−j) receives both hook increments. If f(h)=2^(h−1)+[h=1], its extra charge is
```
f(2(j−i)+1)−2f(2(j−i))+f(2(j−i)−1)
 = 2                   when j−i=1,
 = 4^(j−i−1)            when j−i≥2.
```
Put R=2a+6. Keep row j=a+5 and exchange the extra cell in row a+4 for the one in row a+3. The exchanged cells are reflections through the diagonal, so their individual charges cancel exactly. The interaction goes from 2 to 4. All three sites lie inside the disk: it holds at R=6, and shifting the sites by (a,a) increases their norms by at most √2 a while R grows by 2a. Thus each board has precisely two cells above the chord and swapping one changes the unmarked read by +2. In particular this works at literal radii 144 and 1440.

## All odd radii as well: a short word replacement

Write A(u) for the usual binary value of u, and B(u) for the value of its reverse complement. In the [single-apex hook compiler](./chord-gauss-young-chan-pak-hook-nine-fourths.md), the weighted inversion sum across adjacent blocks u,v is A(u)B(v), from the factor 2^(distance−1). Suppose u,w,v and u,w',v are two words, where w,w' have equal length and the same first and last bits. All changes involving an outside block total
```
A(u)[B(w')−B(w)] + B(v)[A(w')−A(w)].
```
The u-to-v term and boundary bonuses are unchanged. Thus in a reverse-complement collar v=revcomp(u), the difference is the local difference whenever A(w)+B(w)=A(w')+B(w').

For R=6 the first-layer exchange has the middle words below; for R=7, surround those by 1 and 0. That extra collar is also reverse-complement, so the difference is unchanged.

| Base R | Middle word | Shape | Area | H |
|---:|---|---|---:|---:|
| 6 | 1010110100 | (5,4,3,3,2) | 17 | 573 |
| 6 | 1011001100 | (5,4,4,2,2) | 17 | 575 |
| 7 | 110101101000 | (6,6,5,4,4,3) | 28 | 3131 |
| 7 | 110110011000 | (6,6,5,5,3,3) | 28 | 3133 |

At each base the shapes differ by a single cell exchange and are visibly between the chord and disk (test each row endpoint). To grow R by 2a add (10)^a to **both** sides. The words are a reverse-complement collar, which preserves the exact difference because the base middle words have equal A+B (1534 in the even case, 7164 in the odd case). This translates the locations of all cap cells by (a,a), so the disk test continues to hold. The area excess stays two for even R and seven for odd R.

The construction cancels the large hook charges rather than reducing one such charge. It gives indefinitely many adjacent odd counts at the same tournament order and marked area, not a way of prescribing an arbitrary odd count. In particular the unmarked one-cell spacing obstruction is fundamentally a nesting obstruction.
