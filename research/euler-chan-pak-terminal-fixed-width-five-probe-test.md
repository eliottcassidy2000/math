# Five words of one width recover the entire terminal register

The [centered terminal cut](https://github.com/eliottcassidy2000/math/blob/a0177a6eb95ce8233533d6417b358a3ef8f24c73/research/gauss-chan-pak-terminal-cut-unimodular-after-centering.md) uses short prefixes of different lengths to recover its four integral coordinates. No change of width is actually necessary. At **every** chain width n≥4, use the five binary words with values
```
B0, B0+2, B0+4, B0+6, B0+1,   B0=2^(n−1).
```
Write F(B)=(H(B)−1)/2 for a fixed marked terminal tournament, and let its four coefficients in the centered basis be (a,b,c0,c1), so F(B)=aQ(B)+b floor(B/2)+c_(B mod 2). Then
```
a = F(B0+2)+F(B0+4)−F(B0)−F(B0+6),
b = F(B0+2)−F(B0)−a[Q(B0+2)−Q(B0)].
```
The baseline and the odd word then give c0 and c1 by subtracting the two known terms. Thus the five measurements span the full integral read lattice, at every such width. Their one redundant measurement is what supplies a unit pivot without having to choose a width-dependent odd minor.

The first formula is a mixed difference on the last two variable bits immediately before the fixed trailing zero. Those bits are adjacent, so their joint inversion interaction is exactly −1 in Q; every linear interaction with the earlier prefix or trailing zero cancels. The second formula uses that floor(B/2) changes by exactly one between the two even words. Both derivations work over every ring, after the integer centering has been performed.

Consequently two marked terminals agreeing on these five centered Hamilton counts at any one width agree on **every** chain word at every width. This is a small exact substitute for recomputing the long tournaments, and isolates the same signed square used in the Gilbreath mixed-difference and Ferrers seam constructions. It does not assert that terminal signatures fill every odd target.
