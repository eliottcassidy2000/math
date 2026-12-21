# An all-length signed return law in Paley(27)

The [three-fold exceptional matching](https://github.com/eliottcassidy2000/abstract-structures/blob/8a1108eb31ec01b3c2d6b16933188150c145c57c/abstract-concepts/paley-27-trace-triples-elliptic-matching-holonomy.md) can be put in one gauge for **all** loops. The move keeps the sheet for equal labels and shifts it by −1 for unequal labels.

Let T be the trace to F₃. Choose w in ker T outside F₃, so T(w²)=−1 by the source calculation. Choose x of trace 1 and replace it by x+c w to make T(xw)=0. Write the vertices tx+uw+h, with t the trace and h the sheet. For a move from t to t+1, in characteristic three even across the wrap the representative difference is x+(v−u)w. The exceptional matching shifts h by
```
1+s₂(x+(v−u)w)=T(x²)−(v−u)².
```
Replacing h by h−tT(x²) removes the constant. Thus each move has the same transfer M=I⊗I+(J−I)⊗S^(-1), where J is the all-ones matrix on u-labels and S is the shift by +1 on sheets.

Put ω=exp(2πi/3) and weight voltage a by ω^(ja). In sheet mode j, the transfer eigenvalues are 1+2ω^(-j) on the constant u-line and 1−ω^(-j) on its two-dimensional complement. For j=1 both eigenvalues cube to +3i√3; for j=2 they cube to −3i√3. For j=0 the eigenvalues are 3 and 0. The resulting Fourier sums on rooted closed u-walks of length 3k at one trace (any initial u) are
```
F₀(k)=27^k, F₁(k)=3(3i√3)^k, F₂(k)=3(−3i√3)^k    (k≥1).
W_a(k)=[27^k+6(3√3)^k cos(kπ/2−2πa/3)]/3.
```
Direct integer replay of the nine-state transfer gives, at lengths 3,6,9,12 in voltage order 0,+1,−1:
```
(9,18,0)
(189,270,270)
(6561,6318,6804)
(178605,176418,176418)
```
The six-step multiplier on the signed sheet modes is −27, or −1/27 after normalizing the three choices per move. To count rooted closed walks on the 27 original vertices, use 9 W₀(k), choosing a starting trace and sheet. These are walks, not necessarily simple cycles.

The elliptic trace in the local norm calculation retains the majority but not the matching atlas. The alternating Fourier mode quantifies information it cannot reconstruct from that majority. This is a finite tournament result, not a BSD or geometric-cycle claim.
