# A two-stride Gilbreath wall certificate using only the initial gap colors

This combines [Euclid's one-row sibling tolls](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md) with the *endpoint term* in [Gauss's two-row bound](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md). No middle-value optimization, higher off-wall threshold flag, or interior actual magnitude is needed in this certificate. It extends [Weil's width-4096 robust experiment](https://github.com/eliottcassidy2000/math/blob/73350853cc1d416ceea27f4428433baad86ec60e/research/weil-gilbreath-two-row-boxes-robust-wall-4096.md) with a simpler update.

Let [L_(s,j),U_(s,j)] be bounds of the correct parity on the normalized half-gap array. Propagate L by the one-row rule `max(parity,L_left-U_right,L_right-U_left)`. Propagate U by the minimum of these two offers (omit the second in the first row):
```
stride 1: max(U_(s-1,j)-L_(s-1,j+1), U_(s-1,j+1)-L_(s-1,j))
stride 2: max(U_(s-2,j)-L_(s-2,j+2), U_(s-2,j+2)-L_(s-2,j))
```
The first follows from the absolute difference. The second follows from the reverse triangle inequality `||a-b|-|c-b|| <= |a-c|`, **on the same b**. Induction proves a bound for every completion of the initial boxes. As a directed game, the certificate may choose its stride; a putative high cell must survive whichever stride was chosen and can then choose the supplying endpoint. Two independent one-row paths cannot impose this skip.

On the first 16,384 consecutive half-gaps after 3, keep 1 and 2 exact; for every larger one keep only its parity and its band [3,6], [7,10], ... . There are 12,443 independent two-way choices. The companion replay gives U <= 1 at every one of the 16,384 wall cells for **all 2^12443 completions**. On 4,501 gaps, using exact top seeds but only Rule-90 parity tolls, the stride rule likewise certifies all wall cells; the one-row parity toll by itself certifies 12. In particular the orange-only one-stride obstruction at depth 508 is resolved without asking for any extra interior color. Conversely, weakening the coarse-input run's lower bounds to parity alone gives only 27 certified walls, first failure at depth 7; the successful compression must keep the lower interval margin from the starting colors.

This is a finite robustness theorem, not an assertion that these bounds hold at all prime heights. The remaining arithmetic target is an all-height low-budget strategy for the stride game on prime-derived top bands, or a first failed bound showing which additional initial colors are necessary.
