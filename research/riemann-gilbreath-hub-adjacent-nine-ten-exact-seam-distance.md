# Adjacent passing hub windows have minimum seam distances one, one, four

Place two length-m windows one return apart. Each must pass its own full depth-m bank; allow their 5(m−1) overlapping physical block digits to disagree at named positions. The exact minimum Hamming distances are **1 at m=8, 1 at m=9, and 4 at m=10**. Block numbers in this note are one-based absolute positions on the common m+1-return tape.

- At eight the one-block addresses are precisely **9 and 30**, matching the [sharp single-seam census](https://github.com/eliottcassidy2000/abstract-structures/blob/7dc3c9d2ee4aaa6136abfcfb8f486bb2feead829/abstract-concepts/gilbreath-eight-window-sharp-single-seam-erasure.md).
- At nine there is exactly one possible one-block address: **7**.
- At ten, no choice of up to three seam blocks suffices. **{9,18,23,35}** attains four. This differs from repairing only one shorter window or finding two exact windows at a larger spacing.

Raw-offset witnesses, in pinned word IDs:
```
8 / 9: 37,41,75,84,29,85,13,35 | 38,75,84,29,85,13,35,24
8 / 30: 49,40,75,72,26,49,4,24 | 40,75,72,26,50,4,24,25
9 / 7: 36,96,27,87,8,5,75,17,6 | 72,27,87,8,5,75,17,6,6
10 / 9,18,23,35: 74,2,75,30,25,75,86,29,27,18 | 5,75,24,31,75,84,29,27,18,78
```

## Keep the two copies of a seam digit independent

Use [the named boxes and one-return-shifted bank](riemann-gilbreath-hub-equal-window-minimum-overlap-lags.md). When erasing agreement at a named block, give its right-side occurrences a fresh coordinate, and fill the original right-side coordinate with the unrestricted menu. The left-side coordinate stays constrained as before. Then run exact box intersection on the expanded tape. It is not valid to erase the block separately in every prime's box and immediately forget it: those primes would be allowed to choose mutually incompatible values even within one window. A fresh *shared right coordinate* preserves that within-window constraint.

At depth nine the core {349 left,349 right,337 right} suffices to screen trial single seams before enforcing the full bank. At depth ten the core {293 left,419 left,293 right,389 right} gives one surviving left box and three surviving right boxes. Comparing the left box with the three right boxes gives disjoint-menu sets whose inclusion-minimal members are **{26} and {18,35}**. Thus a proposed triple seam must contain 26 or both 18 and 35. Among the 45 overlap blocks there are exactly binom(44,2)+43−1=988 candidate triples after that filter. All 988 fail under the full bank when tested with independent copies. Every smaller seam is contained in a triple, so it fails as well. This certifies the lower bound; the four-block raw witness certifies equality.

The four-block witness was found by carrying separate left and right boxes and discarding a branch as soon as the two aggregate menus are disjoint at more than four overlap blocks. Disjointness persists under further intersections. At a leaf, choose the same label where the aggregate menus intersect and distinct labels where they do not. The verifier then constructs both full offset sets and checks every individually permissive prime separately on each. This is finite wheel compatibility, not actual prime-run realization.
