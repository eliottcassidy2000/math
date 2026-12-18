# The cheapest Collatz 0110 seam spends an entry

The [0110 marked-band seam](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md) has minimum gap vector (64,96,72,54) on word 122. But a pair carrying that vector necessarily spends one first-band entry. Requiring both trajectories to have one in-band predecessor raises the least initial gap to **192**. Requiring two raises it to **576**. These bounds are attained by exact odd trajectories in the marked bands; the examples need not be adjacent in a complete cycle.

## Inverse branch pinning

For m>=4 the allowed level-zero starts of word 122 are exactly odd integers x=43 mod 64 in the interval ceil((16m-5)/9)<=x<=2m−1, by the four affine expressions in the source. This entire interval lies above (3m+1)/2. Hence an in-band predecessor, if any, is exactly (2x−1)/3 and exists iff x=2 mod 3. The alternative a=2 branch has images strictly below (3m+1)/2; no other branch maps within the band. The in-band predecessor is unique also by the [fresh-join collar](https://github.com/eliottcassidy2000/abstract-structures/blob/37143c205ddfa677e5b30a3cc7bd85d9aa4f41d2/concepts/same-address-descent/fourfold-collar-and-rearranged-collatz-joins.md).

For an initial gap of 64, if both starts are nonzero mod 3, one is 1 and the other 2 mod 3. Only one has an in-band predecessor. In an actual cycle the other must enter from outside. If *both* predecessors must be inside, the two starts have the same residue 2, so a nonzero gap is a multiple of 192.

The one-step predecessors are all below (3m+1)/2, since x<=2m−1 gives (2x−1)/3 <=4m/3−1. To have a further in-band predecessor at such a point y, one needs a=2 and y=1 mod 3. This is sufficient: (4y−1)/3 lies in [m,2m) throughout the predecessor interval (indeed y>m and y<4m/3). Equivalently x=2 mod 9, making the pair gap a multiple of 576. The word for the two incoming steps in forward order is 21. The 64→192→576 factors here measure the number of inverse levels retained, not the width of an unmarked gap chain.

## First bases and an exact count

For one predecessor choose the minimum gap 192 and x=107+192j, by the combined residues. The exact base interval is [150+96j,60+108j]. Thus the first base is 918 (j=8, pair 1643 and 1835). The last hole is 1685 and all bases from 1686 onward work. The eventual exact pair count is

    floor((m−150)/96) − ceil((m−60)/108) + 1.

It rises by one on shifting m by 864, the least positive shift with a constant integer increase (its slope is 1/864). For two predecessors choose the minimum gap 576 and x=299+576j, giving base interval [438+288j,168+324j]. The first base is 2742 (j=8, pair 4907 and 5483), the last hole is 5045, and the count rises by one on shifting m by 2592 once the intervals overlap. Specifically nonempty intervals first occur at j=8, and adjacent intervals have no hole for j>=16: the next lower endpoint is 726+288j and the current upper endpoint is 168+324j; the last hole before the j=16 interval is 5045. This direct formula is the test, not an assertion about primes or cycles.

The [seam quasiperiod calculation](https://github.com/eliottcassidy2000/math/blob/651440acfe32f4933195774c92c9e1b22ca7cdf3/research/collatz-marked-band-seam-exact-count-quasiperiod.md) supplies the exact shared-coordinate counting template. The [CRT-column rail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) explains why the modulus grows with inverse depth, and the [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) separates the two band inequalities from the ternary restrictions. Transfer to the multiband census: low-cost pair occurrences should be counted jointly with their entry marks, not all treated as extendible across the left boundary.
