# The finite odd-run cap sharpens the bounded Collatz survivor floor

On the positive shortcut rail let X_j=o_j−αj with α=log(2)/log(3). Assume X_j≥0 for all j, and suppose eventually X_j≤w. The odd density is α, the states are distinct, and by the [sharp carry envelope and odd-core capacity](https://github.com/eliottcassidy2000/math/blob/1df4e09eeaa6f7c86480ddb6bd8d44a1a66192e1/research/collatz-survivor-height-occupancy-and-odd-core-capacity.md), the maximum height through time J is at most M=[3^w/(6 log 3)+o(1)]J. The total number of adjacent odd pairs is at least (2α−1)J+O(1). Since each odd step raises the surplus by 1−α, the width bounds the actual length of an odd run.

If w<8(1−α), every sufficiently late run has length at most seven. Thus the odd-core capacity can be truncated:
```
C_7 = Σ_(2≤r≤7) [1−2^(−2·3^(r−1))]/(2·3^r).
```
It gives (2α−1)≤C_7·3^w/(6 log 3). Therefore
```
limsup X_j ≥ log_3(6 log(4/3)/C_7) ≈ 2.7695176246658746.
```
This value is below 8(1−α), as required for the contradiction. For w smaller than this same bound the finite run cutoff automatically applies. It sharpens the infinite-series threshold 2.768254991483177 without assuming a stronger residue-density model. This is a bounded-strip exclusion on a nondescending coefficient address, not a uniform bound on such addresses and not a proof of Collatz.
