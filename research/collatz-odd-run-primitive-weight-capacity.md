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

## Low-strip occupancy without a global strip assumption

Assume only X_j≥0 always. The same [one-sided occupancy argument](https://github.com/eliottcassidy2000/math/blob/1df4e09eeaa6f7c86480ddb6bd8d44a1a66192e1/research/collatz-survivor-height-occupancy-and-odd-core-capacity.md) puts every low prefix X_j≤w up to time J under [3^w/(6 log 3)+o(1)]J; high prefixes may be arbitrarily large. Discard finitely many terms up to the first odd move. Thereafter the orbit consists entirely of units modulo three: an odd move lands at 2 mod 3, and a halving preserves being a unit. Every remaining low-strip height must therefore occupy one of only two thirds of the slots, with no repeats. In particular
```
limsup #{j≤J:X_j≤w}/J ≤ min(1,3^w/(9 log 3)).
```
At w=1 this forces proportion at least 1−1/(3 log 3), about 69.66%, strictly above one in lower asymptotic density. No bound on high-surplus prefixes is used.
