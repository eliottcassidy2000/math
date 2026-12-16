# Odd-run heads and tails raise the bounded Collatz survivor floor to 3.03

On the positive shortcut rail T(n)=n/2 if n is even and T(n)=(3n+1)/2 otherwise, write X_j=o_j−αj with α=log(2)/log(3). If an integer orbit has X_j≥0 for all j, then
```
limsup X_j ≥ log_3( 6 log(3) ( 4α − 8(1−α)/3 ) )
          = log_3( 40 log(2) − 16 log(3) )  > 2.10.
```
The useful sharper bound is the one below: retain the length cut at r=2 rather than mixing every odd site into a single pool.

Assume that eventually X_j≤w. Then the odd density is α, states are distinct, and by the [sharp carry envelope](https://github.com/eliottcassidy2000/math/blob/1df4e09eeaa6f7c86480ddb6bd8d44a1a66192e1/research/collatz-survivor-height-occupancy-and-odd-core-capacity.md), the maximum height through time J is at most M=[3^w/(6 log 3)+o(1)]J. The total number of adjacent odd pairs is at least (2α−1)J+O(1).

Consider a run of L odd states ending in the even state y. For each r=2,…,L, its r-th-from-last odd state z satisfies
```
y+1 = (3/2)^r (z+1).
```
Here z is an odd input of r consecutive odd moves. Because all these outputs have the specified parities, z+1 has v₂ exactly r (the run exits at an even y). Thus each such marked z is in one residue class modulo 2^(r+1) and obeys z+1 ≤ (2/3)^r(M+1). The capacity at each depth r is M/(2·3^r)+O(1), exactly the same unrefined count as using the run endpoint.

Now require a second, independent mark: if a run has a preceding odd run, the even gap between them has length ≥1, and using that gap can prevent distinct run heads from consuming the same dyadic core. This is precisely the previously cited odd-core filter. A further simple sharpening follows from the *finite* bound on run length. Every odd step increases the surplus by 1−α, so under w<8(1−α) all sufficiently late runs have L≤7. Thus the odd-core capacity can be truncated:
```
C_7 = Σ_(2≤r≤7) [1−2^(−2·3^(r−1))]/(2·3^r).
```
It gives (2α−1)≤C_7·3^w/(6 log 3). Therefore
```
limsup X_j ≥ log_3(6 log(4/3)/C_7) ≈ 2.7695176246658746.
```
This value is below 8(1−α), as required for the contradiction. For w smaller than this same bound the finite run cutoff automatically applies. It sharpens the infinite-series threshold 2.768254991483177 without assuming a stronger residue-density model. This is a bounded-strip exclusion on a nondescending coefficient address, not a uniform bound on such addresses and not a proof of Collatz.
