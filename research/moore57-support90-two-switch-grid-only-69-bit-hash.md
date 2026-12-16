# Three grid-only symbols detect any two distinct packet switches

The [overlapping-switch moment test](https://github.com/eliottcassidy2000/math/blob/73f428a73521dc3cff152b05ad9862b109142194/research/moore57-support90-two-switch-moment-hash.md) uses only grid reads for its first three symbols, but its cubic enhancement needs access to richer packet weights. Here is a larger-field solution that **uses only the original pooled grid**, with no cubic observables. It guarantees **69 parity bits** for an arbitrary sum of at most two distinct formal rectangle switches. Optimality is not claimed.

Let d_{ij}=n_i+n_j be the binary difference of two named five-block incidence columns on one shore. There are C(90,2)=4005 distinct nonzero d_{ij}: if two distinct pair differences were equal, their symmetric difference in column indices would give a dependence of either two or four distinct columns. Any set of at most five blocks has a private anchor in each block, since every other block can share at most one of its five points. No such dependence exists.

Choose a field F of size 2^23. Pick one uniform linear anchor weight u∈F^45. For each d forbid u·d=0; for each distinct d,d' forbid u·(d+d')=0. All the forbidden linear forms are nonzero, so each removes exactly a 1/|F| fraction of weights. The number of conditions is at most
```
4005 + C(4005,2) = 8,022,015 < 8,388,608.
```
Some weight therefore makes all 4005 projected pair differences distinct and nonzero. The same argument applies independently to the other shore. This is a finite precomputation using the named incidence arrays; it does not use X or the erased labels.

Let a_i and b_j be the resulting block sums. Record the weighted grid contractions with anchor weights (u,v), (u²,v), and (u,v²), squaring coordinatewise in the field. Squaring commutes with the binary block sum, so all three are legitimate reads of the original grid. A unit rectangle with differences x,y changes them by (xy,x²y,xy²). If two rectangles cancel, equality of the first and division into the next two give the same x and the same y. Pair-difference injectivity makes their packet pairs identical. Thus any two *distinct* rectangles are detected even when both pairs are disjoint. A single rectangle is detected by the first coordinate alone.

The use of a larger field trades bit count for retaining the original linear sensor. This is a readout guarantee on formal switches, not an assertion that a switch occurs in the 90-site layout.
