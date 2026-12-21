# Exact distance at every two-row lane length

[Euler's sharp two-lie length](https://github.com/eliottcassidy2000/math/blob/cf2b021ffde928047ca2d1f60a9f1189e5d0f066/research/euler-gilbreath-two-row-two-lie-exact-lane-length.md) is the first case of a full lane-length law. On a full even h-phase fibre, h≥6, let the base lane have L=qh+r cells, 0≤r<h, and read every cell of that row and of its next row. For L≥1 the exact minimum distance is
```
r=0:         4q−1
1≤r≤h−2:    4q
r=h−1:      4q+2.
```

For an even phase difference S, each cell on the first row reads membership, and the next row reads a cut on the cyclic adjacent-phase graph. For nontrivial proper S the q complete phase rounds contribute q(|S|+|cut S|). The parenthesis is at least 4, and equality occurs precisely for adjacent pairs. The all-phase difference has weight L and does not lower any of the displayed minima.

* At r=0 one wraparound edge read is absent, so subtract at most one from the complete-round bound. A pair containing one endpoint of that edge, but not both, attains 4q−1.
* At 1≤r≤h−2, the extra base reads are phases 0,...,r−1 and the extra cycle reads are edges at indices 0,...,r−2. The pair of final phases costs none of these extra reads.
* At r=h−1, an adjacent pair costs at least two of the extra reads: a pair strictly in the prefix has two base reads, and any pair containing phase h−1 crosses a retained edge beside its other vertex. The pair of final phases attains two. A proper even S other than an adjacent pair costs at least 6q≥4q+2 when q≥1. At q=0, a non-adjacent pair containing the unmeasured phase h−1 has a measured base neighbor of its own and at least one crossing measured edge; all other nonempty even sets already have two measured base phases, apart from pairs just addressed.

At h=8, full lanes of length 7,8,9,...,14,15,16 respectively have distances 2,3,4,...,4,6,7. The jump straight from 4 to 6 explains why there is no intermediate full-lane distance-5 stage. The claim is for the full menu and the full phase model; it does not determine the minimum subset of reads or assert realization by consecutive primes at arbitrary lane lengths.
