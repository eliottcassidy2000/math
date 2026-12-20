# Runs divisible by 3 in the third difference of the half-gaps

Count zeros as divisible. Here depth is measured from the half-gap row, not from the primes themselves. The new row is one below [the preceding mod-3 wheel](https://github.com/eliottcassidy2000/math/blob/66d250bb7419fed5ff4fee893b081948d7378c6e/research/weil-gilbreath-second-half-gap-difference-mod3-wheel.md).

| Half-gap cap | All-prime-admissible maxima by common depth-two residue (0,1,2) | Largest observed third-row run through 100M | First attaining endpoints |
|---:|:---|---:|:---|
| 3 | 2, 1, 0 | 2 | 31–53 |
| 4 | 9, 5, 0 | 6 | 55793–55843 |
| 5 | 28, 7, 3 | 8 | 21557–21617 |
| 6 | 29, 21, 3 | 9 | 128939–129023 |
| 7 | 56, 34, 7 | 11 | 128939–129049 |
| 8 | bounded by (182,84,19) using wheel through 13 | 12 | 128923–129049 |
| 9 | bounded by (182,197,30) using wheel through 13 | 12 | 128923–129049 |

Admissibility here means the finite prime offsets fail to occupy all residues at **any** prime. These upper bounds apply to actual consecutive primes starting above 13 by the finite wheel argument below. Exact admissible maxima through cap seven are not assertions of actual-prime attainment except at cap three, where 31,37,41,43,47,53 has half-gaps (3,2,1,2,3), second differences (0,0,0), and third differences (0,0). The scan includes starts above 13 (its initial seed is 13, which did not improve any listed maximum). For caps 5–9 the separately optimized positive output counts within divisible actual runs are 5,6,6,7,7, respectively; these need not be achieved by the longest run. As in [Nemenyi's second-row packing](https://github.com/eliottcassidy2000/math/blob/10d317f25ad76465b96dc1fe7b24c09024b69d32/research/nemenyi-gilbreath-depth-two-sparse-positive-packing.md), zeros do not end the run.

## Wheel and exhaustive finite pruning

Let q(x,y,z)=||x−y|−|y−z||. A third output is divisible by 3 exactly when overlapping triples have the same q residue. Thus store the named three actual gaps, not just q, plus the left phase a modulo W=15015 in half-gap coordinates. A state (a,x,y,z) is allowed if a,a+x,a+x+y,a+x+y+z are all units mod W. Shift to (a+x,y,z,w) when that state exists and the q residues agree. A path of L edges represents L third outputs. The graph is acyclic for each cap 3 through 9, checked by a DFS recursion-stack test. An actual sequence can use the starting phase p_left/2 modulo W, since 2 is invertible modulo every wheel prime.

For each starting triple, DFS also carries the whole cumulative offset list. Extending a path cannot remove a residue from that list. Prune it as soon as some prime outside W is fully covered. With B the largest graph path length, only primes ≤B+4 need checking; the block has at most B+4 prime sites. The raw longest graph suffix gives an independent pruning bound. For actual upper bounds, an inadmissible block could have one endpoint equal to the obstructing prime; this cannot happen in the displayed scan, but for general use a prefix argument gives the stated start >13 threshold: the only non-wheel pruning primes considered at caps 3–7 are ≥17, so any exceptional long block would start at a prime ≥17 and contain an obstructing prime q at least its start. Such low starts must be checked directly through the largest pruning prime. The explicit check below excludes any violation. For caps 8 and 9 no extra pruning is used and start >13 suffices immediately.

Raw graph states and longest paths before the extra prime checks:
```
3: 4914, 2 1 0
4: 9891, 9 5 0
5: 21309, 32 7 3
6: 50218, 32 21 3
7: 77543, 87 35 7
8: 109205, 182 84 19
9: 185814, 182 197 30
```

Maximum witness for the residue-zero rail at each of caps 3–7, recorded as a half-gap word:
```
3: 1,2,1,2,3
4: 2,3,4,3,2,1,2,3,4,3,2,1
5: 3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2
6: 3,4,3,2,1,5,4,5,1,5,1,5,1,5,4,3,2,1,2,3,4,5,4,5,4,3,2,3,4,3,2,6
7: 2,3,7,6,2,3,7,6,5,1,5,4,5,1,5,1,2,3,7,6,5,4,3,2,3,4,5,6,7,3,2,3,4,5,4,5,1,5,1,2,1,5,1,5,6,7,6,5,4,3,2,3,7,6,2,3,7,3,2
```

Replay skeleton: DFS color states white/gray/black; set tail(v)=max(0,1+tail(w)) over allowed edges. Enumerate start states sorted by decreasing tail. For a fixed residue and a current length L, discard a node if L+tail is no greater than the best admissible length already found. Otherwise test every non-wheel prime ≤ the current number of sites and recurse over each outgoing edge, pushing the new cumulative offset. The initial offsets are (0,x,x+y,x+y+z). The scan of actual primes uses a separate odd sieve and the four-gap formula. The small-start check follows by restricting the same scan to starting primes from 17 to 89: every possible exceptional start is in this range since the largest raw bound at caps 3–7 is 87, and checking the first raw-bound+4 sites resolves it.

**Limit:** these are capped half-gap results. No uniform uncapped bound on actual-prime runs or consequence for Gilbreath's conjecture follows.
