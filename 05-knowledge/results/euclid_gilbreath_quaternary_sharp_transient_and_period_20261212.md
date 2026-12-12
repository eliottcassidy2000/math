# All four-symbol zero-boundary tapes settle by 2n−2, and the bound is sharp

The [previous quaternary strip proof](https://github.com/eliottcassidy2000/math/commit/5acfe3fd5c6ef2c811a699b27de7336f59994682) used a small finite period check. It extends to all widths. For x=(x₀,…,x_(n−1)) in {0,1,2,3}^n with a permanent zero at the right, let T(x)_i=|x_i−x_(i+1)|. Then the **maximum transient is exactly 2n−2**. The **least eventual period of each individual tape** is
```
max(dyadic(r+1), dyadic(u−r)),
```
where r is the rightmost originally odd position, u the rightmost originally nonzero position, a missing position is −1, and dyadic(k) is the least power of two ≥max(1,k). This is the zero-spatial-boundary evolution, distinct from [the archive's purely periodic age clock](https://github.com/eliottcassidy2000/math/commit/bf1706c70da0affc0c8744f9b05d4d282b04479b) and from circular Ducci evolution.

## The two periods and their sharp upper bound

Parity always evolves by I+S, where S shifts one site toward the left and fills with zero. Its least period is dyadic(r+1): (I+S)^B=I+S^B for dyadic B, and S^B kills the parity vector precisely when B>r. All positions to the right of r stay in {0,2}; dividing by 2, that suffix has least period dyadic(u−r) for the same reason. If r=−1 this suffix is the whole tape. Thus the displayed number B is necessary.

It remains to synchronize the nonbinary region with that same B. If the whole tape starts in {0,3}, division by 3 already gives an exact binary trajectory. Otherwise let j be the rightmost input 1 or 2. After j steps every position at or left of j lies in {0,1,2}: its original window contains the nonextreme input at j. The position j itself always stays in {1,2} by the single-endpoint erosion lemma, so its value is fully determined by parity and already B-periodic. The suffix to the right of j remains in {0,3} and is also B-periodic.

Compare the trajectories starting at times t and t+B. They share all parity values throughout. Choose a time s and a boundary b as follows:
- If r≤j, take s=j and b=r. The boundary value is 1, since its odd parity never changes and by then it is ternary; the even tail to its right already agrees.
- If r>j, take b=j. Starting from the parity snapshot at time j, let k be the distance to the first odd position at or right of b. It exists since position r stays odd, so k≤r−j. The first tap reaching that position makes b odd at time s=j+k. Its value is therefore 1, and all to its right already agrees.

At time s both snapshots are ternary on every site at or left of b. For i≤b, the window [i,b] contains the boundary 1, so the [ternary reset formula](https://github.com/eliottcassidy2000/math/commit/b66d80075318832b90c73b5666ca1201024d1fb5) makes the two values equal at i after b−i steps. This diagonal equality is permanent: the right neighbor has already agreed and the rule is deterministic. Hence the entire tapes coincide by time s+b≤j+r≤2n−2. This proves the exact eventual period, since the two observed binary periods were necessary.

## A worst case at every width

Set j=n−1 and choose the initial parity vector q=(I+S)^(−j)e_j, with e_j the single rightmost 1. Interpret those bits to the left as 0 or 3, and put the literal symbol 1 at j. At time j the parity is e_j; at time j−1 it is (I+S)^(−1)e_j, namely all ones. By time j−1 all positions 1 through j are already ternary (their original windows include j), so at that time they are literally all 1. At time j their internal differences vanish and the last site stays 1. At site 0 the window has exactly one nonextreme endpoint, so the value is 1 or 2; its parity is zero, so it is 2. The snapshot at time j is exactly
```
2, 0, …, 0, 1.
```
For the next j−1 steps the left output is still 2: the corresponding windows do not yet reach the last 1 and have only one active even input, at the endpoint. At time 2j and thereafter every site reads a window containing that fixed rightmost 1 (with zeros beyond the boundary), so the tape is binary. Thus the state at time 2j−1 was not yet on the eventual cycle. For n=1 the transient is zero directly.

All 87,380 four-symbol tapes at widths 1–8 were checked by exact orbit traversal against both formulas. The construction and bounds are all-width and give no assertion about prime input rows entering the four-symbol alphabet.
