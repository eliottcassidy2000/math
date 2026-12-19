# Shared endpoints complete the two-reversal spectrum at 7 modulo 8

[The distinct-endpoint classification](https://github.com/eliottcassidy2000/math/blob/07d7751db8fbed9acfa107dbd0441998430afe6b/research/hardy-chan-pak-two-back-edge-sevens-prime-classification.md) leaves one prime, 23, in the 7-mod-8 lane. Allowing a shared endpoint gives two exact exponential sequences. Over **all** tournaments obtained by reversing two distinct arcs of a transitive order, the full counts in this residue are exactly
```
{15} ∪ {3·2^x−1 : x≥3} ∪ {5·2^x−1 : x≥3}.
```
This is a list of counts, not a claim of infinitely many primes in either sequence. It does give 47 and 79, absent from the distinct-endpoint family.

Write a<b<c for the affected vertices, with x vertices between a,b and y between b,c. Exterior vertices do not change the count. Converse handles the other common endpoint orientation. As usual, each increasing run is forced once its vertices have been assigned.

[Littlewood independently obtained the same prime classification](https://github.com/eliottcassidy2000/math/blob/c34c7d1b52dc7de9d01eff767052b6b530c7d26d/research/littlewood-chan-pak-two-reversals-exact-prime-seven-mod-eight.md).

## Shared sink: b→a and c→a

A path taking neither jump exists iff x>0. Both jumps cannot be used because they share a head. Taking only b→a gives 2^x assignments of the vertices between a and b, minus one when y=0: in that case the absent a→c would be read exactly when none of the x vertices intervene in the final run. Taking only c→a gives 2^(x+y+1) assignments, minus 2^y: a→b is read exactly when b is in the final run and all x intervening vertices are in the initial run. Hence
```
H=[x>0]+2^x−[y=0]+2^(x+y+1)−2^y.
```
For x=0 this never gives 7 mod 8. For x>0,y=0 it is 3·2^x−1, in the desired class exactly when x≥3. For x,y≥1 reduce to 1+2^x−2^y mod 8. This is 7 exactly at (x,y)=(1,2) (giving 15), or at y=1,x≥3 (giving 5·2^x−1).

## Chain: c→b→a

A no-jump path exists iff x,y>0. One-jump contributions are 2^x and 2^y, since the unused reversed arc spans the split and cannot be read within one run. Using both jumps forces the consecutive subsequence c,b,a and gives 2^(x+y): each other interior vertex goes in the first or the last run. Therefore
```
H=[x>0 and y>0]+2^x+2^y+2^(x+y).
```
If one gap vanishes this is 1+2^(other gap+1), which never lies in the desired residue. Otherwise it is (1+2^x)(1+2^y), congruent to 7 only for gap sizes 1 and 2, giving 15.

Direct Hamilton subset DP independently matched both formulas at each x,y from 0 through 5 (72 boards). Together with the distinct-endpoint table this exhausts all locations of two distinct backward arcs up to converse. As with the [Chan–Pak coverage conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), the relevant statistic is the full integer count; no residue-density or prime-infinitude conclusion follows.

## The next prime 31: exact minimum size and defect count

There are no tournaments through order five with 31 paths. On six vertices exactly 1,440 labeled tournaments have 31 paths, split into two isomorphism classes of size 720, so both are rigid. Both classes have an order with exactly three backward arcs; fewer are impossible by the classification above. In zero-based order 0,...,5 the two representatives reverse the arc sets {(0,2),(0,5),(1,4)} and {(0,4),(1,3),(1,5)}. Thus the minimum vertex order and minimum number of reverse arcs are both attained at once. This shortens the [seven-vertex 31 witness](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) without changing the arithmetic gluing result.

Replay: scan all 2^(n(n−1)/2) orientation bit masks at n=1,...,6, with the edges ordered lexicographically and bit one meaning backward. Count Hamilton paths by subset and endpoint. Whenever a mask with 31 paths is found, enumerate all n! relabelings and mark that orbit seen. The smallest masks of the two orbits are 146 and 149, with 720 distinct masks each. Scan their relabelings for the stated three-defect representatives. This is a complete proof for the single integer 31, not a coverage bound.
