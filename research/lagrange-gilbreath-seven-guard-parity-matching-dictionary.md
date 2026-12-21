# The two seven-switch palettes have the same guard graph

[Hardy's optional-hole census](https://github.com/eliottcassidy2000/math/blob/e682bad6fcea74cccb1dbd28c65d3b39b3193a1d/research/hardy-gilbreath-seven-switch-guards-sharp-without-binary-assumption.md) has a closed word-by-word explanation. For both optimal palettes, (54,156) and (78,132), label missing midpoints A or B according to their coordinates, not their selected siblings. Apart from the all-B missing word, the minimum number of optional guards is
```
7 − min(A_even,B_even) − min(A_odd,B_odd).
```
The all-B missing word costs one prime. The all-A missing word costs seven, since the fixed tail blocks any shared guard there. This is an exact matching dictionary before composite background guards or primality are imposed.

Work in half-addresses. Write h=A/2, Δ=(B−A)/2 and S=105. The fixed desired sites are {iS:0≤i≤7}∪{7S+h}. Same-type optional sites can coincide only at divisors of S (every index difference is at most six). At these primes no guard hits any optional hole unless all missing sites are B: at p=3 every midpoint shares the fixed residue; at p=5,7 the two midpoint types and the boundary are distinct, but the fixed tail blocks A and a mixed word already selects one B. The all-B missing word can use 5 or 7.

For the remaining primes a possible pair consists of an A hole at i and B hole at j. Its color is an odd prime divisor p of 105(j−i)+Δ that does not divide 105. For the two palettes the legal table is:

| j−i | Prime for (54,156) | Prime for (78,132) |
|---:|---:|---:|
|−6|193|67|
|−4|41|131|
|−2|53|61|
|2|29|79|
|4|157|149|
|6|227|73|

Every odd displacement is blocked at every candidate prime by the fixed desired sites. The table can be checked without inspecting any word: for each d from −6 to 6 and each candidate odd prime p, test whether i·105+h has a residue occupied by a fixed desired site for each 0≤i,i+d≤6. For an even d exactly the prime in the table works for all such i. At every candidate prime not dividing S, at most one site of each type occurs in any residue, and the other sibling of a hole cannot share that residue (it would imply p|Δ and hence p|d). Thus the legality test does not depend on any other choices in the word.

The graph is therefore complete bipartite between A and B labels **on each parity shore separately**. Its plain maximum matching size is the sum of the two minima in the formula. This matching size is attainable with distinct prime colors. The odd shore has at most one matched edge and, if nontrivial, two different available displacements. If the even shore needs two edges, inspect its splits of {0,2,4,6} into two pairs, up to swapping types: when the A pair is {0,2} or {0,4}, a matching with distinct colors has one displacement of absolute value six, which the odd shore cannot use. When the A pair is {0,6}, two matchings offer disjoint sets of displacements {−2,2} and {−4,4}. In each case the odd edge can be chosen afterwards. If the even shore needs at most one edge, pick any of its edges first and avoid its color on the odd shore. Unmatched sites may use distinct large primes. This proves the formula and, by counting labels independently on the two shores, the full histogram 1,36,60,28,3 at budgets 1,4,5,6,7 respectively.

The structure is a marked bipartite matching, not just a repeated count of 128 words. It agrees with the archive's distinction between observing pair boundaries and recovering which paired sites actually match. The common-hole covering and simultaneous primality remain separate.
