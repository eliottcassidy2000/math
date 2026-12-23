# 054: Complete conference-tetrahedron maxima through 16 and a four-rung hereditary chain

Scope: [000054-nash-hardness-from-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000054-nash-hardness-from-lpn) is cryptographic; manifest only inspected. Independent extremal tournament combinatorics, extending [053](https://github.com/eliottcassidy2000/math/commit/82a4a55e49e167170fe08928865c4b081341719c).

Define M(n)=max K(T), K number of skew-conference four-subsets of an n-tournament. For n>=5,
(n−4) M(n) ≤ n M(n−1).
If equality is attained by a tournament, every one-vertex deletion is extremal. More generally the total deficit of its deletions is exactly nM(n−1)−(n−4)K(T). This is a controllable hereditary version of the local tetrahedral statistic.

At n=13..16 the exact maxima are 220,308,420,560. They form a sharp four-rung chain: every downward step saturates this counting inequality, so any extremal order16 tournament has EVERY 13-,14-,15-vertex induced subtournament extremal. This is not a claim of uniqueness of the parent.

## Proof and broader exact table
Each conference 4-set survives in n−4 deletions; double count. The exact n13 certificate of 053 now gives upper bound M14≤14·220/10=308. Then M15≤15·308/11=420, M16≤16·420/12=560. Order16 skew conference exists by the doubling construction of 053. Its K16=560 from zero switch variance. Since the upper bounds are tight at the parent and each downward counting inequality, all of its induced 13–15-vertex descendants attain the stated maxima. Conversely any extremal parent at any of these rungs has all lower deletions extremal until 13.

Combining this with earlier sessions gives M(n) for every n≤16:
| n | maximum K |
|---:|---:|
|1|0|
|2|0|
|3|0|
|4|1|
|5|2|
|6|6|
|7|14|
|8|28|
|9|42|
|10|70|
|11|110|
|12|165|
|13|220|
|14|308|
|15|420|
|16|560|

For 6 use the even 2 mod4 floor in 051 and conference8 deletion. For 7 use the odd lower bound attained by Paley7, for 8 conference doubling. Remaining orders were closed in 049–053. At the first four rungs n5..8 the deletion inequality likewise saturates each transition from5 to8, and at n9..12 from9 to12. Thus all the exact values in a window of four follow from the smallest starting rung and an encompassing conference witness.

## General conditional propagation
If an order4t+4 skew conference exists, deleting one vertex gives DRT order4t+3, deleting two gives n≡2 mod4 attaining the 051 floor, and deleting three gives n=4t+1 with variance [C(n,2)+8(2t²−t)]/16. If the latter construction is globally optimal at 4t+1, the entire 4-rung deletion chain is rigid as above. Therefore to understand these successive families, the nontrivial extremal obstruction is at 4t+1, not the three later rungs. The next new target is n=17 (t=4); skew conference20 may be constructed from Paley19, yielding its lower bound via three deletions.

## Dictionary
The user's odd/even tournament spectrum and Platonic finite cutoff motifs now have a precise four-rung hereditary extremal window. Three roots: named vertex-deletion geometry, staircase Young extension tilings, and Moore degree2→3 odd-cycle microcosm. The peer's minimal-deletion witness analysis is the inverse view of the same double-counting certificate. This is an exact finite extremal census and propagation theorem, not an assertion that all 4t+1 rungs have the proposed optimum or a proof of Moore-57.
