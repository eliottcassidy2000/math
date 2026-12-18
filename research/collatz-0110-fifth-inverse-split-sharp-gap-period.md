# The fifth inverse step splits the 0110 seam without increasing the minimum gap

In the [0110 seam](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md), starts lie in the first dyadic band, visit the second twice, and return to the first on forward halving word 122. The [entry-free minima](https://github.com/eliottcassidy2000/math/blob/36a1f316ccc50ed676ef6a4aec8fa5ae732bc6b9/research/weil-collatz-entry-free-band-seam-minima.md) for one and two in-band predecessors are 192 and 576. Keeping three and four predecessors raises the gap to **1728** and **5184**. Keeping **five** predecessors still costs only **5184**: the two backward paths take different branches at the new cut. At that least width the admissible band bases are eventually periodic and never become cofinite.

## The first four inverse steps are forced

Let the band base be m. The initial starts of the 122 word are x=43 mod 64 in the interval ceil((16m−5)/9)≤x≤2m−1. A pair of distinct starts implies m≥54. For an in-band target y, predecessors on branch 1 occur above the inverse cut (3m+1)/2, and branch 2 images are below it. In each case the relevant inverse is (2^a y−1)/3; simply landing in the indicated half does not guarantee integrality or that the predecessor stays in band.

Substituting the start interval forces the first four branch choices in backward order to be 1,2,1,2 whenever all exist: the input values at those four choices are x, (2x−1)/3, (8x−7)/9, and (16x−23)/27, alternately above, below, above and below the cut. At each depth d≤4, integrality of the final predecessor permits one residue class modulo 3^d. Thus two distinct starts share their class both modulo 64 and modulo 3^d, and their gap is at least 64·3^d. For d=3 the pair 15275,17003 at m=8502 attains 1728. For d=4 the same pair attaining the d=5 bound below also suffices.

## The split at depth five

The input to the fifth choice is y=(64x−119)/81. Now its interval straddles the inverse cut. If two starts differ by 5184, their fourth predecessors differ by 4096≡1 mod 3, so they cannot have a common fifth branch. The only possible ordering is branch 2 for the lower start and branch 1 for the higher. This requires y≡1 mod 3 (and then the upper value is 2 mod 3), i.e. 64x≡200 mod 243. Together with x≡43 mod 64 it gives exactly
`x=11819+15552n,quad x'=x+5184,quad n≥0.`
The two fifth predecessors are (256x−557)/243 and (128x'−319)/243. All intermediate predecessors must still be checked against their bands; these congruences merely make both chains integral and odd.

For m=24054, n=2 gives starts 42923,48107. Their backward words are **12122** and **12121**. The corresponding extracted histories (start first, then backward) are
```
42923,28615,38153,25435,33913,45217
48107,32071,42761,28507,38009,25339.
```
The forward histories are (42923,64385,48289,36217) and (48107,72161,54121,40591), both in bands 0110. This certifies the minimum at depth five and also at depth four. The example even has both fifth predecessors nonzero modulo 3.

## Exact phase windows at the least width

For each fixed n the admissible m are exactly the integers in
```
[max(8502+7776n, 6225+8192n), min(6648+8748n, 8955+8192n)].
```
To obtain it, a site u in band j gives bounds floor(u/2^(j+1))+1≤m≤floor(u/2^j). Substitute the six backward and three additional forward sites for each start. The surviving lower constraints are the higher start and the lower start's fifth predecessor; the surviving upper constraints are the lower start's second forward site and the higher start's fifth predecessor. The table verifies the reduction; a pair (b,d) denotes b+dn.

| Site | Lower bound on m | Upper bound on m |
|---|---:|---:|
| lower start | (5910,7776) | (11819,15552) |
| its inverse 1 | (3940,5184) | (7879,10368) |
| 2 | (5253,6912) | (10505,13824) |
| 3 | (3502,4608) | (7003,9216) |
| 4 | (4669,6144) | (9337,12288) |
| 5 | (6225,8192) | (12449,16384) |
| its forward 1 | (4433,5832) | (8864,11664) |
| 2 | (3325,4374) | (6648,8748) |
| 3 | (4987,6561) | (9973,13122) |
| higher start | (8502,7776) | (17003,15552) |
| its inverse 1 | (5668,5184) | (11335,10368) |
| 2 | (7557,6912) | (15113,13824) |
| 3 | (5038,4608) | (10075,9216) |
| 4 | (6717,6144) | (13433,12288) |
| 5 | (4478,4096) | (8955,8192) |
| its forward 1 | (6377,5832) | (12752,11664) |
| 2 | (4783,4374) | (9564,8748) |
| 3 | (7174,6561) | (14347,13122) |

The first two intervals are empty; n=2 begins at 24054. For n≥6 the interval is [6225+8192n,8955+8192n]. Therefore its eventual set is one run of **2731 residues modulo 8192** with a unique beginning, proving least eventual period 8192. The intervals are disjoint, so an admissible base has exactly one least-gap pair. In contrast to the [earlier growing seam count](https://github.com/eliottcassidy2000/abstract-structures/blob/6bd287b29aa9328b59272906bcae3ea2b03ee41f/concepts/cross-fold-seams/collatz-growing-seam-least-quasiperiod.md), there is no eventually affine growth in the number of pairs: the cold and warm branches impose parallel active bounds after the split. This is an exact local itinerary statement, not adjacency or occurrence in a positive cycle.
