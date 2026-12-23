# Rule30 seventh-layer exact cardinality polynomial and four-octet extremizers

Rotation 124/223, 000098 tree 29bb3eeb7c7d6d3dc303cb028a1785e356a68522. Manifest title only; independent public CA and marked-subset combinatorics.

## Exact degree refinement
The [seventh-layer period count](https://github.com/eliottcassidy2000/math/commit/5d91b720bcc4f32b42468a9360e37714e554e01e) can retain the number of selected physical leaf coordinates, not just the total. Replace each support-cover recursion by a generating polynomial. The three permissible choices in a child pair have weights z,z,z². For a single gauge pair f=0,1,2,3 the eligible selection polynomial is respectively 2z+z², z+z², z+z², z². Union recursion splits by the actual first choice and filters the remaining masks as before. Exact polynomial addition is legitimate because those choices are disjoint. A tuple of remaining masks can be memoized at the polynomial level in just the same1579 subproblems.

The exact coefficients for selected leaf count k are below. Period8 remains zero; row sums equal C(32,k), verified for every k. Last column counts only period4 from newly doubled period2 parents rather than inherited from period4.

```text
k    period1   period2    period4    newly-doubled-to4
1    32        0          0          0
2    496       0          0          0
3    4960      0          0          0
4    31280     4680       0          0
5    130880    70496      0          0
6    380864    525328     0          0
7    792704    2573152    0          0
8    1188672   9325500    4128       32
9    1271296   26694816   82688      768
10   943616    62810288   758336     8768
11   459776    124311136  4253568    63360
12   131072    209188504  16473264   325296
13   16384     300154976  47202240   1262528
14   0         366709504  104726096  3815248
15   0         380035392  185687328  9034784
16   0         332129204  268951186  16726658
17   0         242717504  323005216  24205856
18   0         146545824  324889776  27469744
19   0         71864000   275509600  24509152
20   0         27949264   197843576  17163608
21   0         8342720    120681760  9367456
22   0         1825664    62686576   3937776
23   0         273408     27775392   1255264
24   0         24832      10493468   297476
25   0         1024       3364832    50976
26   0         0          906192     6032
27   0         0          201376     448
28   0         0          35960      16
29   0         0          4960       0
30   0         0          496        0
31   0         0          32         0
32   0         0          1          0
```

Sharp **period1 maximum cardinality 13**, period2 maximum25, period4 minimum8. In particular every 26-or-more leaf topology already has marked period4. This is exact over all 2^32−1 nonempty topologies. [Cardinality polynomial replay](https://github.com/eliottcassidy2000/math/blob/c5b0b2f6d6d3deb07de0ba493f009851304974dd/research/euclid-crypto098-rule30-seven-layer-cardinality-polynomial.py) uses prior affine rows, without enumerating all subsets.

## Extremal geometry: exact independent octet menus
Using the polynomial coefficients to prune the recursive support search, enumerate only masks with the three extremal cardinalities above. Divide the 32 final coordinates into four ordered octets (low-order first), each represented by an integer 0…255. The following product characterization is exact in the enumerated census.

**Maximum period1 (13 leaves, 16384 masks).** Each of the two consecutive *pairs of octets* has one weight-five octet. The remaining two octet weights are 0 and3 in either order across pairs. There are eight such ordered weight patterns. For each, the octets are independently chosen from the following menus:
* weight0: 0
* weight3: 7,11,13,14,112,176,208,224 (8)
* weight5: 55,59,61,62,115,124,179,188,199,203,205,206,211,220,227,236 (16).

Each ordered pattern attains exactly 8·16²=2048 masks; all eight give16384. The product assertion follows from all enumerated masks lying in these menus and attaining the full product count for each pattern.

**Maximum period2 (25 leaves, 1024 masks).** Each consecutive pair has one weight-eight octet. The other two weights are3 and6 in either order. Eight ordered patterns. Menus:
* weight3: 19,28,35,44,49,50,52,56,67,76,131,140,193,194,196,200 (16)
* weight6: 95,111,159,175,245,246,249,250 (8)
* weight8: 255.
Exactly128 per shape; total1024.

**Minimum period4 (8 leaves, 4128 masks).** Two distinct families:
* All four octets of weight2, each independently in {5,6,9,10,80,96,144,160}. Exactly8^4=4096, inherited period4 from the previous topology.
* One consecutive pair of octets both weight4, other pair zero. Each active octet independently in {51,60,195,204}. Exactly2·4²=32, the *newly doubled* family.

Their quartets always have sorted occupancy (0,0,0,0,2,2,2,2). The ordered octets distinguish the two mechanisms. [Extremal replay](https://github.com/eliottcassidy2000/math/blob/8ac0629df2d7ea31260b41244d669dd445183880/research/euclid-crypto098-rule30-seven-layer-extremal-masks.py) enumerates exactly these 21536 extremal masks, validates cardinalities and prints the ordered occupancy classifications. This is an explicit finite structural characterization, not a guessed symmetry pattern.

## Three former themes / peer bridge
* [Gauss phase-sieved Pascal tournament staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-pascal-phase-sieved-tournament-staircase.md): a named arc-address shear connects Pascal cells and Young tiles. Here ordered octets hide/retain a different marked recursion; sorting all block weights would lose the legal pairing.
* [Pascal-trie weighted basis erasure polynomial](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-trie-weighted-basis-and-erasure-polynomial.md) weights different local active-digit branches without division. This new support-cover polynomial similarly returns the full size filtration instead of the aggregate.
* [Gilbreath Pascal cut joint dyadic square weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pascal-cut-joint-dyadic-square-weights.md) keeps actual cut marks rather than only total signed weights. Here exactly the same occupancy multiset can lose the ordered octet adjacency condition.
* Peer's triangular tournament balance radius and recursive SCC species refinement likewise distinguish an aggregate extremum from the proper ordered-block structure. This is a different literal graded extremal family with exact menus.

Actual period256 witness 799056, four search trunks continue. No Rule30 fixed-center prize proof. Next 099.
