# Hidden tetrahedron in the minimal ten-guard cover: exact Tutte factorization and K4 minor transition

2026-12-22. Uses the verified common six-guard skeleton and four-hole completions in [Neményi's classification](https://github.com/eliottcassidy2000/math/blob/b7b86f42950cabbfd3fed6632e7d6a6fb928a36e/research/nemenyi-ten-guard-period120-six-core-four-hole-affine-classification-and-coefficient-minima.md), [Gauss's chromatic factors](https://github.com/eliottcassidy2000/math/blob/3ec6bc69365cb758c68d778e4f1e966cb6c57493/research/gauss-ten-guard-odd-hole-chromatic-factor-dictionary.md), and [Hadamard's global ten-guard theorem](https://github.com/eliottcassidy2000/math/blob/666ea8b30f30f7a25f39f3fb3aeaea3c59b194ff/research/hadamard-ten-guard-global-odd-hole-and-minima.md). This is a graph-theoretic refinement of the verified minimum cover family; no claim about unrestricted least coefficient.

## Three graphic cores
Rename six-tree skeleton vertices A=order2, B=3, C=4, D=12, E=20, F=24. Core edges AB,BC,BE,DE,EF. The order15 auxiliary P joins A,C,F; order30 auxiliary Q joins C,F. Order40 auxiliary G joins B,D. Every order60 vertex is pendant at F, and order120 is isolated. All added guards are pairwise disjoint.

Remove D (or the 40-path attached via D), and all 60/120 vertices. Depending on 15/30 presence, the remaining graph is:
- only 15: theta(2,2,3), between B and P along B-A-P, B-C-P, B-E-F-P;
- only 30: the five-cycle B-C-Q-F-E-B with pendant A;
- both: an actual subdivision of **K4**, with branch vertices B,C,P,F. The three direct edges form path B-C-P-F. The other three edges B-P, B-F, C-F are subdivided by A,E,Q respectively. This is a complementary pair of spanning paths in K4, not an informal resemblance to a tetrahedron.

Both 15/30 are present iff one of the three overlap types has three induced pentagons. Consequently exactly those three types contain K4 as a minor and have treewidth3; the other six are series-parallel with treewidth2. All nine are planar: the three core graphs are planar, adding a 40 guard is a parallel length-three path along the existing edge BE (path B-G-D-E), and pendant/isolate additions preserve planarity. The three pentagons in the subdivided tetrahedron are the two lifted triangular cycles of length5 and the lifted path-quadrilateral B-C-P-F-E-B; thus three of the old triangular/quadrilateral directions survive as induced odd holes. No Petersen or K3,3 minor occurs.

## Full Tutte dictionary, all nine types
Write A(x,y), B(x,y), C(x,y) for the Tutte polynomials of the above three cores, and A',B',C' for contraction of the distinguished BE edge. Standard rank-subset evaluation on the tiny cores (or series-parallel rules for the first two) gives the following complete sparse coefficient dictionaries; key (i,j) means coefficient of x^i y^j.
```
[
  {
    "t": {
      "5,0": 1,
      "4,0": 2,
      "3,0": 3,
      "2,1": 1,
      "2,0": 3,
      "1,1": 3,
      "1,0": 1,
      "0,2": 1,
      "0,1": 1
    },
    "c": {
      "4,0": 1,
      "3,0": 2,
      "2,0": 3,
      "1,1": 3,
      "1,0": 1,
      "0,2": 1,
      "0,1": 1
    },
    "T": 16,
    "C": 12
  },
  {
    "t": {
      "5,0": 1,
      "4,0": 1,
      "3,0": 1,
      "2,0": 1,
      "1,1": 1
    },
    "c": {
      "4,0": 1,
      "3,0": 1,
      "2,0": 1,
      "1,1": 1
    },
    "T": 5,
    "C": 4
  },
  {
    "t": {
      "6,0": 1,
      "5,0": 3,
      "4,0": 6,
      "3,1": 2,
      "3,0": 8,
      "2,1": 7,
      "2,0": 6,
      "1,2": 3,
      "1,1": 7,
      "1,0": 2,
      "0,3": 1,
      "0,2": 3,
      "0,1": 2
    },
    "c": {
      "5,0": 1,
      "4,0": 3,
      "3,0": 6,
      "2,1": 5,
      "2,0": 5,
      "1,2": 2,
      "1,1": 6,
      "1,0": 2,
      "0,3": 1,
      "0,2": 3,
      "0,1": 2
    },
    "T": 51,
    "C": 36
  }
]
```
Let K be the appropriate polynomial A/B/C and K' its contracted polynomial. Let c=1 if order40 occurs, d=count(60), e=count(120).
Then the full graph polynomial is
**T_G(x,y)=x^d·[xK if c=0; (1+x+x²)K+yK' if c=1].**
Isolates e contribute no Tutte factor (they do contribute q^e to the chromatic polynomial). Proof by deleting/contracting an added path edge: if a new parallel path of length l is attached along existing edge f, deleting its first edge gives l−1 pendant bridges and the old graph; contraction shortens the path. At l=1, parallel edge deletion leaves old graph while contraction leaves the old f as a loop. Induction gives (1+x+...+x^(l−1))T_G+yT_(G/f). Here l=3.

For the tetrahedral core, direct chromatic counting by the four branch colors agrees with Gauss: direct path endpoints differ. Of the three subdivided edges, either their endpoints are all distinct (one partition of four colors), exactly one adjacent-to-complement equality (three partitions of three colors), or two compatible equalities (one partition of two colors). Thus its chromatic polynomial is
(q)_4(q−2)^3+3(q)_3(q−1)(q−2)^2+(q)_2(q−1)^2(q−2).
Equivalently with a=q−2, T=a²+a+1, it is q(q−1)a(T²+a²), yielding the Gaussian quartic. The theta core is q(q−1)(q−2)(q³−4q²+7q−5), giving the plastic cubic under his stated transform. Here the algebraic transition is caused by a newly formed **subdivided K4**, not just the number of guards.

## One scalar recovers all nine overlap types
The main-component spanning-tree counts follow from T(1,1). Theta(2,2,3) has 16 trees; contracting BE gives theta(2,2,2) with12. The five-cycle has5 and its contraction4. The subdivided K4 has51: among the 16 Cayley trees the numbers using 0,1,2,3 of the subdivided edges are 1,7,7,1, and omitted edges contribute their lengths. Thus 8+28+14+1=51. Contracting BE reduces one length-two edge to length1 and gives36 (distribution 4,8,4 by 0,1,2 retained length-two edges). The 40 attachment transforms these counts into 60,19,189 respectively.

| auxiliary order multiset | main-component trees | acyclic orientations | proper 3-colors | proper 4-colors |
|---|---:|---:|---:|---:|
|15,30,40,60|189|4872|360|26712|
|15,30,40,120|189|2436|540|35616|
|15,30,60,120|51|1392|720|45792|
|15,40,60,60|60|2856|504|34776|
|15,40,60,120|60|1428|756|46368|
|15,60,60,120|16|816|1008|59616|
|30,40,60,60|19|1680|720|45360|
|30,40,60,120|19|840|1080|60480|
|30,60,60,120|5|480|1440|77760|

The acyclic orientations are T(2,0), including isolates/bridges correctly. These nine values are all distinct, as are the proper-4-color counts. Proper-3-color counts alone miss the pair with 720, and bare tree count misses pendant/isolate differences. Thus one exact scalar, acyclic orientation count, identifies the entire overlap type in this restricted family. For disconnected graphs the 'main-component trees' column is the number of spanning trees of the nontrivial component, equal to the graph's spanning forest count with one tree per connected component; it is not a claim of a connected spanning tree through isolates.

## Three archive bridges
- [Erdős #23 weighted odd K4 two-edge seam](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/05-knowledge/results/gauss_erdos23_weighted_odd_k4_two_edge_seam_20261211.md)
- [eight-plane antipodal K4 reciprocity face read](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/research/eight-plane-antipodal-k4-reciprocity-face-read.md)
- [Mondrian two-terminal module Schur and area Jacobian](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/research/mondrian-two-terminal-module-schur-and-area-jacobian.md)
The earlier weighted odd K4 uses a different rail subdivision of a tetrahedron; here the complementary paths force exactly the three odd holes. The eight-plane antipodal K4 is another literal four-branch geometry with hidden incidences. The Mondrian two-terminal Schur construction motivates the distinguished BE port: contracting it retains an indispensable second Tutte polynomial. None implies an unrestricted tournament or prime conjecture.
