# Cyclic 36/223 — 000001: threshold-bank exchange quotient and arbitrary Smith torsion
Source: [threshold ML-DSA README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000001-threshold-ml-dsa/README.md). Read opening design overview and threshold scope only. Motivated by named subsets and multiple threshold qualifications; no analysis of signature construction, rejection mechanisms or attacks follows.

## Exchange-quotient theorem
On finite ground set E of n coordinates let M_1,...,M_s be matroids (partition matroids suffice for examples). Form the integer matrix A with rows equal to incidence vectors of all bases of the matroids. Make an undirected graph on E with edge ij iff some family has bases differing only by replacing i with j. Let its connected components C_1,...,C_c include isolated vertices. Every base of M_h has the same component-count vector b_h in Z^c, because basis exchange connects its bases. Let B have rows b_h.

Then Z^n / rowspan_Z(A) is isomorphic to Z^c / rowspan_Z(B). Over any field, rank A=n-c+rank B. More precisely the Smith diagonal of A consists of n-c unit factors followed by the nonzero Smith factors of B, with remaining columns free.

Proof: every edge supplies e_i-e_j as an actual row difference. Spanning trees show their integer span is precisely the direct summand K of vectors with component sums zero. Project pi onto component sums. Each original basis row projects to b_h, and every row differing within a component is already in K. Hence rowspan(A)=pi^{-1}(rowspan(B)). The exact split sequence for K gives the Smith assertion. This works over integers before reduction and handles loops and coloops as singleton exchange components.

## New consequence: individually primitive banks can have arbitrarily large joint torsion
Take two disjoint blocks, each of size q+2, q>=2. Bank I uses exactly (1,1) elements from the two blocks. Bank II exactly (1,q+1). Both exchange graphs have the two full blocks as components, and each individual integer row lattice is saturated: its reduced row has gcd 1. Their combined count matrix [[1,1],[1,q+1]] has determinant q and Smith factors 1,q. Thus the union is *not* saturated and its rank drops by one in each field of characteristic dividing q. Every q occurs. More generally every finite nonnegative integer count matrix with at least one positive entry per column can be realized: choose independent blocks larger than the maximum entry of each column, use the prescribed count per bank, then every block is connected in the union exchange graph. Smith torsion of the resulting bank is exactly the original count-matrix torsion. Zero columns can be singleton loops.

This is a precise counterweight to the tempting assumption that combining individually integral threshold charts never introduces a new obstruction. It is a mathematical row-lattice phenomenon, not a statement about failure of any cryptographic threshold scheme.

## Finite replay
1,500 deterministic pseudorandom collections of 1--4 partition matroids on 2--8 coordinates, enumerating all their subset bases (13,232 rows). Build actual union exchange components using partial blocks, compress one count row per bank, compare rank over F_2,F_3,F_5,F_7,F_11. All 7,500 comparisons agree. Integer statement follows from spanning trees, rather than finite extrapolation.

## Cross-session roots
- [March 14 game/matroid (2,3) tournament](https://github.com/eliottcassidy2000/math/blob/3c639e769b7b214031254df57334d314f0e5052c/04-computation/game_matroid_23.py): local exchange moves retain marked pair relations.
- [Fibonacci quasicrystal matroid](https://github.com/eliottcassidy2000/math/blob/3c639e769b7b214031254df57334d314f0e5052c/04-computation/matroid_fibonacci_88.py): collapse each exchange-connected tile block to its occupancy numeral.
- [Gilbreath shortest depth-2/4 bridge partitions](https://github.com/eliottcassidy2000/math/blob/3c639e769b7b214031254df57334d314f0e5052c/research/gilbreath-optimal-two-four-bridge-partition-matroids.md): legal minimal bridge banks can have independent block capacities; joint charts must check the integer count quotient rather than assume saturation.
Compare Gauss's chronological p-adic pulse charts: arbitrary local profiles do not by themselves imply a shared integral frame, and this gives a transparent discrete model of precisely where the missing torsion can reside.
