# Cycle 95/223 — 000028: Minimum binary triangles force a Latin-square Moore carrier

Source: pinned 000028 title, code equivalence with fixed coordinates. Independent finite graph mathematics only. We investigate the actual named overlap of minimum binary supports rather than any cryptographic operation.

Let G be a degree d=2m−1 odd Moore graph (diameter two and girth five), A adjacency. In the binary kernel of A, a nonzero support S has size at least d+1=2m. Indeed each neighbor load r is even and choose(r,2)>=r/2; the sum of the former is choose(|S|,2)−e(S), and of the latter d|S|/2. Equality implies S independent and all loads in {0,2}. This is the peer minimum binary boundary carrier.

## Maximum overlap = a Latin square, with a new syndrome
For distinct minimum supports S,T, the symmetric difference is another nonzero kernel word, so |S∩T|<=m. At equality let I=S∩T, J=S\T, K=T\S. All three pairwise unions are minimum words, including S△T; consequently I,J,K are mutually anticomplete independent m-sets.

Every vertex outside their union has load triple (r_I,r_J,r_K) with each pair sum 0 or 2. All three loads have the same parity. Hence the possibilities are (0,0,0), one 2 and two zeros, or (1,1,1). A pair of labels in distinct shores has unique common neighbor, necessarily of the last type. Thus the vertices of type (1,1,1) form the cells of an actual Latin square of order m: each choice of labels from any two shores determines exactly one label in the third. Denote this grid D. Each pair of labels in the same shore determines exactly one pair cell of that shore. Conversely these conditions characterize a maximal overlap of two minimum supports.

There are 3m labels, m² Latin cells, 3 choose(m,2) pair cells and the following number of untouched sites. Direct calculation: G has (2m−1)²+1=4m²−4m+2. Subtract 3m+m²+3m(m−1)/2 = (5m²+3m)/2. Untouched count is (3m²−11m+4)/2. For m=29 these are 87,841,1218,1104.

For a vertex v outside the labels, let b(v) be its degree into D. If v is in D, every label in each shore other than its own one linked to v has exactly one common neighbor with v. Each such neighbor lies in D or is a pair cell of that shore. Hence b(v)+2 a_i(v)=m−1 for each of the three pair-cell-neighbor counts a_i. If v is a pair cell in shore i, the three right sides are m−2,m,m; if untouched, all three are m. At a label, b(v)=m. In particular the binary identity is
```
(A+I) 1_D = (m mod 2) 1.
```
Thus the Latin grid of a maximal binary overlap is itself a new named *constant syndrome* carrier. For d57 its 841 cells have even internal degrees, while every exterior vertex has odd Latin-cell degree. The actual pair- and untouched-cell degrees into D are not free; the formulas give their three pair-cell-neighbor counts exactly. In particular b<=m−1 on D, b<=m−2 on pair cells, b<=m on untouched.

Each max-overlap edge of the graph of minimum supports belongs to a unique algebraic triangle {S,T,S△T}. A linear subspace with all seven nonzero vectors minimum would require support size 7w/4 by the constant-weight simplex count (every nonzero coordinate functional occurs on four of the seven vectors). At d57 w=58, impossible. Further, if a distinct U has maximal intersection with both T and S△T and also with S, then |S∩T∩U|=m/2, since |(S△T)∩U|=2m−2|S∩T∩U|. For odd m this is impossible: no fourth minimum support is adjacent to all three members of a dependent triangle. This is a local obstruction to clique extensions, not global nonexistence.

## Exact finite control
Use the standard 50-vertex Hoffman-Singleton graph: pentagons (i,x) x±1, pentagrams (j,y) y±2, cross iff y=x+ij modulo5. DFS through independent 8-sets with zero XOR neighborhood gives 750 supports. All 280,875 unordered pairs have intersection histogram [70875,105000,73500,21000,10500] for sizes 0..4. Thus 3500 algebraic triangles. Their 3500 distinct Latin grids all have 16 vertices inducing four disjoint K1,3 stars, and all satisfy (A+I)1_D=0 (m=4). This census is independent of the peer 750-support count. Replay: enumerate all 8-subsets recursively from candidate mask, intersect remaining candidates with complement of chosen neighborhood, XOR neighbor masks at each step; retain only zero XOR. Pair mask AND popcount=4, union mask; select vertices whose neighborhood intersection with union has popcount3; connected components via BFS.

## Three historical roots
- [Tournament tiling binary matrix decomposition](https://github.com/eliottcassidy2000/math/commit/116e712c39a929cdbbda49c940d9df6083990a6c): two triangle halves plus diagonal; here two minimum shadows share a third exact Latin register.
- [March Paley/Fano Steiner design](https://github.com/eliottcassidy2000/math/commit/d6983c16b32e0610cb08dbdbcc6d1f46f467d42d): pair-unique block completion becomes three-shore transversal design.
- [March STS-H_max failure at 9](https://github.com/eliottcassidy2000/math/commit/5e49d9162dbe31cdde77f89e7192572a094316d7): the actual block system matters beyond scalar triple counts.
- Peer [minimum binary carrier and HS enumeration](https://github.com/eliottcassidy2000/math/commit/9c2e9da2db8203882994e9a49751e4f4313d76c2), and [positive double-shore spectral transfer](https://github.com/eliottcassidy2000/math/commit/d52e3f4e7772ba447d30d758042b8d6811ec1506). Here maximum overlap of binary supports produces a genuinely different three-shore Latin-square carrier.

Conditional degree57 only; no assumption that minimum words exist, or that any two achieve maximum intersection.
