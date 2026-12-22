# All-wheel integer returns: an exact delayed rank-one corridor at 88 pulses

2026-12-22. Extension of [Hadamard's 88-state carrier](https://github.com/eliottcassidy2000/math/blob/f9ea73def9df195cf4238c67d27d120d6d8f40e7/research/hadamard-gilbreath-all-wheel-integer-return-88state-exact-series.md): a strict extension preserving every old marked return and the actual rest (49,49). The claim is unconditional for the all-prime-admissible signed integer-return language. It does not imply that these words occur as literal consecutive-prime second differences.

## 1. Explicit all-wheel carrier

The expanded support C consists of the old 34 positions plus a rightward excursion:
```
4,5,7,10,14,17,19,20,25,32,38,43,47,49,50,52,53,55,59,64,68,70,73,77,80,82,83,85,88,92,94,95,97,98,104,115,127,140,154,169,185,202,218,235,253,272,290,307,325,344,362,379,395,410,424,437,449,460,470,479,487,494,500,505,509,512,514,515
```
There are 68 positions. For each odd prime ≤68 a missing residue is respectively
```
(3,0),(5,1),(7,2),(11,1),(13,9),(17,6),(19,8),(23,21),(29,13),
(31,0),(37,2),(41,24),(43,1),(47,11),(53,1),(59,1),(61,0),(67,0).
```
No larger prime can be filled by 68 points. The explicit support was found by retaining all old sites, expanding the window, and cutting entire filled residue classes absent from the old support, scoring only the component of the marked hub. The proof uses the explicit points, not the search heuristic.

Build the complete ordered pair graph on this support with transitions (a,b)→(b,2b−a±1). Forward and backward reachability from h=(49,49) gives exactly 162 states, with the old 88 retained. For the old and new graphs, Collatz–Wielandt using v=(I+A)^4000·1 certifies:
```
old: 1.218587636183 ≤ ρ ≤ 1.218587636184
new: 1.218587638849 ≤ ρ ≤ 1.218587638850
```
The tiny but strictly positive change is rigorously resolved using integer ratios, not floating spectral fits.

## 2. Rank-one seam decomposition

There are just two old/new directed edges: out of u=(70,77) to (77,85), and back from (85,77) to v=(77,70). Every new state has exactly one outgoing transition within the marked SCC except w=(515,514), which has two. From u to w is a deterministic 38-step corridor; from w to v is a deterministic 36-step corridor; the other branch makes the literal length-four cycle
```
(515,514)→(514,514)→(514,515)→(515,515)→(515,514).
```
Thus the entire new subsystem is a rank-one delayed transition u→v with generating function g(z)=z^74/(1−z^4), where z counts signed pulses. This is a physical decomposition of the full marked SCC.

Let old path resolvents be R_ab(z)=Σ_n (A_old^n)_(a,b) z^n. Every new return is an old return or a sequence with one or more new corridor traversals, separated by arbitrary old v→u paths. Therefore exactly
```
R_new,hh = R_old,hh + g R_hu R_vh/(1−g R_vu).
```
This is the actual Sherman–Morrison rank-one seam identity; no probabilistic independence is assumed. In particular, the new Perron pole is the unique positive z before the old pole satisfying g(z)R_vu(z)=1: the left side is strictly increasing, starts zero and diverges as z approaches the old positive pole in this irreducible graph.

The first old approaches h→u and v→h take seven steps; reflection interchanges them. Old v→u paths start at length14. Let y=z^4 and write R_hu=R_vh=z^7 A(y), R_vu=z^14 B(y), R_old,hh=R(y). Then
```
R_new(y) = R(y) + y^22 A(y)^2/(1−y−y^22 B(y)).
```
In particular the first new marked return occurs at exactly 88 pulses and is unique. The 36-step left seam Hadamard found is retained; the new right seam is invisible until length88. Additional marked returns at pulses 88,92,96,100,104,108,112,116,120,124,128 are 1,3,8,20,48,112,258,590,1340,3028,6816.

## 3. Exact rational polynomials and replay

Ascending coefficient lists, old common denominator Q:
```
Q=1,-6,13,-12,2,8,-10,4,2,-6,4,-3,2,-2,0,1,-2,1
A numerator=1,-5,9,-7,0,6,-5,1,1,-1
B numerator=1,-5,9,-7,0,7,-10,10,-6,0,3,-3,1
R numerator=1,-5,9,-7,0,6,-5,0,4,-3,0,0,1,-1,0,1,-1
new numerator=1,-5,9,-7,0,6,-5,0,4,-3,0,0,1,-1,0,1,-1,0,0,0,0,0,0,0,0,0,0,-1,3,-2,0,1,-1
new denominator=1,-6,13,-12,2,8,-10,4,2,-6,4,-3,2,-2,0,1,-2,1,0,0,0,0,-1,4,-5,2,2,-5,5,-5,1,1,-2,1
```
The last denominator has degree34. It equals Q−y^22 B_num/(1−y) because B_num has the factor 1−y. All path rational functions were found by modular Berlekamp–Massey and certified by integer convolutions with more than the state dimension consecutive zeros; Cayley–Hamilton then proves every later zero. The direct 162-state count and corridor formula agree through 220 terms.

[Complete independent replay](https://github.com/eliottcassidy2000/math/blob/27f2e46621041344efd9d4a5f6581034923d0951/research/code/gauss-gilbreath-all-wheel-162state-delay-resolvent.js). Checks all prime omissions, exact SCC edges, corridor timing, integer Perron ratios, rational functions and all marked coefficients.

The more important gain than the numerical rate is the exact delayed-transition dictionary: a whole physical excursion with a tip cycle can be contracted to one *rational* edge while keeping the first hidden new return and the change in the Perron pole. This makes adding alternative branches an exact combinatorial operation. No assertion of maximal possible rate.

## Three distinct archive routes

- [July first-return primitive charge-atom localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): the first new event is isolated before any composite recurrence.
- [March characteristic-polynomial / path-correlation hierarchy](https://github.com/eliottcassidy2000/math/commit/0df280b4bd4cfbb872615838317642f220b2144b): equal lower-order spectral counts can miss distinct physical gluing. Here agreement until pulse 88 has a direct explanation.
- [July Lucas–Pisano tripling clock and differing iteration law](https://github.com/eliottcassidy2000/math/commit/0c22e280cd34ff294301a020c5498273836a094c): retains the literal periodic clock separately from the underlying algebraic identity. Here the four-cycle is retained as a denominator rather than silently counted once.

The baseline height and prime-adjacency problems remain the arithmetic gate.
