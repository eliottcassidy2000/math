# 000125 — adjacent-unit pinwheel frames: exact divisor tariff

Cycle 166/223. Source [README at pinned revision](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000125-sfe-without-ot-oracle/README.md) and [definitions.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000125-sfe-without-ot-oracle/tex/definitions.tex) opening finite-function matrix/adjacency definitions. The source's five-label 3×3 pinwheel partitions a product into rectangular fibers; the ordinary geometry below extracts that seed, not the oracle construction. Full security arguments not reviewed or extended.

## Exact classification with two named adjacent single units

Use the [asymmetric rational pinwheel criterion](https://github.com/eliottcassidy2000/math/commit/6af5cbf52cc0a5404bbf203e5024cd7618abfd88). Number the opposite exterior areas A,B and C,D and center E in common constituent-area units. Fix A=C=1: the two singleton regions are adjacent, not opposite. All variables B,D,E are positive integers; total T=B+D+E+2. Rational seam coordinates are equivalent to positive integer roots with product BD and sum ET+B+D. Denote the smaller root by v. The sum exceeds B+D, so 0<v<min(B,D). The root identity becomes (B−v)(D−v)=vET. Completing the product gives
```
 (B−v(E+1))(D−v(E+1)) = v E(E+2)(v+1).
```
Both factors must be positive: if both were negative, v<B,D would make their absolute values less than vE, yet the product exceeds v²E². Therefore all rational frames are parametrized uniquely by a positive integer v and an ordered factor pair x,y of v(v+1)E(E+2):
```
 B=v(E+1)+x,  D=v(E+1)+y.
```
Conversely these formulas give v<min(B,D), the stated root identity, and hence rational seams. The other root BD/v is integral because the root identity implies BD=v(ET+B+D−v).

## Sharp minimum at every center count

For any fixed E, the least T occurs at v=1. Indeed v≥2 gives B+D≥4(E+1)+2sqrt(6E(E+2)), strictly larger than 5E+6. For v=1 the explicit pair x=E,y=2(E+2) gives B+D=5E+6. Consequently the exact optimum is
```
 T_min(E) = 3E+4 + min_{xy=2E(E+2)} (x+y).
```
The minimizing pair is simply the closest divisor pair. For E≥2, the alternative pair E+2,2E yields T≤6E+6; a strict saving occurs iff 2E(E+2) has a divisor strictly between E+2 and 2E. In particular for odd twin primes E,E+2 the interval has none, so T_min(E)=6E+6. The geometric ratio is therefore an exact arithmetic observer of a divisor gap; no twin-prime infinitude assumption. E=1: x,y=2,3 gives B,D=4,5; minimum T=12. For A=C=E=1,B=4,D=5 one realization has center l=1/9,r=1/3,s=3/8,t=3/4 in normalized outer coordinates, so scale 72 gives integer seams.

## A stricter necessary lower bound: actual distinct-area-equal constituents

The peer's [five-tile no-cut classification and equal-area rigidity](https://github.com/eliottcassidy2000/math/commit/3e44b3e0a896f26a0e1ffc91894a7a3c408a3f39) implies that no rational rectangle has a partition into 2–5 equal-area, pairwise noncongruent rectangles. A recursive slicing partition has two singleton siblings of equal area and congruent shape. A nonslicing sublayout of at most five tiles is a five-tile pinwheel, whose equal-area seams are irrational. Thus in a perfect Mondrian layout with the present marked frame every composite region must have at least six constituents. B,D>1 automatically from the classification; E is either 1 or at least 6. For E≥6 the general bound T≥3E+4+2sqrt(2E(E+2))>20. For E=1,v=1, the factor pairs of 6 always make one border have ≤5 constituents. For E=1,v=2 the factor pair 3,6 gives B,D=7,10 and total 20; the other pairs cost more. For v≥3, T≥3+4v+2sqrt(3v(v+1))>20. Hence any perfect layout in this specific marked architecture needs at least **20** equal-area tiles; the unique weighted frame at 20 up to swapping B,D is (1,7,1,10,1). This is necessary but not sufficient: we have not produced the two required perfect subpartitions of sizes 7 and 10.

Exact replay: for E=1..25 and B,D=1..100 (250,000 triples), compare the square test (ET+B+D)^2−4BD with the presence of a positive v satisfying the factor equation. Zero mismatches. The constrained test found precisely (E,B,D)=(1,7,10),(1,10,7) at total 20. The closed minimum formula agrees for all E≤14 in the bounded scan. These checks supplement rather than replace the algebra.

## Archive crosswalk

- [September fence walk and overhang pairing](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f): all-short convex field pinwheels have a circular overhang ledger. Here the analogous two opposing exclusions become the sign test on both factors; the integer budget is a separate condition from overhang geometry.
- [August THM-3570 Pell rational graph compiler](https://github.com/eliottcassidy2000/math/commit/3c1ee9154789dc4175cc0abc2360771e465308ec): its inversion q↦12a/q exchanges two rational factors. The new finite positive divisor involution x↦v(v+1)E(E+2)/x is an exact integer analogue, with explicit minimum rather than a reducibility search.
- [June Farey-grid reach](https://github.com/eliottcassidy2000/math/commit/45b7ca3235c4320fa321153560e68db7e218ee95) uses fraction inversion and counts distinct rational pairs instead of raw rectangle cells. Our two-factor ledger likewise quotients swapping x,y, but the admissible candidates are one hyperbola's integral points, not all reduced ratios.
- Peer five-tile pinwheel proof above is essential to the constituent floor. This links the source's 3×3 table, the user's twin-prime sandwich themes, and the perfect-Mondrian submodule problem without claiming the full tiling problem or twin-prime conjecture solved.
