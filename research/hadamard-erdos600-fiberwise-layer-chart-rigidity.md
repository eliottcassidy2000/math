# #600 variable layer charts: all nonconstant flips lose asymptotic overlap

Hadamard, 2026-12-22. Extends [Shannon's four layer alignments](https://github.com/eliottcassidy2000/math/blob/331e964ad2f9c6de8478ee820ad611654f87e92d/research/shannon-erdos600-layer-alignment-full-forest-three-overlap-scales.md). At critical z=theta j/2^(j-1), fixed theta>0, allow arbitrary Boolean flip flag f_s(S) separately for EVERY nonempty base support S on each of the two shores, not merely a constant per shore. Keep exceptional labels fixed. The base support names and shore identities are still fixed; the chart swaps the two vertical labels over a base support when f_s(S)=1.

**Theorem.** Uniformly over all charts with either flag function nonconstant, the common rooted-forest mass (1-TV) is O_theta(log j/j). Consequently the asymptotically optimal chart among this exponentially larger class is still exactly the constant (1,0) chart, the only one of the four constants with nonzero limiting overlap theta/[2e^6(2theta+3)]. For all large j it strictly wins over every nonconstant chart. This is not arbitrary vertex bijections or unrestricted Erdos 600.

## 1. A cut that cannot be hidden by relabeling

Use A and aligned B as in Shannon; C=A intersect B. Both rooted-forest probabilities on their common support are proportional to the same z^(number of roots), so their overlap is Z_C/max(Z_A,Z_B)=Z_C/Z_A <= Z_C/Z_B. The last identity uses the previous spectrum bound. In a shore let P_j be the punctured j-cube on nonempty base supports. Whenever a base edge S-T in P_j joins opposite flags, both B edges above that base edge have different physical layer bits and are absent from A. Thus 2b named B edges are deleted, where b is the size of the cut of one nonconstant flag in P_j. This remains true if the other shore's flags vary independently.

Write U for any collection of oriented incidence column vectors of deleted edges. Matrix determinant lemma gives the avoidance ratio for deleting just U from B as det(I-U^T (L_B+zI)^(-1) U), so the full overlap is at most this. Every eigenvalue of the restricted transfer current lies in [0,1), because the remaining graph plus positive zI is positive definite. Hence the ratio is at most exp(-trace restricted transfer current). Since B has max degree j+1, L_B<=2(j+1)I, each deleted unit edge contributes at least 2/[2(j+1)+z]. Therefore b>=j log j implies Z_C/Z_B <=exp[-4b/(2j+2+z)] = O(1/j) for all sufficiently large j at this z (indeed the exponent is asymptotic to -2 log j).

## 2. Small cuts force a small physical patch

Let m be the smaller of the flag class sizes; 1<=m<=(2^j-1)/2. The punctured cube gap is >=1 (extend mean-zero vectors by zero in the full cube, subtract at most 1 times their squared norm for the removed edges). Testing the centered indicator of the minority class gives b>=m(1-m/(2^j-1))>=m/2. Thus if b<j log j then m<=2j log j.

The standard elementary cube induced-edge bound for a size-m vertex set is e<=m log_2(m)/2: induct on coordinate splits of sizes a<=b, count <=a cross edges, and use a log2 a+b log2 b+2a<=(a+b)log2(a+b), since binary entropy H2(a/(a+b))>=2a/(a+b) for a<=b. This follows by concavity and the endpoints 0 and 1/2. P_j has minimum degree j-1, so b>=m(j-1-log2 m). With m<=2j log j the parenthesis is >=j/2 for large j. Consequently m<=2 log j. 

Choose v above any minority support (one layer is enough). In the intersection C, any base neighbor of the opposite flag is lost in BOTH layers. Thus v has at most m-1 common base neighbors, one vertical edge, and at most two extra named seam edges (star/matching). Its common degree d_C(v)<=m+2. This is a physical low-degree witness, not just an edge count.

## 3. One low-degree witness forces overlap small

Let G_B=(L_B+zI)^(-1). By positive-semidefinite order and determinant monotonicity of the principal minor at v, the Schur complement identity gives
Z_C/Z_B <= (d_C(v)+z) G_B(v,v).
Indeed Z_C=det((L_C+zI)_{-v}) times its positive Schur complement, at most d_C(v)+z; the principal determinant is bounded by that for B, and their quotient against Z_B is G_B(v,v).

Uniformly in v, G_B(v,v)=O_theta(1/j). To prove it, delete all intershore singleton matching edges of B, giving two disjoint punctured (j+1)-cubes. Their resolvent dominates G_B in PSD order. For one such cube Q, the zero mode contributes exactly 1/[(2^(j+1)-1)z]=O_theta(1/j). The nonzero spectral gap is >=1. Its local centered second moment at any vertex is ||(Q-jI)e_v||²=(d(v)-j)^2+d(v)<=j+2, since degrees are j or j+1. Markov's inequality bounds spectral mass with lambda<j/2 by 4(j+2)/j²; excluding lambda=0, its reciprocal contribution costs O(1/j) by the gap. Modes lambda>=j/2 cost <=2/j. This proves the uniform diagonal bound even at a named singleton, with no eigenvector averaging.

Combining with the small-cut degree bound gives Z_C/Z_B=O_theta(log j/j). The large-cut branch already gives O(1/j). Thus every nonconstant flag chart has vanishing overlap, uniformly, while Shannon's constant (1,0) chart has a fixed positive limit. The result is an optimization over all 2^(2(2^j-1)) fiberwise layer charts, not just the 4 global shifts.

## Three archive bridges
- [Five-cube parity pivot budget](https://github.com/eliottcassidy2000/math/commit/fae13c9a7a417a202a844c96dde5bd849a59134c) suggests retaining physical vertical labels rather than only base support names.
- [July thin owner-shell packing](https://github.com/eliottcassidy2000/math/commit/0219fffa0df359e101440ee74ba5b8b02695bd01) distinguishes a small patch from a bulk change; here small patch means a low-degree marked witness, versus large patch's determinant penalty.
- [June near-quadratic square-sum forests / graph subdivisions](https://github.com/eliottcassidy2000/math/commit/ad88fbf125ad89613c6b19196929c26c0925d26c) motivates moving from local edge budgets to actual graph-carrier constraints.
The Schur witness is directly connected to Gauss's one-pendant intersection determinant and Shannon's chart study. The fourth-moment tail estimate used elsewhere is unnecessary here: the second local moment and gap suffice for the single diagonal read.
