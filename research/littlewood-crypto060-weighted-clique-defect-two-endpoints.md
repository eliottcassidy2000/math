# 060: Uniform weighted clique Gram defects: two exact extremal endpoints

Scope: [000060-quantum-decoding-search-to-decision](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000060-quantum-decoding-search-to-decision) is cryptographic; manifest only inspected. Independent tournament spectral theorem extending [058](https://github.com/eliottcassidy2000/math/commit/8f5350d6a8d7cd8669ec8b8cb6391524ad17e65a), a subcase of [the maximum-diamond conjecture](https://arxiv.org/abs/1906.04672).

Let n=4t+1≥5 and canonical Gram G=(n−2)I+J−4H. Suppose H is a disjoint union of cliques all with the SAME nonzero integer edge weight w, singleton components allowed. Then a necessary condition for realization by an actual tournament is w>0, w|t, exactly 4w components with sizes h,...,h,h+1 (h=t/w). Its defect budget is exactly
e(H)=t(2w−1)(2t−2w+1) ≥ t(2t−1).
Equality holds iff w=1 or w=t. Therefore the maximum-diamond conjecture holds throughout this entire weighted family. The two extremal endpoints are four nearly equal unweighted cliques, and ONE edge of weight t plus n−2 isolated vertices.

## Proof
If w<0, M=(n−2)I−4H is positive on every component constant vector and G restricted there is positive; on nonconstant component vectors G=(n−2+4w)I, nonzero since n−2 ≡3 mod4. Either this is positive (no kernel) or negative (not Gram). Thus impossible. If w=0 the full Gram is positive definite, also impossible.

For w>0 put N=n−2+4w. On component-orthogonal subspaces G=N I. On orthonormal component-constant frame G=D+vv^T with d_i=N−4w h_i, v_i=√h_i. Each d_i is nonzero. Exactly as in 058, distinct secular roots strictly interlace distinct poles and are simple; every positive eigenvalue of a skew Gram has even multiplicity and zero is simple. Hence there are exactly two distinct component sizes and the secular roots are 0,N. Root N forces Σ h_i/(N−d_i)=k/(4w)=1, k=4w. At most one d_i can be negative by positive semidefiniteness, so one component large L and all others equal h. Singularity gives Σ_i 1/d_i=0, hence d_h+(k−1)d_L=0, equivalently N=(k−1)L+h. But n=L+(k−1)h and N−n=k−2, forcing L−h=1, n=kh+1, so w|t.

Each off-diagonal H edge of weight w contributes 2w²−w. Summing clique sizes gives (2w²−w)[k C(h,2)+h]=t(2w−1)(2t−2w+1). The quadratic in w is concave on [1,t], with equal endpoint values t(2t−1); strict unless w=1 or t. This proves the claimed inequality and equality characterization IN THIS FAMILY.

## The compressed endpoint has a simple construction
Start with a skew conference tournament of order n−1=4t. Duplicate a named vertex, giving its clone exactly opposite orientations to every other old vertex, and choose the edge between the pair arbitrarily. Among the enlarged tournament's columns, every off-diagonal Gram magnitude is1 except the original/clone pair, whose dot product is −(n−2). Proof: original Gram offdiagonals vanish; adding one row adds a single sign to old-column dots, and clone/old-column dots are opposite the former root dot except the one shared internal pair contribution. For the original/clone pair all n−2 third-vertex contributions are -1. Canonical uniform degree parity forces magnitude1 entries to +1 and the magnitude n−2=4t−1 entry to −(4t−1), since all off-diagonals ≡1 mod4. Thus its H consists of one weight-t edge. This proves attainability of the compressed endpoint whenever conference order n−1 exists, independent of the four-clique construction from conference n+3. n9 example is the single Gram7 class in 050.

At n17, divisors w∈{1,2,4} give costs28,60,28 (all nonimproving); at n13 w∈{1,3} give cost15 at each endpoint. This is an exact compression vs expansion duality of the same optimal scalar energy, not a complete classification of all optimal tournaments.

## Dictionary
The user's tetrahedral four-block split and prior 1,1,1,5 tilings acquire a second extremal endpoint: collapse all defect into one weighted pair, without changing the global diamond count. Three roots: staircase simplex axis, degree2 odd-cycle vs degree3 Moore motif, signed CRT rank-one gluing. The peer's named partner-vs-total discrepancy is directly relevant: equal optimum energy can live in radically different physical defect geometry. The general maximum-diamond conjecture and n17 case remain open.
