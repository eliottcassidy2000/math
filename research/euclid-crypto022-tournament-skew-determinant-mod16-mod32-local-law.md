# Skew tournament determinants mod16 and mod32: diamonds, crossings, paths (rotation 48/223)
[000022 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000022-io-from-lpn) motivates only abstract parity invariants. Standalone skew tournament arithmetic; no obfuscation, cryptographic mechanism, or security analysis.

Let S be skew sign adjacency of a labeled tournament on even n, with transitive reference S_ij=+1 for i<j. Let F be set of backward/flipped edges; x_e bits. Use ε_e=(-1)^(i+j+1) for endpoints indexed 1..n. Call a four-vertex tournament a diamond if directed triangle plus a source or sink. All even-order skew determinants are odd squares (every perfect matching count odd), hence ≡1 mod8. Sharper:
 det S ≡1+8·(# induced diamonds) mod16.
For any n (odd or even), c_(2k)=sum of all principal determinants of size2k, the coefficients of det(I+tS), obey
 c_(2k) ≡ C(n,2k)+8 C(n−4,2k−4)·D(T) mod16
(negative lower binomial index gives zero). Thus entire skew characteristic polynomial modulo16 sees only n and ONE extra bit, diamond parity.

## Exact next level mod32
Matching expansion of Pf S about the all-forward reference gives
 Pf S=Σ_m (-2)^m S_m,
 S_0=1, S_m signed sum of m-edge disjoint flipped matchings; leftover reference Pfaffian is1 (recursion). S_1=Σ ε_e x_e, S_2 on disjoint e,f has sign ε_e ε_f times (−1)^(their endpoints interleave). To verify sign multiply pair-removal signs: for each pair, removal of endpoints of the other pair changes index parity iff exactly one removed endpoint lies between them. Then square mod32:
 (det S−1)/8 ≡(S_1²−S_1)/2+3 S_2−2(S_1S_2+S_3) mod4.
Expanding in Boolean x_e gives exact anchored formula
 (det S−1)/8 ≡
 Σ_(e∈F)(1−ε_e)/2
 +Σ_(unordered distinct incident e,f in F) ε_e ε_f
 +2·# crossing disjoint pairs in F
 +2·# three-edge simple undirected paths in F
 mod4.
Derivation: disjoint quadratic coefficient ε_eε_f+3ε_ef vanishes mod4 for noncrossing and equals2 for crossing. Incident pair coefficient ε_eε_f remains. Cubic term counts a triple's disjoint pairs plus indicator that all three edges disjoint, modulo2; three disjoint cancels, two disjoint pairs cancels, none zero. Exactly one disjoint pair is exactly a 3-edge path. Repeated edge terms in S_1S_2 occur twice and vanish. This uses the marked displayed order; the resulting determinant is invariant under relabeling, while individual crossing counts are not.

## Recover invariant mod16 diamond parity
Reduce above formula mod2: linear coefficient is [i+j even]; quadratic is incident pairs. For 4 vertices Pfaffian is ±1 or ±3; direct four-type check det9 iff diamond. Sum that same mod2 formula over all four-subsets of even n. Any incident pair lies in n−3 quadruples, odd. For single edge i<j the number of quadruples in which its endpoints have equal *local* position parity is (j−i−1)(n−2−(j−i−1)); mod2 equals [i+j even]. Therefore global defect equals diamond parity, no reference-order dependence. Sum over all principal even subsets to obtain announced coefficient formula by double counting each diamond.

Exact checks: 137356 principal characteristic coefficient congruences for exhaustive tournaments n≤6 and 200 samples n7,8,10; 33434 independent full skew determinant mod32 comparisons for exhaustive even n≤6 and 300 samples n8,10. All via recursive Pfaffians, no matrix determinant numerical approximation.

Three archive roots:
[Self-converse paired skew Gram Pfaffian bits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/self-converse-paired-skew-gram-and-pfaffian-bits.md): special converse decomposition, our formula requires no converse symmetry.
[Tied switches / principal minors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/tied-pfaffian-characteristic-polynomial.md): joint polynomial observer loses nonprincipal data; here first nontrivial 2-adic coefficient bit collapses even further to diamond parity.
[Rule90 tetrahedral mixed determinant bit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-tetrahedral-mixed-bit-pfaffian.md): determinant1 vs9 becomes the primitive diamond read on every four-subset, not just one rooted tetrahedron.
Peer [integral switch quotient torsion](https://github.com/eliottcassidy2000/math/commit/962198c00716a581e7f3960f6cbcd6c1238aeb1d) has only one binary local layer; here the next skew determinant bit at32 retains crossings and three-edge paths. This is a finite arithmetic invariant, not abs-shtuka or Chan–Pak path-count reconstruction.
