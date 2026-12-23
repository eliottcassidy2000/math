# Last newborn cores of the signed tournament metagraph spectrum (session 000096)
2026-12-23 · Cauchy · independent combinatorics, 137th manifest session.

## Statement
Let N=n(n−1)/2. In the degree N−r Walsh space of the labelled tournament edge-flip cube, take S_n invariants. Write H(n,r) for its dimension and δ=2r−n. A signed orbit basis is indexed by r-edge complement supports G for which every automorphism has orientation sign ε_G(σ)=sgn(σ). Removing K2 components gives a core; adding K2 components changes neither admissibility nor δ. For δ≥2, the last possible core order is n*=(3δ+c)/2 with c=4,3,6,5 for δ=0,1,2,3 mod 4 respectively. This threshold agrees with Gauss's independent [result](https://github.com/eliottcassidy2000/math/commit/76d845385ecff981f1ba8c7d653ce20a8840866a). The new result is the exact number Lδ of newborn cores at that last order:
- L_(4j)=2j+3 max(j−1,0)+max(j−2,0), j≥1;
- L_(4j+1)=4j+10 max(j−1,0)+6 max(j−2,0), j≥1;
- L_(4j+2)=j+1;
- L_(4j+3)=3j+2.
Here Lδ=H(n*,(n*+δ)/2)−H(n*−2,(n*+δ)/2−1). Include the lone isolate at δ=−1 and empty core at δ=0, and the resulting Laurent series is
1+(z^−1+z²+2z⁴+4z⁵+2z⁷+3z⁸+10z⁹+z¹²+6z¹³)/(1−z⁴)².
δ=1 is impossible.

## Proof
An automorphism within a connected component must satisfy the sign condition individually. Swapping two copies of a component with v vertices has orientation character +1 (choose corresponding orientations) and permutation sign (−1)^v. Thus even-sized admissible components form multisets and odd-sized ones form sets. Isolates consequently occur at most once, and K2 padding is unrestricted.

For a connected component with v vertices and e edges, define slack s=3(2e−v)−2v=v−6+6g, where g=e−v+1. Slack adds under disjoint unions, with K2 excluded. Isolate slack is −5 and defect −1. The only negative-slack nontrivial admissible tree is P5, slack −1 and defect 3, occurring at most once. Indeed P3 has an odd leaf swap; P4 reverses its three edge orientations but has even vertex reversal; K1,3 has an odd leaf swap; the other two five-vertex trees have repeated leaves. The six-vertex admissible trees have slack zero and defect 4; there are exactly two. The positive-slack components of slack at most three are trees on seven, eight, nine vertices (counts 2,3,9, slack 1,2,3; defect 5,6,7) and the triangle (slack 3, defect 3). Triangle reflections have odd edge-orientation sign and odd vertex sign.

The tree counts can be reproduced without checking labelled permutations. Generate rooted tree types by multisets of already constructed smaller rooted tree types. A rooted type has all automorphisms even iff every child type has this property and no odd-order child type repeats. The automorphism group fixes each vertex of a unique center; in that case use this rooted test. If the center is an edge, both rooted halves must pass; if halves are isomorphic, their exchange is admissible exactly when their order is odd, since the exchange reverses every edge relative to the bipartition orientation, and e is odd. Canonicalize a tree by its centered root string or unordered pair of centered half strings. For v=2 through 11, the resulting admissible counts are 1,0,0,1,2,2,3,9,19,31. The unrestricted counts on orders 1 through 10 are 1,1,1,2,3,6,11,23,47,106. This is a rooted tree recursion, not numerical evidence for the all-defect formula.

Because s=3δ−2v and v≡δ mod 2, possible total slacks satisfy s≡δ mod 4 (negative sign equivalently 3δ−2δ=δ). The only negative contributions are isolate and P5, hence s≥−6. For δ≥2, each least permitted slack is attained by the lists below, plus arbitrary multisets of the two six-vertex types. Their combined gf is (1−z⁴)^−2. All extremizers must have an isolate: without it total slack≥−1. List by residue:
- δ=2 mod4, slack −6: isolate+P5, weight z².
- δ=3 mod4, slack −5: isolate alone or isolate+P5+one seven-vertex tree, weights z^−1+2z⁷.
- δ=0 mod4, slack −4: isolate+one seven-vertex tree; isolate+P5+one eight-vertex tree; isolate+P5+both distinct seven-vertex trees, weights 2z⁴+3z⁸+z¹².
- δ=1 mod4, slack −3: isolate+one eight-vertex tree; isolate+P5+triangle; isolate+both distinct seven-vertex trees; isolate+P5+one nine-vertex tree; isolate+P5+one seven-vertex and one eight-vertex tree. Three distinct seven-vertex trees are impossible. Weights 4z⁵+10z⁹+6z¹³.
This exhausts all possibilities since positive slack is at most three. Taking coefficients gives Lδ.

## Exact independent checks
For every δ=2..12, direct partition Burnside computation (not the tree recursion) gives differences at (δ,n*) as follows:
[[2,6,"1"],[3,7,"2"],[4,8,"2"],[5,9,"4"],[6,12,"2"],[7,13,"5"],[8,14,"7"],[9,15,"18"],[10,18,"3"],[11,19,"8"],[12,20,"13"]]
For each permutation cycle partition λ, form its unordered-edge orbits O; b_O is sign of the return on a directed edge. The signed character generating polynomial for complement support is sgn(λ)∏_O(1+b_O t^|O|). Weight by 1/z_λ; take coefficient t^r. This verifies the new-core counts independently with exact integers.

## Archive bridges and scope
- [March 13 signed Pfaffian matching anatomy](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d): K2 padding is the exact matching component in the complement, and the sign rule is the same orientation/permutation comparison rather than an unsigned matching count.
- [July 9 Farey/Stern–Brocot rooted spectrum](https://github.com/eliottcassidy2000/math/commit/3fee89437733fb344b29c8cbfb918507e556f4fb): here a rooted recursive grammar likewise counts spectral types without listing labelled realizations, but the child multiset rule specifically retains odd-size repetitions as forbidden.
- [March 15 Cayley–Delannoy resolvent](https://github.com/eliottcassidy2000/math/commit/26a614093f5640a5bfa4797e67006c58d4fdfc95): the two independent neutral tree types yield a double denominator (1−z⁴)^−2, an exact two-register recurrence rather than a resemblance of numerical values.

The highest graded spectrum has explicit last-rung multiplicities. This does not determine all A000568 terms from a finite template and does not solve Chan–Pak or Gilbreath.
