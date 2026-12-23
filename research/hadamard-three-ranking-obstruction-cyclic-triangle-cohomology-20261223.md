# Eight-site three-ranking obstruction reduced to one cohomology bit

Circular pass 68, directory 000007. Implementation/verification methods excluded. Independent tournament graph certificate continuing the unit-margin threshold.

A rainbow coloring of the cyclic triangles by three edge colors is a nowhere-zero F_2² edge labelling whose sum is zero on every directed triangle: the three nonzero field vectors add to zero, and conversely a zero sum of three nonzero vectors forces them all distinct. Let Z be the binary cycle space of K_n and R the subspace spanned by directed triangle boundaries. Put h=dim Z−dim R. The admissible scalar labels are R^perp; modulo cuts Z^perp they have precisely h nontrivial coordinates. A vector label can therefore be expressed as
```
a_ij = p_i+p_j + sum_{s=1}^h λ_s g_s(ij),
p_i, λ_s in F_2²,
```
where g_s are a chosen scalar basis of the quotient. This is linear algebra, independent of the transitive-triangle long-edge condition; any unit-margin three-ranking tournament must first pass this weaker rainbow test.

**Sharp one-extra-bit criterion.** If h=0, nowhere-zero labels require every vertex potential distinct, so n<=4. If h=1 and n>4, λ must be nonzero. Divide potentials by its one-dimensional span, producing a binary vertex partition. Inside either part every edge label belongs to that single line and hence must be λ, so no cyclic triangle can be monochromatic in the partition (three copies of λ do not sum to zero). More precisely let g be the noncut generator. A part can be labelled consistently iff g restricted there is switching-equivalent to the all-one edge label: every triangle inside the part has g-sum one. This follows because within one coset of span λ the two possible potentials differ by λ; the edge condition becomes g_ij=1+b_i+b_j. On a complete graph the latter is equivalent to the triangle condition, by choosing a root and recovering b from incident equations. The two parts can then be placed in different cosets of span λ: all cross edges are automatically nonzero. Thus h=1 admits a rainbow labeling iff there exists a two-part split on which every within-part g-triangle sum is one. In particular a tournament not partitionable into two transitive subtournaments is impossible when h<=1.

**Apply to the eight-site mask 90129238** from the earlier three-ranking census. Its 20 cyclic triangles (notation abc) are
```
012 015 017 024 026 034 036 067 123 135
136 145 147 237 245 256 347 357 467 567.
```
Their incidence rank is exactly 20, cycle space dimension 21. Root-normalize at 0 (set all root edge labels zero). Gaussian elimination with high-column pivots in lex order gives all 20 nonroot edge columns except 14 as pivots. One explicit noncut null generator, with root edges zero, has ones
```
14 25 27 37 45 46 47 56 57.
```
The list of triangles and indicated pivot rule are a finite checkable rank certificate. A second simple certificate: there are no transitive 5-sets and the transitive 4-sets are exactly the following, each accompanied by a directed triangle in its complement:
```
0235 : 147
0146 : 237
1246 : 357
2346 : 015
0456 : 123
3456 : 012
0257 : 136
1257 : 034
0457 : 123
1267 : 034
```
This proves no two-part transitive partition (every part would have size four; a part larger than four would contain a transitive 5-set). The list can be replayed merely by checking each 4- or 5-subset against the twenty triangles. Hence h=1 and dichromatic number>2, ruling out rainbow edge labels before testing ANY of the transitive-triangle constraints. This replaces the earlier 13-node full coloring recursion by a rank plus small partition certificate.

At h>=2 the quotient can carry two independent F_2² directions and the two-part argument no longer applies; the higher cohomology mark then genuinely changes the coloring capacity. This explains the relevance of the rank at this particular first obstruction, rather than equating all nontransitive graphs.

Archive: cube Hodge shear and tournament circulation, Catalan cycle decoder and dissociated support, critical color polytope with named seam. The result is a finite cohomological certificate connecting cyclic triangle edge colors to actual tournament majority rankings, with no cryptographic proof-verification analysis.
