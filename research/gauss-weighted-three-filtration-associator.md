# Exact weighted associator for three two-step filtrations

This extends [Heraclitus's exact binary associator](https://github.com/eliottcassidy2000/absolute-shtuka/blob/796b78139a2b1e3b7a0233578bf3a27824b81a0d/sources/heraclitus-project11-filtration-associator-and-common-midpoint-20261215.md) and [the two-filtration joint-rank law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md). Use the source's binary convolution on a finite-dimensional subspace lattice, where the left hull coincides with the raw staircase because the filters have finitely many values. Give the three high spaces A,B,C positive weights a≥b≥c>0, and low weight zero. Let G_X mean the bracketing that adds X last. Let D=AB+AC+BC (each juxtaposition here denotes intersection), and let δ be the common quotient dimension of the binary defect, e.g. dim[(C∩(A+B))/((C∩A)+(C∩B))].

**Exact result.** All differences are confined to δ independent planes with three different high lines. On each defect plane the grades of G_A are {a+c,b}; the grades of both G_B and G_C are {a,b+c}. Thus every bracketing has the same first moment, but the exact excess of the unnormalized second moment of G_A over either alternative is 2δc(a−b). The pair distances from the source's joint squared-grade read are
```
d²(G_A,G_B)=d²(G_A,G_C)=2δc²,
d²(G_B,G_C)=2δ max(0,b+c−a)².
```
The equally weighted associator becomes a tunable isosceles triangle: two bracketings actually coincide once a≥b+c. If a=b, every bracketing gives the same rank profile but the underlying three filters can still differ.

## Simultaneous block form

First split D into the triple intersection and three coordinate complements for the pair intersections. This sum is direct; the formula and proof already appear in the binary work. The images of A,B,C in V/D are pairwise disjoint, and A∩D=(A∩B)+(A∩C), with cyclic variants. For the first assertion, if a₀−b₀=x_AB+x_AC+x_BC then a₀−x_AB−x_AC=b₀+x_BC lies in A∩B. For the second, write a₀=x_AB+x_AC+x_BC and conclude x_BC lies in A as well.

Choose a basis of the defect in the image of C, its intersection with the sum of the images of A and B. Lift it to c_i∈C∩(A+B) and write c_i=a_i+b_i there. This lifting is always possible because D⊆A+B. The a_i,b_i project onto independent directions, giving δ planes disjoint from D, with the high lines a_i, b_i, c_i. In each projected high space choose a complement to the defect subspace in that high space. These three complements and the displayed planes form a direct sum: a relation puts its C-component in the C defect, and uniqueness of the decomposition into the disjoint A and B images then puts both A and B components in their own defect subspaces. Lift the three complements in A,B,C respectively, and finish with a complement to A+B+C in V. This gives the required block form before taking any weight sums. On the coordinate blocks every bracketing agrees, since degrees of a named basis vector simply add.

## Weighted planes and metric

On a plane let two distinct lines have positive high weights x≥y. Their convolution is full at weight y, has the x-line alone above y up to x, and goes to zero above x. In other words, the convolution has grades x,y. When adding the third line of weight z, that line and the x-line are a common adapted basis, so the resulting grades are x on the x-line and y+z on the third line. This also handles x=y, when the intermediate filter has a single grade and any basis is adapted.

For G_A the high line is A, of weight a+c, and the other grade is b. For both G_B and G_C, if a≥b+c the high line is A (or no distinguished line at equality); otherwise the high line is B or C respectively, of weight b+c. The displayed formulas now follow: same-line comparisons align high with high, and distinct-line comparisons align high with low, because the two distinct high lines form a common pair-adapted basis. Sum over the δ planes. The second-moment difference per plane is (a+c)²+b²−a²−(b+c)²=2c(a−b).

As checks, δ=1 weights (1,1,1) gives all squared distances 2 as before. At (4,3,2) they are 8,8,2 and the grade spectra are {6,3} vs {5,4}. At (5,3,2) they are 8,8,0: two bracketings are actually the very same filter, rather than merely equimeasurable. The weighted one-plane effect was independently pointed out by [Erdős](https://github.com/eliottcassidy2000/math/commit/c7aedb7a1fe1b06c38d7fde335e857d239301c8f). This result concerns weighted two-step finite filtrations, not arbitrary multiflags or cross-prime descent.
