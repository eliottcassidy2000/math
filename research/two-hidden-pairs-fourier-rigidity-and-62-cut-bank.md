# Two hidden pairs: a Fourier rigidity proof and the 62-cut bank

This continues the [eight-site fixed-distance theorem](https://github.com/eliottcassidy2000/math/blob/c23bb0152b431675ad20bcc620e8cd3a2c18832a/research/two-hidden-pairs-eight-sites-optimal-fixed-fault-distance.md), which proved the bound 16m/63 and used a finite matrix rank test for rigidity. Here the two- and four-site seams prove rigidity directly. The same seams sharpen the seven-error bracket to 60–62 and show that 62 is optimal among banks formed by deletion from the uniform 63.

## Analytical rigidity

Use even cuts modulo complement, the six-dimensional binary space Q. Its character labels are the even subsets of sites modulo the full set, with χ_A(q)=(-1)^|A∩q|. The character labels are therefore zero, the 28 edges, and the 35 complementary four-set pairs. The preceding weighted upper bound has strict slack for odd or trivial cuts. An exactly optimal bank therefore uses only the 63 nontrivial even cuts, and every comparison in the support of its bound attains equality.

Subtract the mean cut multiplicity m/63 from each of the 63 coordinates and put the resulting signed weight u(0)=0. Let Z(A)=sum_q u(q)χ_A(q). Every supported comparison has signed separation weight zero. Two families suffice:

1. For disjoint edges a,h, choose a vertex v outside their endpoints and write h={i,j}. Compare {a,vi} and {a,vj}. Separation is the rectangle where the cut does not split a but splits h, with indicator (1+χ_a)(1-χ_h)/4. Consequently Z(0)+Z(a)-Z(h)-Z(a+h)=0. Exchanging a and h gives Z(a)=Z(h). The disjoint-edge graph is connected (any two edges have a third disjoint from both), so all edge coefficients are a constant c. It follows that every four-set coefficient is Z(0).
2. For a four-set w and any edge h within w, choose two partner matchings on w whose selected edges differ by h. For example on 1234, take {13,24} and {23,14} for h=12. If the cut meets w oddly, each matching is split. If it meets w evenly, the two split statuses differ exactly when it splits h. Thus the indicator is (1+χ_w)(1-χ_h)/4. The zero signed weight gives Z(0)+Z(w)-Z(h)-Z(w+h)=0. Both h and w+h are edges, so c=Z(0).

The Fourier transform is constant, so u is supported at the trivial cut. Since u(0)=0, it is identically zero. In particular every maximizing bank is uniform and its length is a multiple of 63. Both families used here belong to the averaging proof; no equation from complementary-support matchings is necessary.

## Exactly one uniform cut can be removed

Deleting one cut from the 63 cuts leaves distance at least 15, enough for seven errors or 14 erasures. Any two distinct nontrivial even cuts q,r belong to a common separating rectangle of family 1, which had exactly 16 cuts before deletion. To see this, label each site by its two membership bits in q and r. There must be two sites i,j with labels opposite in both bits: otherwise all used labels form an adjacent pair in the Boolean square (or a singleton), and one cut is trivial. After removing i,j, six sites remain, so some two have identical labels. Take these as a, and set h={i,j}. Both cuts spare a and split h. There is a spare v for family 1. Deleting both cuts therefore creates a comparison of distance at most 14.

The seven-error optimum is now 60–62 without restrictions, and exactly 62 under deletion alone. Lengths 60 and 61 could only work by redesigning the bank beyond deletion from the 63-cut system. This is a combinatorial model of coarsened union tests, not a claim about integral polynomial-factorization complexity.
