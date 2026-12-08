# Jacobian-one shears distinguish two ways of repairing the short-gap rectangles

This continues the [planar parallel-shear calculation](../pentagon_jacobian_collatz27_divisor_exchange_20261208/README.md) and the [Erdős #40 rectangle obstruction](../erdos40_hadwiger_nelson_rectangle_forcing_20261208/README.md). The old calculation found that two simultaneous updates can corrupt determinant one, whereas applying the second update to the new first coordinate repairs it. Here composition again controls the mixed term. The maps below are explicit polynomial automorphisms (inverses displayed); nothing is inferred about the general Jacobian conjecture.

## 1. Keep the old readings and pay for a new one

Let s_i be the Sidon coordinate from the rectangle note, with m labels per axis, and let g(i,j)=s_i+M s_j be the no-carry rectangle code. Refine each integer label to

    a(i,j)=1+L g(i,j)+e(i,j),  0<=e<P,  L>=2P-1.

Equality of sums first implies equality of the coarse sums: two fine contributions differ by at most 2P-2<L. Similarly, equality of positive differences implies equality of the coarse differences. Thus the cap stays at most two. At a cutoff that includes all horizontal gaps and excludes vertical gaps, the short-gap hyperedges are precisely the rectangles with zero mixed phase

    e(x,y)+e(x',y')-e(x,y')-e(x',y)=0.

Such a cutoff is explicit for the previous p by p board: M=8p², N=16L²p⁴, H=floor(sqrt(N))=4Lp². Horizontal gap <2Lp²+P, and a vertical move has gap >6Lp²-P. The same zero mixed phase is exactly the survival criterion for competing diagonal sums, irrespective of a cutoff. Vanishing for every rectangle is equivalent to e(x,y)=u(x)+v(y), by holding a reference row and column fixed.

Consider the composed planar shear

    S(x,y)=(x,x+y),  T(u,v)=(u+v²,v),
    F(x,y)=(x+(x+y)²,x+y).

It has determinant one identically and inverse x=U−V², y=V−x. It is the same ordered-compensator trick as in the planar note. A single triangular shear with a phase depending on one coordinate has zero mixed phase. But the first coordinate of F has mixed response 2(x−x')(y−y'). Over an odd prime field this is nonzero at every genuine rectangle. Use its least integer residue (or that of (x+y)²) as e. A nonzero response mod p is certainly nonzero over the integers. Thus with P=p the coupled shear breaks every rectangle and produces a genuine Sidon board. In contrast, an isolated shear sampled as x² leaves every rectangle intact. The replay verifies both outcomes, including the exact short-gap multiplicities.

There is a lower bound on this method, independent of the choice of e. If k colors forbid surviving monochromatic rectangles, then

    m <= k + (1-1/m)(2P-1) k².

For each row, the sum of the same-color column-pair counts is at least (m²/k−m)/2. Fix two columns and a color. Each row with both entries of that color has one of 2P−1 phase differences; no value may repeat or it would give a monochromatic rectangle. Sum over all column pairs and colors to obtain the inequality. In particular, to kill every rectangle without coloring costs P>=(m+1)/2. The p-state shear is within a factor of two when m=p. This is a price for **keeping the original tags and appending a bounded phase**, not a price for all dense Sidon constructions. In particular the multiplier L must grow linearly in m in the no-carry scheme when all rectangles are split.

## 2. Replace the old reading: kill all rectangles without increasing the board size

The extra digit is not inevitable. Use p odd, d a nonsquare mod p, and the field F_(p²)=F_p[w] with w²=d. Instead of keeping the coarse Sidon digits (x,y,x²,y²) and appending a phase, replace the last two with the two coordinates of (x+wy)²:

    (x,y,x²,y²)  ->  (x,y,x²+d y²,2xy).

This is the restriction of the triangular shear in four coordinates

    (x,y,u,v) -> (x,y,u+d y²,v+2xy-y²),

which has determinant one and inverse by subtracting the same functions of x,y. All four coordinates use least residues and base 2p; no carry occurs when two boards are added. We still fit p² labels inside [1,(2p)^4] with the same four digits. An equal sum now gives equal z_1+z_2 and z_1²+z_2² in the extension field, which determine z_1 z_2 because 2 is invertible. The unordered pair is therefore recovered as the roots of a quadratic. The original tags allow two matchings; this replacement forces one, at no density loss in the finite board.

More generally for any homogeneous quadratic Q:F_p² -> F_p², the graph is Sidon in the additive group iff each map l -> B(r,l) is invertible for r≠0, with B the polar bilinear form. Indeed two pairs with a shared sum can be written c±h and c±k; their quadratic sums are equal iff Q(h)=Q(k), or B(h+k,h−k)=0. Distinct unordered pairs mean both arguments are nonzero. For the interpolating shear reading

    Q_t=(x²+d t y²,(1-t)y²+2txy),

the determinant of the matrix for B(r,·)/2 is t r_x²+(1−t)r_xr_y−d t²r_y². Thus the **field** Sidon criterion is exactly t≠0 and (1−t)²+4d t³ nonsquare. At t=1 this is the nonsquare d up to the square 4. The additive-group criterion suffices for the integer embedding; its failure is not automatically an integer equality, since field coordinates forget which side of a residue boundary the digit sum occupies.

## 3. Where an infinite extension still has to change the rules

The replacement recovers all pairs at a dense *finite* scale, not an infinite sequence with a square-root lower bound at every prefix. It changes old labels when their chart changes. There is even a sharp obstruction to one naive nested-field strategy. In odd characteristic, preserving a linear digit space V under squares also preserves its products, by polarization. A finite such space containing 1 is a subfield. If E is such a subfield of dimension r over F_p and x lies outside it, the span of the squares of E+F_p x already contains E and xE, a direct sum of dimension 2r. One new input digit can therefore force at least r additional square digits. This is the finite-field version of paying for a mixed response at a seam. It rules out preserving the one-new-square-digit rule immediately after a closed field stage; it is not an obstruction to arbitrary varying charts or to Erdős #40 itself.

The actionable distinction is append versus replace: retaining every old readout forces extra states, whereas changing the readout lets a finite chart use exactly the same space. The open step is replacing the reading at successive heights while keeping prior integer labels and density between heights.
