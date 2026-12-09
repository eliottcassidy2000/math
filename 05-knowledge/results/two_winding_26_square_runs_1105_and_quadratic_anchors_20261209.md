# Two windings at excess 26: an exact census, a 1105 circuit, and a unit-distance gluing obstruction

## The two examples exhaust the positive consecutive blocks

For touching blocks \([n-r+1,n+k]\) and \([n+k+1,n+2k]\) with length excess \(r\), use the [discriminant chart](https://github.com/eliottcassidy2000/math/blob/4ae40f25395f23071c337a92205885576e4fa799/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md):
\[
P=k(k+r),\quad V=rn-r(r-1)/2-k^2,\quad P^2-V^2=D_r=r^2(r^2-1)/12.
\]
Now \(26^2-3\cdot15^2=1\), so \(D_{26}=195^2\). In general positive \(r\) has \(D_r\) square exactly when \(r^2-3t^2=1\) with integer \(t\), and \(D_r^{1/2}=rt/2\). Indeed \(3(r^2-1)\) must be a rational square and hence an integer square, its square root divisible by 3; conversely \(rt\) is even by reduction mod 4. The successive excesses are \(1,2,7,26,97,362,\ldots\). At such a rung, every solution is a scaled right triangle with one leg fixed, except the degenerate \(V=0\) candidate.

At \(r=26\), take \(d=P-|V|\), a positive divisor of \(195^2=3^2 5^2 13^2\) not exceeding 195. The 14 possibilities give the following values of \(676+4P\), in increasing order of \(d\):
\[
76728,26032,15896,9144,6552,\mathbf{5776},3768,\mathbf{2704},2456,1976,1840,1560,1464,1456.
\]
Only \(76^2,52^2\) are squares, hence \(k=25,13\), respectively. For \(k=25\) only \(V=1260\) gives integral \(n=85\); for \(k=13\), \(V=468,-468\) give \(n=37,1\), the latter beginning at \(-24\). Thus the two examples are exactly the positive solutions. They are also recorded as cases \(m=25\) in [Gurvich–Naumova §8.6](https://arxiv.org/html/2508.06598v4#S8.SS6); the divisor argument exhausts all \(k\), beyond the table's search cutoff. Normalizing \((195,|V|,P)\) gives exactly \((5,12,13),(13,84,85)\). Their Euclid ports are the unordered pairs \(\{2,3\},\{6,7\}\), so the windings emerge from the census, not from choosing two favorable examples. Interpreting the block lengths themselves as windings would give a 13-component link at \((39,13)\) and one knot at \((51,25)\); these are not the same encoding as the Euclid ports.

## Composing the same two circuits recovers 1105

With orientation chosen once, the normalized rational rotations are
\[
\rho_{13}=(5+12i)/13=(3+2i)^2/13,\qquad
\rho_{85}=(13+84i)/85=(7+6i)^2/85.
\]
Their product is \((-943+576i)/1105=(9+32i)^2/1105\). The second factor \(7+6i=(2+i)(4+i)\) gives norm 85 split into 5 and 17, independently of the norm-13 choice. Thus 1105 is precisely \(5\cdot13\cdot17\), the joint norm of the three independent Gaussian prime choices. Their product angles compose, and fixing the phase instead of folding conjugate choices gives \(9+32i\) as the resulting Euclid port. Substituting an inverse instead gives \((1073-264i)/1105\), another primitive leg pair. Unique Gaussian factorization gives four unordered primitive leg pairs up to swapping at hypotenuse 1105. The two inputs here are rotations from primitive triples; just counting their outputs does not describe knot equivalence.

## Hadwiger–Nelson: two rational anchors constrain *which* quadratic sheets can meet

Rational unit-distance graphs are bipartite: a rational unit displacement has an odd reduced common denominator and exactly one odd numerator (squares mod 4). Translate coordinates into the rationals with odd denominators on each connected component and color by the parity of the coordinate sum. In particular no finite assembly of the two rational rotations above can defeat this coloring. For comparison, [de Grey's proof](https://arxiv.org/abs/1804.02385) uses genuinely nontrivial planar unit-distance gluing.

Here is a stronger necessary condition for a two-anchor architecture. Any irrational point with at least two distinct rational unit neighbors has coordinates in one real quadratic field, and precisely two rational unit neighbors. Write it as \(m+\sqrt d\,u\), where \(m\in\mathbb Q^2\) is the midpoint of its rational neighbors, \(u\ne0\) is rational and perpendicular to their half-difference, and \(d>1\) is squarefree. This follows from the elementary intersection of two circles. Three neighbors cannot be collinear, and their two independent perpendicular bisectors would make the point rational.

**Distinct quadratic fields cannot meet by a unit edge between doubly anchored irrational points.** Let the two points be \(m+\sqrt d\,u\) and \(n+\sqrt e\,v\), with \(d\ne e\). The four characters \(1,\sqrt d,\sqrt e,\sqrt{de}\) are independent over \(\mathbb Q\). Expanding unit distance forces \((m-n)\cdot u=(m-n)\cdot v=u\cdot v=0\), hence \(m=n\). If \(a,b\) are the rational half-chords of the anchors, then \(d\|u\|^2=1-\|a\|^2,\ e\|v\|^2=1-\|b\|^2\), so \(\|a\|^2+\|b\|^2=1\). Because \(a\perp u\), \(b\perp v\), and \(u\perp v\), the point \(m+\sqrt d\,u\) is then \(m\pm b\), rational, a contradiction. The conjugate pair over a single two-anchor seam also cannot form a unit edge: that would make the anchor displacement have square length 3, impossible in \(\mathbb Q^2\) by mod-3 descent. In particular a 5-chromatic construction made exclusively of rational and doubly rationally anchored vertices needs an odd cycle inside one quadratic layer. Otherwise color the rational graph with colors 1,2 and each field's anchored layer with colors 3,4. This is not a lower or upper bound for arbitrary unit-distance graphs. It is a precise restriction on assembling one from local square-root charts.

## Planar Jacobian: distinguish the shear from the fold and the lattice

The first part's two outputs should not be treated as one scalar discriminant. In \((k,n)\) coordinates, \(G_r(k,n)=(k,V)\) is a triangular polynomial automorphism over \(\mathbb Q\) with constant determinant \(r\), and explicit inverse \((k,V)\mapsto(k,(V+k^2+r(r-1)/2)/r)\). Its image on integral inputs is exactly one congruence modulo \(r\) in each fiber. Passing from \(k\) to \(P\) composes this automorphism with the quadratic fold \(k\mapsto k(k+r)\); its Jacobian is \(r(2k+r)\) and the branch is at \(k=-r/2\). The positive real branch is unique, but its integral lift exists only when the square discriminant and signed midpoint conditions both pass. At \(k=25\) one of the two signs fails even after the square-length test. This distinguishes a genuine constant-Jacobian chart, a projection that introduces sheets, and a lattice filter. It is an analogy for separating local from global in the [Jacobian program](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.70416), not a claim about general Keller maps.
