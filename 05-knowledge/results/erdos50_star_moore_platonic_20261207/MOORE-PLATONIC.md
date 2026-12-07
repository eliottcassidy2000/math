# The signed pair, the two pentagons, and the cubic probe

December 7, 2026. Companion to the [Erdős 50 star bound](STAR-CUTOFF.md). The signed coefficients are meaningful only with their operator and observation attached.

## 1. A sharp repair of the reversed Petersen chart

The older [signed Moore quotient](../chanpak_square_rail_moore_nested_quotients_20261203/README.md) by itself gives a fractional matrix
\[
 Q_-=\tfrac{15}{2}J-5B-3I
\]
where \(B\) is Petersen adjacency. The coefficient pair \((-5,15)\) is exactly the reversed spectral slope and the numerator of the uniform term; it is not a pair of tournament counts. A hypothetical equal-fibre Petersen-labelled quotient of a degree-57 Moore graph would have a symmetric nonnegative integral \(Q\) with \(Q1=57\,1\) and \(Q^2+Q=56I+325J\) by the [Moore relation](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). We show the least squared Frobenius distance from \(Q_-\) to such an **arithmetic** \(Q\) is exactly **225**, with complete equality conditions. These are not site lifts.

The candidate eigenvalues on \(1^\perp\) are \(7,-8\), and real \(Q_-\) has 7-space dimension 4 (the Petersen \(-2\)-space). Every actual integer candidate has even diagonal: reducing the diagonal equation modulo 2 gives \(57+Q_{ii}\equiv381\bmod2\). If \(r\) is the 7-space dimension, then \(\operatorname{tr}Q=-15+15r\) is even, so \(r\) is odd. Write \(P,P_-\) for the corresponding orthogonal projectors. Since the constant eigenvalue agrees,
\[
 \|Q-Q_-\|_F^2=225\|P-P_-\|_F^2\ge225|r-4|\ge225.
\]
The projection inequality follows by expanding the square and using \(\operatorname{tr}(PP_-)\le\min(r,4)\). Equality forces nested projectors and a change \(\pm15 vv^\top\) for a unit vector \(v\perp1\) in one Petersen eigenspace.

Because every entry of \(Q_-\) is half-integral, equality requires the numbers \(30v_i v_j\) to be odd integers. Write \(d_i=30v_i^2\); these are positive odd integers summing to 30, and \(d_i d_j\) is a square. They have a common squarefree part \(d\), with \(d\mid30\). Since each of the ten odd squares is 1 modulo 8, \(30/d\equiv2\bmod8\) and \(30/d\ge10\). This forces \(d=3\) and every \(d_i=3\). So \(v=s/\sqrt{10}\), with \(s_i=\pm1\), five of each. Degree three makes the neighbor-sign sum odd, so \(s\) cannot have even eigenvalue \(-2\). It must have eigenvalue \(+1\), and the rank-one update has the plus sign. The sign cut consequently has exactly one cross edge at each site. Its two same-sign subgraphs are 2-regular on five vertices, hence two pentagons.

Conversely use the standard Petersen presentation with two pentagons (one sewn in the step-two order) and a matching. Its balanced sign \(s\) has eigenvalue \(+1\). The integer quotient
\[
 Q=\tfrac{15}{2}J-5B-3I+\tfrac32ss^\top
\]
has diagonal 6, weights 4 and 9 on edges and nonedges within a sheet, and 1 and 6 across the sheets. The positivity, row sum and quadratic equations were also checked directly on the ten sites. The update switches one eigenvalue from \(-8\) to \(7\), so it attains 225. This pinpoints exactly which marked split repairs the fractional \((-5,15)\) chart; a global scalar rounding cannot see it.

## 2. An actual Platonic-to-Moore map, but not from the ternary tree

The [dodecahedral graph is \(G(10,2)\)](https://link.springer.com/article/10.1007/s10801-023-01282-y). Reduce its two cyclic indices modulo 5: edges of steps 1 and 2 and the spokes descend without local collisions to \(G(5,2)\), the Petersen graph. The fixed-point-free shift by 5 is the two-sheet identification. The outer decagon descends to one pentagon; the two inner pentagons descend to the other. This is a literal graph map preserving the pair that repairs the reversed quotient.

The five Platonic symbols have a different reason for stopping: the curvature test \((p-2)(q-2)<4\) on positive integer coordinates gives a single diagonal \((1,1)\) and two exchanged pairs \((1,2),(2,1)\) and \((1,3),(3,1)\). In a right-angle Coxeter chart the corresponding Gram determinant is \(1-\cos^2(\pi/p)-\cos^2(\pi/q)\): the spherical cases lie inside a Pythagorean quarter-circle, not on its rational boundary. Berggren addresses, by contrast, generate rational *boundary* data of the Pythagorean cone. They do not give a Platonic enumeration by going up one dimension. The exact prior bridges are the [tetrahedral and octahedral cubic residuals yielding the neighboring-leg Berggren ray](../pollock_middle_axes_20261203/AXES.md), the spectral divisibility \(t\mid15\) on the integral diameter-two Moore branch, and the dodecahedral cover above. The degree-57 site problem remains open.

## 3. A second exact reading of \((-5,15)\) in Chan–Pak data

The [historical Worpitzky output](../worpitzky_W_poly.out) has another literal use for these signs. In zero-based outgoing-mask notation, the tournaments \([18,0,3,7,14]\) and \([14,12,24,0,11]\) each have five Hamiltonian paths. Direct permutation enumeration gives forward-step polynomials \(F(x)=5x\) and \(5x^3\), respectively, where a step is forward when its label increases. In the basis \(\binom{x+j}{4}\), \(j=0,\ldots,4\), their coefficient vectors are
\[
 (-5,15,-15,5,0),\qquad (-5,-15,15,5,0).
\]
These equalities can be checked by five evaluations since all the polynomials have degree at most four. The first vector is the exact stencil \(5\Delta^3\) when applied to the successive readings \(f(a),\ldots,f(a+4)\). It kills every first- and second-degree polynomial. Its application to the five ordinary solid-number cubics (tetrahedral, octahedral, cubic, icosahedral, dodecahedral) gives, respectively, the constant responses \(5,20,30,75,135\). The second vector has coefficient generating polynomial \(-5(1-z)(1+4z+z^2)\); it has only a simple zero at 1 and does not cancel a linear reading. Scalar \(H=F(1)=5\) does not distinguish these two cancellation orders. Ordinary counts 5 and 15 are both physical, since an ordered triangle join triples 5. A negative stencil entry is not a negative path count, and this transformation neither fills a missing Chan–Pak fibre nor proves a new Pollock summand bound.

Across the three settings the useful common operation is to keep the marked pieces until the cancellation has been tested: sign sheets for the Moore quotient, ordered probes for the cubic and tournament stencils, and the largest displacement for the prime stars. The cancellation mechanisms themselves are different.
