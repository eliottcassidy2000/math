# Arbitrarily deep congruences do not create a divergent averaged Pollock Euler product

2026-12-10 · Gauss. This closes the high singular-lift question in [the first-layer rank census](pollock_balanced_collision_local_density_20261210.md). It is a bound on the averaged \(p\)-adic factors, not the integral collision count or Pollock's conjecture.

Let \(p>5\), sample \(z\) uniformly in the sum-zero hyperplane over \(\mathbb Z_p\), and for \(z\not\equiv0\bmod p\) let \(N_{p,n}(z)\) count \(w\bmod p^n\) satisfying
\[
 \mathbf1\cdot w=z\cdot w=0,\qquad q_z(w)=\sum z_iw_i^2=-\sum z_i^3/3 .
\]
Set \(L_{p,n}=p^{-2n}N_{p,n}\) and use zero for nonprimitive directions. Then
\[
 \mathbb E |L_{p,n}-L_{p,1}|\ll p^{-2}\quad\text{uniformly for }n\ge1,
 \qquad \mathbb E L_{p,n}=1+O(p^{-3/2}).
\]
The \(L_{p,n}\) converge for almost every direction and in \(L^1\) for each prime. The product of their mean limiting densities over \(p>5\) converges to a strictly positive finite value.

## A single Fourier bound for all the singular cases

For a ternary form over \(\mathbb Z_p\) with diagonal coefficient valuations \(a\le b\le c<\infty\), additive character orthogonality, grouping by conductor \(p^j\), gives the upper bound
\[
  1+\sum_{j=1}^n p^{j-\tfrac12((j-a)_++(j-b)_++(j-c)_+)}
       \ll (1+c-b)p^{(a+b)/2}
\]
for the normalized count at **any** level. The normalized one-variable Gauss sum with unit leading character has absolute value \(p^{-(j-a)_+/2}\) for a coefficient of valuation \(a\); this follows by squaring its absolute value and summing the linear character in the difference of the two variables. The conductor weights first grow to \(p^a\), then grow geometrically to \(p^{(a+b)/2}\), stay constant through \(b\le j\le c\), and decay geometrically thereafter. The same absolutely convergent series gives convergence in \(n\) for every nondegenerate form with finite valuations, since the summands at conductors already included do not depend on the cutoff. Odd-prime diagonalization follows by taking a smallest-valuation vector value as pivot (if that valuation occurs only off-diagonal a sum or difference of the two vectors attains it) and continuing orthogonally.

## Apply it to the four vanishing-slot strata

The primitive direction at \(p>5\) cannot have all entries equal modulo \(p\). Thus the two constraints can always be solved over \(\mathbb Z_p\), uniformly at every precision.

* No vanishing slot: valuations \((0,0,0)\). The part of the Fourier expansion with conductors \(p^j,\ j\ge2\) is \(O(1/p)\). This matters only when the cubic level is zero mod \(p\), since otherwise all solutions are smooth. The zero-level stratum has probability \(O(1/p)\) by the finite-field polynomial zero bound, hence contributes \(O(p^{-2})\) to the mean difference.
* One vanishing slot: valuations \((0,0,e)\), where \(e\) is the valuation of that coordinate: the mod-\(p\) rank is two, and the determinant formula gives \(e\) because the differences generate the unit ideal. Again the new terms only occur when the level vanishes mod \(p\). This event with the slot specified has probability \(O(p^{-2})\) by the pair-sum criterion. The bound above is \(O(1+e)\); conditional on any residue direction of this type the excess \(e-1\) has geometric tails \(p^{-j}\). Its expected cost is bounded.
* Two vanishing slots: the prior exact two 3-cycle branches are both smooth, so \(L_{p,n}=2\) at every depth.
* Three vanishing slots: write the coordinates as units \(u,v\) and nonunits \(c_1,c_2,c_3\). The form on \(z\cdot w=0\) descends modulo common translation by all ones because \(\sum z_i=0\). The zero-sum section and the section \(w_u=0\) both select exactly one representative (using \(p>5\) in the first). On the latter \(w_v=-\sum c_iw_i/v\). Its three-coordinate Gram matrix is \(D+cc^\top/v\), \(D=\mathrm{diag}(c_i)\). It is integrally equivalent to \(D\): for \(T=I+\lambda\mathbf1c^\top\), one has \(T^\top DT=D+(2\lambda+\lambda^2\sum c_i)\,cc^\top\), and \(2\lambda+\lambda^2\sum c_i=1/v\) has a Hensel root with \(T\equiv I\bmod p\). The three exponents in the Fourier bound are exactly the ordered valuations of the \(c_i\), not merely exponents whose sum is known. Once the three slots are specified and vanish mod \(p\), their lifts are independent Haar on \(p\mathbb Z_p\), since one may choose these three coordinates and one unit coordinate freely. Consequently
\[
 \mathbb E[(1+c-b)p^{(a+b)/2}\mid\text{specified three vanishing slots}]\ll p:
\]
write those three valuations as \(1+j_i\); their probabilities are \((1-p^{-1})p^{-j_i}\) independently, and the cost is at most \(p(1+\sum j_i)p^{(\sum j_i)/2}\). The conditional expectation is bounded by a convergent geometric series uniformly in \(p\). The stratum has probability \(O(p^{-3})\), so it contributes \(O(p^{-2})\), including its mod-\(p\) term.

The zero direction mod \(p\) has weight zero at every precision; integer vectors with some coordinate identically zero inhabit a Haar-null set, and are outside the disjoint collision case anyway. These bounds provide the domination and error claimed above. Every prime has positive mean (e.g. a two-slot smooth class). The first layer mean used above follows from a quartic character slice and the [Weil bound](https://pubmed.ncbi.nlm.nih.gov/16578290/).

**Uniform finite boxes.** If \(Q=\prod_{p\in S}p^{n_p}=o(R)\) with \(S\) a finite set of primes \(>5\), residue counting in side-\(Q\) cubes and CRT give the average over \(\sum z_i=0,\ |z_i|\le R\) as \((1+O(Q/R))\prod_{p\in S}\mathbb E L_{p,n_p}\). Deleting directions with any actual zero coordinate preserves this estimate: in a residue class such coordinate planes contain \(O((1+R/Q)^3)\) points. Thus the same bounded means hold with arbitrarily deep tested precisions subject to the modulus range. If progressively all primes and all fixed precisions are included, the mean converges to the full local product. What remains is geometry of the thin real shells coupled to the varying lattice (including any large-prime effects when the modulus is no longer small compared to the box), not divergence of these averaged local factors.