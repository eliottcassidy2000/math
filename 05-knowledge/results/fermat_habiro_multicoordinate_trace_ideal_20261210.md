# Several Artin relations give a single Habiro trace ideal

December 10, 2026. The [weighted Artin rank test](fermat_habiro_weighted_artin_trace_rank_barrier_20261210.md) asks for one relation whose nonzero deck differences are all scalar units. Several weaker relations can suffice jointly, without any one coordinate separating the deck group by units. This is a conditional test on the actual chart; it does not compute its scalar or degree-one ring.

Use that note's \(k=\mathbb F_p\), realization \(F\), scalar ring \(R=\operatorname{Hom}(1,1)\) and degree-one module \(E=\operatorname{Hom}(1,1[1])\). Fix independent characters \(\psi_1,\ldots,\psi_r\) in the conductor bank \(W\), with joint deck group \(P=k^r\) and \(B=k^P\). Write \(Z=F(B)\), with unit \(\eta\) and permutation trace \(\operatorname{tr}:Z\to1\). For a relation row \(a\in K=\ker(R^r\to E)\), let \(c_a(g)=\sum_i a_i g_i\).

**Joint trace criterion.** If for every \(0\ne g\in P\) the ideal \(I_g=(c_a(g):a\in K)\) is \(R\), then \(1\to Z\) splits additively on the chart. In particular the actual right-adjoint algebra has descent exponent three. Equivalently, to obtain this certificate the full relation space must separate every nonzero \(k\)-valued deck direction modulo every maximal ideal of \(R\); the separating row may depend on both.

## Trace polynomial, including nilpotent scalars

Choose finitely many relation rows \(a^{(1)},\ldots,a^{(m)}\) generating the unit ideal in every \(I_g\): each of the finitely many directions has a finite witness. The same degree-one extension argument as in the parent note gives coordinates \(x_j\) on \(Z\) with deck translations \(x_j\mapsto x_j+c_{a^{(j)}}(g)\). With formal variables \(T_j\) put \(y=\sum T_jx_j\), \(d_g=\sum T_jc_{a^{(j)}}(g)\), \(N=|P|\). The universal identity is
\[
 \sum_{g\in P}(X+d_g)^{N-1}=\prod_{g\ne0}d_g=:\Delta(T).
\]
To prove it over arbitrary \(R\), first take all motion coefficients independent over \(k\) and work in their rational function field. Interpolating the monic polynomial \(t^{N-1}\) at the \(N\) distinct points \(X+d_g\) and comparing leading coefficients gives the displayed equality: each Lagrange denominator is \(\prod_{h\ne g}(d_g-d_h)=\prod_{h\ne0}d_h\). It is a polynomial identity before specialization.

The product \(\Delta(T)\) has unit coefficient ideal: modulo each maximal ideal of \(R\), every factor is a nonzero linear form, so their product is nonzero. Write \(z_\nu\) for the coefficients of \(y^{N-1}\) as sections of \(Z\). The deck sum equals \(\eta\operatorname{tr}\), which implies
\[
 \operatorname{tr}(z_\nu)\equiv [T^\nu]\Delta\pmod{\ker(R\to\operatorname{Hom}(1,Z))}.
\]
The possible kernel here must not be canceled without justification. Every element \(b\) of that kernel is nilpotent: \(b:1\to1\) factors through the tensor fiber of \(\eta\), by the stable fiber sequence. Its cube factors through the cube of that fiber map, which is zero by descendability of \(B\) on the source and monoidality of \(F\). Thus the coefficient ideal of the actual traces is also the unit ideal (or combine them to get 1 modulo the nilradical and invert that unit). A linear combination of the \(z_\nu\) has trace one. Multiplication by that section followed by trace retracts \(\eta\). Adjunction and the arithmetic nonzero square give the sharp threefold exponent exactly as in the single-coordinate test.

## A finite-generation obstruction in one residue fiber

Let \(M\subseteq E\) be the \(R\)-span of the whole conductor bank's images. If \(M\) is finitely generated and actual twofold descent holds, there must be a maximal ideal \(\mathfrak m\subset R\) and a \(\kappa(\mathfrak m)\)-linear functional on \(M\otimes_R\kappa(\mathfrak m)\) whose values on the entire conductor bank lie in the prime field \(k\), not all zero.

Indeed take an increasing finite exhaustion of the bank starting with a finite set whose images generate \(M\). On each finite set the contrapositive of the joint trace criterion gives a maximal ideal and a nonzero deck vector that annihilates all relation rows modulo that ideal. By right exactness of tensor, this is exactly a functional on the residue fiber that assigns values in \(k\) to that finite set. It is already nonzero on the initial generators. For each finite stage its locus in \(\operatorname{MaxSpec}R\) is a finite union of closed sets: for each possible deck vector, impose vanishing of its pairings with the relation rows. These loci are nested and nonempty. Quasi-compactness of \(\operatorname{MaxSpec}R\) gives one maximal ideal in their intersection, and at this ideal the finitely many possible values on the initial generators give a single functional working at every stage. This is not a claim that \(M\) is finitely generated on the actual chart or that such a residue functional exists unconditionally.

## A model where a scalar-field test misses the obstruction

As a module pattern only, take \(k=\mathbb F_3\), \(R=k[t]\), \(E=R/(t^2+1)\) and send the two basis characters to \(1,t\) in \(E\). They are independent over the only unital subfield \(k\). No scalar coordinate can have all nonzero motion values units: the units are \(k^\times\), so any unit-separating row would have to be an injective \(k\)-linear map \(k^2\to k\). Nevertheless the relation rows \((-t,1)\) and \((t^2+1,0)\) suffice. For \(g_1=0\) the first motion is a nonzero constant; otherwise its linear polynomial is coprime to \(t^2+1\). This is a strictly stronger ring-theoretic certificate than a relation over a scalar subfield, not an example realized by the current Habiro chart.
