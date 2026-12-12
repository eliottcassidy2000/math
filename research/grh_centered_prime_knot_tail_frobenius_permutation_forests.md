# Center the prime-knot tail: a subexponential gain and a Dedekind forest register

[Euler's critical-window result](https://github.com/eliottcassidy2000/translations/commit/527e803fb09476517bd1851a64a52541d7bedcde) identifies the principal tail of the raw prime truncation. The tail has both positive and negative directions. Instead of ignoring it or treating it as a one-sided correction, one can **add its continuous prime-density contribution exactly**, before taking any coefficients. This removes the whole leading corner operator and gives further subexponential savings. The same correction applies to [Shannon's permutation-product encoding](https://github.com/eliottcassidy2000/math/commit/1c5986de470592950b8f70a978c6b52fd6e3d167), with no Artin holomorphy assumption.

## The deterministic replacement

Let \(B(s)=\sum_j b_j j^{-s}\) be the negative logarithmic derivative of a fixed primitive Dirichlet L-function or of a fixed finite product of Dedekind zeta functions. Let \(\Psi(t)=\sum_{j\le t}b_j\). In either case the classical fixed-modulus or fixed-field prime number theorem gives
\[
\Psi(t)=h t+O(t e^{-c\sqrt{\log t}}),
\]
where h is zero for a nonprincipal character, one for ζ, or the number of constituent zeta factors for a product. See the fixed-field input provided by [Lagarias–Odlyzko](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf); equivalently, a fixed possible exceptional term is absorbed after changing constants. All constants here may depend on the fields or conductor. Write \(E(t)=\Psi(t)-ht\). Partial summation for Re s>1 gives
\[
B(s)-\sum_{j\le X}b_jj^{-s}
=h\frac{X^{1-s}}{s-1}
-E(X)X^{-s}+s\int_X^\infty E(t)t^{-s-1}\,dt.
\]
The first term carries the density; the last two are centered. With the earlier chart \(\Phi(z)=3/2+2z/(1-z)\), the exact replacement for that first term is
\[
hX^{-1/2}\exp\!\left(\frac{-2\log X\,z}{1-z}\right)
\frac{2(1-z)}{1+3z}.
\]
Insert this positive-density replacement with a minus sign when assembling the completed logarithmic derivative +Z′/Z (the coefficient series B uses −Z′/Z). Every finite coefficient is elementary (a rational convolution of log-Laguerre coefficients). It uses no zero locations, and no prime after the cutoff.

## Bound in operator norm

Take the fixed saddle radius \(r_*=0.0814696667\ldots\), let \(\sigma_*=\Phi(-r_*)\), \(\kappa=\sigma_*-1=0.349335\ldots\), and let \(\alpha_*=7.177988363\ldots\) satisfy \(\kappa\alpha_*=-\log r_*\), as in the [raw tail theorem](https://github.com/eliottcassidy2000/math/commit/388dab027b5faf5b305f464372a4d19c0b7bd0be). On \(z=-r_*e^{i\theta}\) the real part of \(\Phi(z)\) is at least \(\sigma_*+c_*\theta^2\), and \(|\Phi(z)|\) is bounded. Therefore the last two terms of the partial summation formula have modulus at most
\[
C X^{1-\sigma_*}e^{-c\sqrt{\log X}}e^{-c_*(\log X)\theta^2}.
\]
Here the integral uses \(e^{-c\sqrt{\log t}}\le e^{-c\sqrt{\log X}}\) and \(\operatorname{Re}\Phi(z)-1\ge\kappa\). Coefficient extraction supplies the \(r_*^{-k}\) factor at lag k and a factor \(O((\log X)^{-1/2})\) from the angular Gaussian. Summing the geometric lag majorant proves for order n+1:
\[
\|\Delta Q_{n+1}^{\mathrm{centered}}\|
\ll
(\log X)^{-1/2}
\exp\!\left(\kappa(\alpha_* n-\log X)-c\sqrt{\log X}\right).
\]
In particular **every polynomial reduction of the raw exponential cutoff is now allowed**. More strongly \(\log X=\alpha_*n-\beta\sqrt n\) still gives a decaying tail for any fixed \(0<\beta<c\sqrt{\alpha_*}/\kappa\). This is an absolute operator-norm approximation, not an assumption about the sign of either leading direction. The bound remains an error envelope, not a claim of sharpness for the centered problem.

## Permutation products: two representations of one data stream

For a finite G-set \(Y=\coprod_i G/H_i\), let \(Z_Y(s)=\prod_i\zeta_{L^{H_i}}(s)\) and \(h=|Y/G|\). At an unramified rational prime p and for \(k\ge1\), the coefficient at \(j=p^k\) in \(-Z'_Y/Z_Y\) is exactly
\[
b_{p^k}=(\log p)|\operatorname{Fix}_Y(\operatorname{Frob}_p^k)|.
\]
A Frobenius cycle of length d contributes \(d\log p\) iff d divides k, from the degree-d prime ideal Euler factor. Include the finitely many bad local Euler factors exactly when using the forest register. Equivalently their omitted tails are negligible in the stated norm bound. Thus degree-one arrivals determine the one-sided knot test from Shannon's note, while the full Frobenius powers reconstruct the **same** logarithmic derivative for the Cayley register. If only cycle lengths are given, the kth powers' cycle data are obtained by splitting every d-cycle into gcd(d,k) cycles of length d/gcd(d,k). For Y taken as colorings or ordered marked roots, fixed counts at every power can therefore be read from the original marked modular factorization data, not by positing a second arithmetic stream.

Use the completed entire product with its h zeta pole factors removed. Its conjugate functional equation and logarithmic derivative give the same [Toeplitz/strict forest equivalence](https://github.com/eliottcassidy2000/math/commit/9f2ccfc115585aa08ba4f39e445021da923be7fd): the spectrum on the critical line gives a positive measure of infinite support, and positive determinants give holomorphicity of the log derivative in the right half-plane. All genuine zeta zeros have positive multiplicity, so no cancellation can hide one factor. When Y has a free orbit, \(Z_Y\) contains ζ_L, and the converse follows by the Aramata–Brauer theorem as in Shannon's proof. Thus the precise one-sided knot criterion and the corrected finite forest regime are two independent readings for normal-closure RH, without passing through holomorphy of general Artin L-functions.

## Archive draws

- [Nyquist ladder and valuation lock](https://github.com/eliottcassidy2000/math/blob/5b208c3168f6754e6642da30d6f61933bbf3cf33/01-canon/theorems/THM-4690-first-arrival-ladder-port-and-integer-clock-decompositions-and-the-nineteen-adic-copy-obstruction.md): a macroscopic contribution and a fluctuation sector have different observables; here subtract the macroscopic contribution before reading the Toeplitz lags.
- [Tournament-path KPZ experiment](https://github.com/eliottcassidy2000/math/blob/5b208c3168f6754e6642da30d6f61933bbf3cf33/04-computation/kpz_deep_dive.py): a trend subtraction changes the residual scale; no empirical KPZ exponent is imported into the proof.
- [Schur triples and Lonely Runner](https://github.com/eliottcassidy2000/math/blob/62ef85284b471260e703cef71fa151d49b5bcc08/07-reflections/the-interval-is-the-shared-extremizer-schur-triples-and-lrc-loneliness-kps-S113.md): distinguish a common mathematical input from an implication between the problems, just as the Frobenius stream supplies two representations here.

## The \(S_4\) extension of the small positive register

[Euler's five-label \(S_3\) construction](https://github.com/eliottcassidy2000/translations/commit/c3a3aab696f644c0a24b28cbbda024c7599f9a79) uses a rational character span rather than containing a free orbit. For \(S_4\) this gives a **13-label** register that uses only proper nonregular transitive orbits. Take
\[
S_4/A_4\ \sqcup\ S_4/D_8\ \sqcup\ S_4/C_3 ,
\]
with D_8 a Sylow 2-subgroup. In class order \(1,(12),(123),(12)(34),(1234)\) the respective fixed-point vectors are \((2,0,2,2,0),(3,1,0,3,1),(8,0,2,0,0)\). Thus the five positive weights are **(13,1,4,5,1)** with baseline h=3. The regular-character identity is
\[
\chi_{\rm reg}=2\chi_{S_4/D_8}+3\chi_{S_4/C_3}-2\chi_{S_4/A_4}-2\cdot1.
\]
Accordingly \(\zeta_L=\zeta_{L^{D_8}}^2\zeta_{L^{C_3}}^3/(\zeta_{L^{A_4}}^2\zeta^2)\) (or discard bad Euler factors on both sides, harmless in Re s>0). The quadratic factor already tests the zeta denominator by Aramata–Brauer. The direct positive product for the 13-label register therefore detects RH for the \(S_4\) closure, both by Shannon's one-sided criterion and by the forest test here. This is not a lower bound on other analytic proof mechanisms.

**Optimality for the rational-span register.** Allow the trivial character free in the span, but charge each chosen nontrivial proper orbit its cardinality. Repetitions can be dropped. Let \(V\) be the standard 3-dimensional representation, \(W=V\otimes\mathrm{sgn}\), \(U\) the 2-dimensional irreducible. The relevant nontrivial multiplicity vectors in the order \((\mathrm{sgn},U,V,W)\) are:
\[
\begin{array}{c|c|c}
H&[S_4:H]&\text{multiplicities}\\ \hline
A_4&2&(1,0,0,0)\\
D_8&3&(0,1,0,0)\\
S_3&4&(0,0,1,0)\\
C_4&6&(0,1,0,1)\\
\langle(12),(34)\rangle&6&(0,1,1,0)\\
V_4^{\rm normal}&6&(1,2,0,0)\\
C_3&8&(1,0,1,1)
\end{array}
\]
These values are obtained by averaging each irreducible character over H (or the fixed-vector dimension). The list through index eight is exhaustive: for index three use Sylow conjugacy; an order-six subgroup has normal C3 and belongs to its S3 normalizer; an order-four subgroup is cyclic or Klein, with the Klein type distinguished by containing a transposition. The only remaining indices at most twelve are the two order-two subgroups at index twelve, whose permutation fixed-point profiles are \((12,2,0,0,0)\) or \((12,0,0,4,0)\); neither alone spans the regular vector modulo constants.

The target modulo constants is \((1,2,3,3)\). A register costing at most twelve must use \(C_3\) (index eight) or \(C_4\) (index six) to access W, unless it uses a single index-twelve orbit already excluded. If it uses \(C_3\), its coefficient must be 3. The missing U-coordinate needs the index-three row; this leaves no budget for the index-two sign correction, and the sign coefficient is wrong. If it uses \(C_4\), its coefficient must again be 3. With the remaining budget either the index-four row and at most the index-two row supply V and sign but cannot correct U; or one index-six row remains, which cannot supply both V and sign. Smaller choices cannot supply V. This proves the 13-label minimum in the stated model.
