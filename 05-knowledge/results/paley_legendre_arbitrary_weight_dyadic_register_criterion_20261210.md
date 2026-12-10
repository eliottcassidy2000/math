# Exact finite-register criterion for arbitrary weighted dyadic scalar sums

December 10, 2026. Extends [the signed equal-weight classification](paley_legendre_signed_trace_convolution_optimal_depth_20261210.md) and [Weil's unequal Fermat weights](https://github.com/eliottcassidy2000/math/commit/1d1d36257406ab37df818f3c9a4011eddb5cccfb). Let \(T_i\) be independent copies of \(X^2+YZ\), with Haar 2-adic inputs. For any fixed nonzero integer weights \(w_i\), \(S=\sum_{i=1}^r w_iT_i\) has a continuous Haar density. A finite exact procedure, below, computes its TV from Haar and decides whether any fixed congruence register attains all this TV.

In particular, the **positive** weights \((1,1,2,2)\) and \((1,7,2,2)\) give **identical harmonic energy at every conductor**. The first has TV \(1/16384\), already fully visible mod 8. The second has TV \(1/16128\), and no fixed modulus sees it all. The first three bits give the same law in both examples, and capture \(63/64\) of the second's full gap.

## Primitive frequency formula

Write \(w_i=2^{b_i}u_i\), \(u_i\) odd. At primitive frequency \(a/2^j\), \(a\) odd, weight \(i\) contributes:
* 1 if \(j\le b_i\);
* 0 if \(j=b_i+1\);
* \(2^{(1-3(j-b_i))/2}\,e_8(a u_i)\) if \(j-b_i\ge3\) is odd;
* \(2^{(1-3(j-b_i))/2}\,e_8(\chi_4(a)\chi_4(u_i))\) if \(j-b_i\ge2\) is even.

Here \(e_8(z)=e^{2\pi i z/8}\); this is the one-variable Gauss calculation used in the signed case, applied to the effective conductor. Multiply these factors and denote the result by \(C_j(a)\). In particular magnitudes at every frequency depend only on the valuation list \((b_i)\). The density defect \(D(z)\) is the sum of the real Fourier layers
\[
 L_j(z)=\sum_{a\bmod 2^j\ {\rm odd}} C_j(a)e^{-2\pi i a z/2^j}.
\]
The series is absolutely and uniformly convergent since for all large \(j\) the layer supremum is \(O(2^{(1-3r/2)j})\). Each \(L_j\) is rational-valued: it is the difference between the density read modulo \(2^j\) and that modulo \(2^{j-1}\), and both marginals count residues in a finite experiment.

For all \(j\ge3\) the primitive coefficients depend on \(a\) only modulo 8, so \(L_j\) is supported on \(2^{j-3}\mathbf Z_2\). For \(j\ge J_0=\max_i b_i+3\) all weights are active and the Gauss phases are unchanged under \(j\mapsto j+2\), giving
\[
 C_{j+2}(a)=2^{-3r}C_j(a),\qquad
 L_{j+2}(4z)=\lambda L_j(z),\quad\lambda=2^{2-3r}.
\]
The second identity follows by grouping the primitive residues by their class mod \(2^j\); there are four lifts of each.

## One finite annulus determines the entire tail

The low layers are locally constant at zero. For any \(J\ge J_0\) and \(z\in 2^J\mathbf Z_2\), subtract the value at zero, shift the large layers back two levels and obtain the exact identity
\[
 D(4z)-D(0)=\lambda(D(z)-D(0)).
\]
Also \(D(0)\) itself is rational and computable: use the finite prefix through \(J_0-1\), followed by the first two tail layers at zero divided by \(1-\lambda\). On the complement of \(2^J\mathbf Z_2\) and on the base annulus \(\mathcal A=2^J\mathbf Z_2\setminus2^{J+2}\mathbf Z_2\), only finitely many layers can contribute, since \(L_j\) vanishes when \(v_2(z)<j-3\). Thus each base region has a finite residue table for \(D\).

Every remaining nonzero point is in exactly one \(4^k\mathcal A\). For a cell \(U\) in the base annulus with value \(D_U\), the corresponding value and Haar measure on \(4^k U\) are
\[
 D(0)+\lambda^k(D_U-D(0)),\qquad 4^{-k}\mu(U).
\]
For the exact TV add half the finite outer integral and
\[
 \frac12\sum_{U\subset\mathcal A}\mu(U)\sum_{k\ge0}4^{-k}
      \left|D(0)+\lambda^k(D_U-D(0))\right|.
\]
Each inner series splits into at most two elementary geometric sums: the scalar inside the absolute value is monotone in \(k\) and has at most one sign transition. Any finite crossing can be found by exact rational comparisons. Hence this is an exact rational answer for arbitrary weights.

A congruence register attains full TV iff the density defect has a weakly constant sign on every cell of the register (equality case of the triangle inequality for the cell integrals). Therefore:
* If \(D(0)\ne0\), the density eventually has its sign on a whole ball about zero, and the remaining finite table gives an optimal finite register.
* If \(D(0)=0\) and the base annulus has only one weak sign, the same holds.
* If \(D(0)=0\) and the base annulus has both strict signs, then every congruence ball about zero has both on sets of positive measure, so no finite register is optimal.

This also finds the least sufficient depth in the finite cases by testing depths up to the one furnished by the finite table and the first uniform-sign ball.

## Equal-energy positive example

For both \((1,1,2,2)\) and \((1,7,2,2)\) the first two primitive levels vanish. For \(j\ge3\) the absolute coefficient is \(A_j=2^{5-6j}\). Let \(R_j(x)\) be the primitive dyadic Ramanujan sum, taking values \(2^{j-1},-2^{j-1},0\) as \(x\) is \(0,2^{j-1}\), or neither mod \(2^j\). The phases for the first weights are \(-1\) at every primitive frequency: for either parity of \(j\) the odd-reduced-conductor slots give \(e_8(2a)\) and the two other slots give \(e_8(2\chi_4(a))\). Its layers are \(-A_jR_j(z)\), nested toward zero. The \(j=3\) term controls the sign wherever there is any defect, since subsequent amplitude decays by \(2^{-5}\) and all supported points are divisible by 4. The total variation is \(A_3/2=2^{-14}\).

Changing one 1 to 7 makes the primitive phase \(i^a\) at either parity: the pair \(1,7\) cancels in both relevant mod-8 phase sums, leaving the two weights of valuation one. The layer becomes \(A_jR_j(z-2^{j-2})\). Each is on its own valuation shell, so TV is \(\frac12\sum_{j\ge3}A_j=1/16128\). The depth-\(K\) fraction for \(K\ge3\) is \(1-64^{-(K-2)}\). Direct modular convolutions through depth six reproduced both predictions and also the earlier \((2,1,1,1)\) case. These are local Haar laws, not independent finite-field trace assertions.
