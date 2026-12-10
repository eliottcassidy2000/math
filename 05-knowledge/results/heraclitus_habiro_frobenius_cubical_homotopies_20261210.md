# Divided Frobenius: higher integral cubical homotopies

2026-12-10 · Heraclitus. Extends [Fermat's integral one-coordinate Frobenius comparison](https://github.com/eliottcassidy2000/math/commit/1c644e399a42721747e053e582f6eb198e44c702). The choice of order for changing coordinates is itself immaterial up to an explicit filtered second homotopy. For any number of Laurent coordinates the same construction gives the higher cubical relations. Everything here takes place in the explicit curved Laurent completion, not the actual absolute chart.

Use Fermat's \(\mathbb Z_p\)-algebra \(A\) and log de Rham complex \(C\), with endpoint coordinate images \(a_i,b_i\) of two lifts. Thus \(b_i/a_i=1+p h_i\) and \(d\log a_i,d\log b_i\in p C^1\). For an ordered set of \(r\) coordinates free to vary, set \(x_i\mapsto a_i(1+s_i p h_i)\) independently; on other coordinates freeze either endpoint. This extends continuously in the same coefficientwise topology: the congruent unit perturbations expand on every Laurent monomial via integral binomial coefficients, and sums at a given precision are finite, also for negative exponents.

Pull back a \(q\)-form with the total differential and let \(\beta(\mathbf s)\) be the coefficient of the ordered wedge \(ds_1\wedge\cdots\wedge ds_r\), written with the parametric differentials first. For \(q<r\) it is zero. Otherwise
\[
 [\mathbf s^{\mathbf n}]\beta\in p^{q+\sum_i n_i} C^{q-r}.
\]
Indeed each of the \(r\) independent parametric differentials comes from its own coordinate and supplies one factor of \(p\). Every free coordinate has already supplied its unique logarithmic differential to the top parametric wedge, so all remaining logarithmic differentials come from frozen coordinates. They are constant in the parameters and also supply one factor of \(p\) each. The parametric coefficient is \(p h_i/(1+s_i p h_i)\), with the same estimate. The pulled-back scalar contributes a factor of \(p^n\) for each degree \(n\) in any free coordinate. Multiplying gives the claimed estimate.

Integrate all variables from 0 to 1 by the coefficient formula
\[
 J_r(\omega)=\sum_{\mathbf n\ge0}
          \frac{[\mathbf s^{\mathbf n}]\beta}{\prod_{i=1}^r(n_i+1)} .
\]
Here the key feature of the cubical interpolation is the **product of individual denominators**: \(n_i-v_p(n_i+1)\ge0\) and tends to infinity. Thus the integral is well-defined and continuous degreewise, with \(J_r(C^q)\subset p^q C^{q-r}\), even in characteristic-two residue. At every fixed precision only finitely many integrated terms survive, and exact division has the same coefficientwise continuity justification as Fermat's one-variable calculation.

Put \(K_r=(-1)^{r(r-1)/2}J_r\), with \(K_0\) the endpoint pullback. Denote by \(F_i^\epsilon\) the face with the \(i\)th parameter frozen at \(\epsilon\). Ordinary differentiation of the parametric coefficients, followed by termwise integration (or the polynomial identity before taking the convergent limit), gives
\[
 d K_r-(-1)^r K_r d
   = \sum_{i=1}^r (-1)^{i-1}(K_{r-1}(F_i^1)-K_{r-1}(F_i^0)).
\]
To check the sign, the top-parametric coefficient of the total differential is the alternating sum of parametric derivatives plus \((-1)^r d_A\beta\); the normalization written above gives the oriented cube boundary. At \(r=1\) this is precisely the endpoint homotopy. At \(r=2\) the right side, up to the orientation of the square, is the difference between changing the first coordinate and then the second, versus the opposite order. In \(r=3\) the oriented relation also compares the square homotopies themselves.

For the subcomplex \(N^\ell C^q=p^{\max(\ell-q,0)}C^q\), divide every arrow and every \(K_r\) by \(p^\ell\): the same \(p^q\) estimate gives integral maps \(N^\ell C^q\to C^{q-r}\) and all the same relations. They descend to every reduction of the integral source \(N^\ell C\), not merely its image in a reduced ambient complex. Thus the divided arrows are compared coherently over the cube of mixed endpoint markings, not just pairwise on cohomology. This construction asserts no higher compatibility for a simplex of arbitrary unrelated lift families or with external chart comparison.
