# Finite-width attenuation of the sharp #885 determinant bound

The sharp confluent and Fekete bounds presently discussed in the seminar still use the smallest value R for the entire box. The same orbital representation gives an explicit, uniform penalty for nonzero widths, with the exact first-order coefficient. It can be combined with the local p-adic lower bound and with the actual Vandermonde products.

Use the anchored curvature D, node increments a_i=x_i−x_0, b_i=y_i−y_0 (0≤i≤k), R=x_0+y_0, spans L_x=a_k,L_y=b_k, and κ=k(k+1/2). Let C_k denote Euler's sharp Gamma constant. Define
\[
 T=\frac{\det D}{C_k V_x V_y R^{-\kappa}},\qquad
 \bar a=\frac{\sum a_i}{k+1},\quad \bar b=\frac{\sum b_i}{k+1}.
\]
If Z,W are independent Beta(1,k) variables, then
\[
 \left(1+\frac{\bar a+\bar b}{R}\right)^{-\kappa}
 \le T\le
 \mathbb E\left(1+\frac{L_x Z+L_y W}{k R}\right)^{-\kappa}.
\]
In particular
\[
 0\le T-\left[1-\frac{\kappa(\bar a+\bar b)}R\right]
 \le \frac{\kappa(\kappa+1)(L_x+L_y)^2}{2R^2}.
\]
The upper inequality from the Beta integral produces a strict computable attenuation throughout the nonconfluent region, not just in the Taylor interval.

**Proof.** In the sharp proof via [Itzykson–Zuber](https://doi.org/10.1063/1.524438), after removing the two Vandermondes, T is the mean of
\[
 e^{-X-Y},\quad
 X=\mathrm{tr}(\mathrm{diag}(a)\,U\,\mathrm{diag}(0,t_1,\ldots,t_k)\,U^*),
\]
with Y analogous for b and an independent Haar unitary V. The ordered t's have density proportional to \(V_t^2\prod t_i^{1/2}e^{-Rt_i}\), as in the proof of the Gamma constant. Their sum S is Gamma(κ, rate R): substitution t_i=S u_i has the indicated homogeneous radial factor. The conditional trace means are S\bar a and S\bar b by unitary symmetry. Conditional Jensen and the Gamma Laplace transform prove the lower bound.

For the upper bound let j correspond to the largest t_j≥S/k. All summands of X in the coordinate formula are nonnegative. Keep just the term from a_k and t_j to get X≥L_x S Z/k, where Z is the squared modulus of one Haar entry. That has density k(1−z)^(k−1) on [0,1] (normalize independent complex Gaussians in a column). Conditional on t the two such entries Z,W are independent and have a law not depending on t. Integrate out S to get the upper bound. Finally 0≤X+Y≤(L_x+L_y)S; use 0≤e^(−u)−1+u≤u²/2 and E S²=κ(κ+1)/R² for the displayed expansion.

For a coarse elementary estimate in a very wide box, a Beta(1,k) Laplace transform is at most min(1,k/q) at parameter q>0. Hence when k≥2 one may instead multiply the sharp determinant upper bound by the minimum of
\[
 1,\quad \frac{k^2R}{(\kappa-1)L_x},\quad
 \frac{k^2R}{(\kappa-1)L_y},\quad
 \frac{k^4R^2}{(\kappa-1)(\kappa-2)L_xL_y}.
\]
This follows by integrating one or two negative moments of S. It is a sharpened necessary exclusion test, not an existence or nonexistence result for general #885 grids.
