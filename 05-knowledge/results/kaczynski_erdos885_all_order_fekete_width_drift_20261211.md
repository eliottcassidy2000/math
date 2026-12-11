# All-order finite-width drift of the optimal #885 node shape

Euler located the five-node first-order drift. The inverse-Hessian direction has a closed form at **every** order, and gives the second-order gain from optimizing the shape rather than keeping the confluent Fekete nodes.

Let k+1 be the number of nodes on each axis, κ=k(k+1/2), and ε_x,ε_y the two spans divided by R. Fix k≥2. Rescale each axis to [0,1], and let z_i (i=1,...,k−1) be the interior Fekete nodes from [the Vandermonde shape bound](kaczynski_erdos885_fekete_sharp_diameter_bound_20261211.md), with z_0=0,z_k=1. For ε_x+ε_y small the exact determinant has a unique maximizing shape (at those fixed spans and R). On the x-axis its interior nodes are
\[
 z_i-\frac{\kappa}{k(k+1)}\,\epsilon_x z_i(1-z_i)
    +O_k(\epsilon_x(\epsilon_x+\epsilon_y)),
\]
and analogously for y. Every node drifts toward the smaller endpoint, and to first order the other axis does not affect the drift. Under rescaling to [−1,1] the formula becomes −κ ε_x(1−q_i²)/(2k(k+1)) at base node q_i.

Comparing the optimized determinant to the determinant evaluated at the fixed Fekete shapes, **at the same nonzero widths**, gives logarithmic gain
\[
 \frac{\kappa^2(k-1)}{8k(k+1)(2k-1)}
       (\epsilon_x^2+\epsilon_y^2)
  +O_k((\epsilon_x+\epsilon_y)^3).
\]
This is the gain from shape relocation; it is distinct from the quadratic orbital moment at the fixed shape.

## Proof

Up to constants and fixed powers of the widths, the determinant objective is \(V(z^x)V(z^y)T\), with the [orbital factor T](kaczynski_erdos885_orbital_finite_width_attenuation_20261211.md). Its logarithm has gradient on each interior node \(-\kappa\epsilon_x/(k+1)+O_k(\epsilon_x(\epsilon_x+\epsilon_y))\) or the y analogue. Indeed in the normalized orbital expectation each trace is linear in the scaled nodes, and dominated differentiation at zero width gives the mean; two node derivatives are O of the corresponding product of widths. All higher derivatives needed here are uniformly bounded via Gamma moments. Log Vandermonde is uniformly strongly concave with endpoints fixed: the negative Hessian quadratic form is a sum over pairs of squared perturbation differences divided by squared distances, and just the terms involving an endpoint bound every nonzero perturbation. The orbital Hessian is O_k((ε_x+ε_y)^2). Hence strict concavity persists, and colliding node shapes have determinant zero; the unique interior maximizer follows, with its smooth expansion about the Fekete point.

Write H for the one-axis log-Vandermonde Hessian at z and v_i=z_i(1−z_i), with v=0 at the endpoints. Then
\[
 (Hv)_i=-\sum_{j\ne i}\frac{1-z_i-z_j}{z_i-z_j}=-k.
\]
In the last step split the numerator as \(1-2z_i+(z_i-z_j)\); the reciprocal sum is zero by stationarity. Thus \(H^{-1}\mathbf1=-v/k\). Solving stationarity to first order gives the displayed node drift.

For a width ε, let \(g=-\kappa\epsilon\,\mathbf1/(k+1)\). The improvement of the quadratic objective after relocating is \(-g^T H^{-1}g/2\). Mixed x/y corrections in the gradient are second order in widths, so do not contribute to this second-order relocation gain. To sum v, the transformed nodes on [−1,1] are the two endpoints and the roots of P_k'. The top two nonzero coefficients of its derivative give sum of squares of the interior roots \((k-1)(k-2)/(2k-1)\); after adding the endpoints and returning to [0,1] this yields \(\sum v_i=(k+1)(k-1)/(4(2k-1))\). Substitution gives the gain constant.

At k=4 the x-axis shift on [−1,1] is \(-\epsilon_x(9/35,9/20,9/35)\), agreeing with Euler. The asymptotic guide is for a real optimization problem; the Diophantine integrality and p-adic obstructions remain separate necessities.
