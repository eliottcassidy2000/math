# Higher location moments of the critical spine have Gamma limits

Use the [critical finite marked-spine law](https://github.com/eliottcassidy2000/math/blob/3816c7ea5dfbb8fccb91370606eab9ffe5bf60a1/research/weil-project03-joint-piece-count-barycentre-transform.md): the pieces have masses a_i summing to one and location marks v_i in [0,d]. The first location moment is logarithmic and asymptotically Gaussian after centering. The higher moments have a different law. For any real p>1, put
```
Q_p(d)=d^(1−p) Σ_i a_i v_i^p.
```
Then Q_p(d) tends to **Gamma(shape 2/(p−1), rate 1)** as d grows. In particular the quadratic location moment divided by d tends to Gamma(2,1). The convergence is joint at any finite list of exponents, and the limiting covariances are 4/(p+q−2). This is the growing-window limit of the critical spine, not a simultaneous limit in the original rare load threshold.

## The small-piece field at the far end of the window

The marked simplex weight at total one, for k exchangeably ordered points, is the product of 2 exp(−a_i v_i) divided by k! Z_d, with Z_d=2d+d². More generally the unnormalized mass density of all positive-length configurations at total w>0 is H_d(w)=2d+d²w: the Laplace transform of the single-piece integrated weight is 2 log(1+d/u), and exponentiating leaves the constant atom term and the transform of H_d. Retain that unit atom at total zero.

Set z=d a and s=v/d, so the change of variables has unit Jacobian. On any bounded size interval ε≤z≤B the rescaled point process converges to the Poisson field
```
2 exp(−zs) dz ds,     z>0, 0≤s≤1.
```
Indeed, inserting j distinct points gives the product of their marked weights times H_d(1−Σz_i/d)/Z_d. For fixed j and d>jB the zero-total atom cannot occur and the extra factor tends uniformly to one. The ordered factorial moments on bounded sets thus converge to those of the stated Poisson process, which determine the law. This argument conditions on the total in the critical window, rather than treating the whole window as unconditioned.

For Q_p the integrand in the new coordinates is z s^p. Contributions from z<ε have uniformly bounded mean O(ε²), using the one-point factor H_d(1−z/d)/Z_d≤1. Contributions from z>B have mean O(B^(1−p)): integrate 2 z s^p exp(−zs) over s first, bounding it by 2 Γ(p+1) z^(−p). The one-point atom at z=d, where the configuration consists of one piece, has density 2d exp(−ds) ds/Z_d and contributes o(1) to the mean. These bounds remove both cutoffs for any finite list of p>1.

## Joint law and the first-moment boundary

In the limiting field the Laplace transform for parameters θ_j≥0 is
```
log E exp(−Σ θ_j Q_(p_j)) =
  2 ∫₀¹ [1/(s+Σ θ_j s^(p_j))−1/s] ds.
```
For one exponent, substitute w=s^(p−1) to get −[2/(p−1)] log(1+θ). Differentiating the joint transform gives covariance 4/(p+q−2). This is the same kernel as the [tilted-interior Gamma field](https://github.com/eliottcassidy2000/abstract-structures/blob/fdd8feba2b725097f281c6172c516ccffc3b1a6d/research/project03-tilted-interior-root-zoom-poisson-field.md), after changing location units and restricting s to [0,1]; its role here is to control a weighted observable under a unit-mass bridge. The p=1 integrability failure explains why substituting that exponent into the formula cannot reproduce the first-moment Gaussian theorem.
