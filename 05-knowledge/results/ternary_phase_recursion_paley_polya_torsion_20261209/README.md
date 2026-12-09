# The phase bit that turns a planar walker into a three-dimensional one

This extends the [27-word Berggren microcosm](../berggren_27_catalan_petersen_closure_20261208/README.md) and the [seven-port Paley–Moore chart](../paley27_moore7_pollock_three_five_20261209/TRIANGLE_PORTS.md). The new exact comparison is a family of random walks that all have the same one-step marginals and use the same finite tournament deck, but sit on different sides of the recurrence threshold.

## 1. Three Paley directions and two senses

A nonzero-trace element \(t\) of \(\mathbb F_{27}\) and its two Frobenius translates form a basis over \(\mathbb F_3\): write \(\sigma x=x^3\). We have \((\sigma-I)^3=0\) and \((\sigma-I)^2t=(1+\sigma+\sigma^2)t=\operatorname{Tr}(t)\ne0\). A vector at the top of a length-three nilpotent chain is cyclic, proving the basis statement. Use t from either nontrivial triangle-completion packet in the Paley chart. Its character is −1, so \(-t,-t^3,-t^9\) are square directions and the positive coordinate edges follow actual tournament arcs. Negative moves follow the converse. The second packet marks the negative directions under the earlier rebase/converse dictionary; the fixed port can be a hold. We do not orient both senses as arcs of one tournament.

Lift to \(X_n\in\mathbb Z^3\). At each time choose one of the three coordinate axes uniformly and independently. Its increment is \(\sigma_n e_i\), where the sign chain starts fair and repeats its previous sign with probability \(\epsilon\), flipping with probability \(1-\epsilon\). Thus the position increment at every step is marginally uniform on the six oriented directions, independent of epsilon. The 27-site quotient sees exactly the same admissible six labelled comparisons in its two converse charts. The change is in their **temporal coupling**. Its height phase modulo three can already read a defect: two consecutive moves have change zero precisely when the signs differ, and otherwise change \(\pm2\), nonzero modulo three.

## 2. Alternation gives a literal planar honeycomb

When \(\epsilon=0\) and the starting sign is positive, the height \(\sum_i X_i\) alternates between 0 and 1. Reflect if the initial sign is negative. These two layers, with edges of the walk, form a honeycomb. For a literal planar realization take unit vectors \(v_1,v_2,v_3\) at mutual angle \(120^\circ\) and send \(x\mapsto\sum x_i v_i\). The norm of a difference is
\[
 \left\|\sum d_i v_i\right\|^2=
 \tfrac32\sum d_i^2-\tfrac12(\sum d_i)^2.
\]
On a single layer nonzero differences have squared length at least 3. Between layers squared length one occurs exactly for \(d=\pm e_i\). The map is injective on the two layers, since its real kernel is the common diagonal, and an integer diagonal vector cannot shift height by 1. Thus this is an **induced** unit-distance honeycomb, not just a schematic picture. Two steps act on a triangular lattice by \(e_i-e_j\): there are six nonzero directions and three ordered holds out of nine. The planar walk is recurrent. With any \(0<\epsilon<1\) the lift instead has access to all three spatial directions and is transient, as the next calculation shows.

## 3. Exact logarithmic crossover

Let \(f(\theta)=(e^{i\theta_1}+e^{i\theta_2}+e^{i\theta_3})/3\), \(a=\Re f,\ b=|f|^2\). The sign transfer matrix is the product of \(\operatorname{diag}(f,\bar f)\) and the symmetric two-state sign transition. With a factor \(z\) per step, the Fourier transform of the occupation generating series is exactly
\[
 \frac{1+z(1-2\epsilon)a}{1-2z\epsilon a+z^2(2\epsilon-1)b}.
\]
This follows by inverting the two-by-two matrix and using the stationary sign weights \(1/2,1/2\). For fixed \(\epsilon\in(0,1)\) the integral at z=1 gives \(G_\epsilon(0)=\sum_{n\ge0}\mathbb P(X_n=0)\). Indeed the denominator at z=1 is
\[
 (1-2\epsilon)(1-b)+2\epsilon(1-a).
\]
For \(\epsilon\le1/2\) it is bounded below by \(2\epsilon(1-a)\); for \(\epsilon\ge1/2\) use \(1-b\le2(1-a)\) to bound it below by \(2(1-\epsilon)(1-a)\). The corresponding z<1 bound has an additional nonnegative constant \((1-z)(1+z(1-2\epsilon))\) and bounds comparable to \(1-a\) for \(z\ge1/2\). The only singularity of this 3D majorant is the integrable \(|\theta|^{-2}\) one at zero. Thus the Abel limit equals the finite Green function. At epsilon 1 height is monotone in each sign sheet and G=1. At epsilon 0 the exact even-time return transform is \(b^n\), so the integral diverges at a transverse two-dimensional singularity, equivalent to the standard planar recurrence argument.

In fact
\[
 \boxed{G_\epsilon(0)=\frac{3\sqrt3}{4\pi}\log(1/\epsilon)+O(1)
 \qquad(\epsilon\downarrow0).}
\]
For the coefficient, use \(u=\theta_1-\theta_3,v=\theta_2-\theta_3,w=\theta_3\) on the torus. Put \(Q=1-b\), independent of w. Its only zero in \((u,v)\) is (0,0) and its quadratic term is \((u^2+v^2+(u-v)^2)/9\), of determinant \(1/27\). On \(Q\ge\epsilon\), average over w: the numerator has mean 1 and the difference from \(1/Q\) inside the averaged integrand is \(O(\epsilon/Q^2)\), using the lower bound \(D\ge Q/2\) for small epsilon. Its u,v integral is bounded. On \(Q<\epsilon\), the w-denominator is \(A-B\cos(w+w_0)\), \(A=(1-2\epsilon)Q+2\epsilon,\ B=2\epsilon\sqrt b\). The mean reciprocal \(1/\sqrt{A^2-B^2}\) is at most \(C/\sqrt{\epsilon Q}\), which again integrates to O(1). The singular integral of \(1/Q\) over \(Q\ge\epsilon\), with normalized two-dimensional Haar measure, is \((4\pi\sqrt{1/27})^{-1}\log(1/\epsilon)+O(1)\). This proves the coefficient.

This is an exact [Pólya-type recurrence split](https://pages.uoregon.edu/dlevin/polya.pdf) with the one-step laws held constant. A positive density of defects in a *deterministic* sequence is not claimed sufficient; the sign law and correlations are part of the theorem. In particular this is not a probabilistic proof of Collatz.

## Companion results and replay

- [Plane and escape](PLANE_AND_ESCAPE.md): exact induced unit-distance embeddings for the ternary quotient and Berggren tree, and the distinct roles of intrinsic recurrence, TREE(3), compact fixed points and proper Jacobian inversion.
- [Torsion ports](TORSION_PORTS.md): the non-split 27-site Frobenius flag, a literal seven-port dictionary on elliptic 3-torsion, and the full `(Z/18)^2` group over the field of 343 elements.
- [Replay](replay.js): checks all 324 curve points by finite-field group arithmetic, the nine-site torsion plane and its three fixed points, and illustrates the proved Green asymptotic by numerical integration. The proof of the logarithmic coefficient is independent of that quadrature.


## Why this switch occurs specifically at three directions

The same two-state resolvent applies to d independent coordinate directions by replacing \(f\) by their uniform character average. At perfect alternation, \(1-|f|^2\) vanishes quadratically transverse to the common-angle circle, so the active dimension is \(d-1\) (d=1 simply gives a periodic two-site walk). For \(0<\epsilon<1\), the denominator is bounded above and below by fixed positive multiples of \(1-\Re f\), using \(1-|f|^2\le2(1-\Re f)\); its only zero is quadratic of full dimension d. The numerator is positive near that zero. Thus perfect alternation is recurrent exactly for d≤3, while nonzero stochastic leakage is recurrent exactly for d≤2. **Three is the unique direction count at which this phase edit crosses the recurrence threshold.** The 27-site field model then uses ternary residues on those three axes, rather than stipulating 27 by numerology.
