# Suspended transfer tests retain a nonzero inverse-limit obstruction

2026-12-10. [Shannon's twisted-transfer calculation](https://github.com/eliottcassidy2000/math/blob/ffa7b72984fd487db087abe567ad82b2fb291d2d/05-knowledge/results/absolute_habiro_twisted_transfer_derived_axis_20261210.md) shows that the finite-support direct Koszul limit has zero homology in every fixed degree: the surviving eigenfiber moves progressively upward. This note considers a different, marked limit that keeps that top degree fixed. It retains the simultaneous eigenfamilies, and in addition a genuine inverse-limit obstruction, even when there is no simultaneous eigenfamily.

Let \(C=c_0(I,\mathbb Z_p)\) be the admissible coefficient module on the protected axis after dividing its indices by p−1, so I consists of positive integers prime to p. Let \(q_1,q_2,\ldots\) be distinct allowed transfer primes with arbitrary rates \(\lambda_i\in p\mathbb Z_p\), and \(D_i=T_{q_i}-\lambda_i\). Let \(K_r\) be the homological Koszul complex on \(D_1,\ldots,D_r\) with coefficients C, placed in *cohomological* degrees \(r-j\) for original homological degree j. The transition \(K_{r+1}\to K_r\) is projection onto the terms containing the \((r+1)\)-st exterior generator, then deletion of that generator. Equivalently tensor with the two-term factor and project to its degree-one homological term; after the chosen reindexing this is a cochain map with the tensor sign convention.

Then \(H^0(K_r)=E_r=\bigcap_{i\le r}\ker D_i\), with no other cohomology (the finite transfer calculation). The transition on H⁰ is the inclusion \(E_{r+1}\subset E_r\). Consequently
\[
 H^0(R\varprojlim K_r)=\bigcap_r E_r,\qquad
 H^1(R\varprojlim K_r)=\varprojlim{}^1 E_r,
\]
and all other degrees vanish. Here \(R\varprojlim\) is the ordinary derived inverse limit of the countable tower of \(\mathbb Z_p\)-linear complexes. The simultaneous eigenfamily criterion is the former: a nonzero family exists exactly when \(\lambda_i\to0\) p-adically, and is then a product along the prime powers times an arbitrary admissible family on indices prime to all these primes. The latter is always nonzero for an infinite set of transfer primes, including when the former vanishes.

## An obstruction immune to the choice of nonunit rates

The finite Euler-product formula identifies \(E_r\) with c_0 families on the indices prime to \(q_1,\ldots,q_r\). Reduction modulo p in ambient C is faithful on \(E_r/pE_r\): if a family is p-divisible coordinatewise then its quotient remains admissible and satisfies the same eigen equations. Since each \(\lambda_i\) is a nonunit, this reduction is exactly the finite-support \(\mathbb F_p\)-family on those prime-free indices, extended by zeros to the rest.

For each r choose \(a_r\in E_r\) whose reduction is \(e_{q_{r+1}}\); this is possible by extending the base function on the q-free indices. The countable-tower difference map for lim¹ is \(x\mapsto(x_r-x_{r+1})_r\) with the indicated inclusions. If \(a\) were in its image, reduce a putative solution modulo p. For any \(i\ge1\), telescope from level 0 to level i: the coefficient of \(e_{q_i}\) in \(x_0\) must equal 1, since \(x_i\) vanishes at \(q_i\), and among \(a_0,\ldots,a_{i-1}\) just \(a_{i-1}\) contributes there. Thus \(x_0\bmod p\) would have infinitely many nonzero entries, contradicting c_0. This gives a concrete nonzero lim¹ class with no spectral decay assumption. The two-term product model for derived inverse limit gives the cohomology assertions directly.

The difference from the finite-support direct limit is structural. These inverse transitions remember the top exterior mark before forgetting a prime, rather than inclusively adding a prime in the old degree. There is no claim that this is a canonical analytic Habiro comparison; it is a precise alternative test on the explicit axis.

## Exact shape of the inverse-limit obstruction

Let \(\rho_i\) on C restrict to \(q_i\)-free indices and extend along the q_i-powers using \(\lambda_i^j\). These are commuting norm-at-most-one projections (use the p-adic supremum norm), with \(E_r=\rho_1\cdots\rho_r C\). Put \(F_r=E_r\cap\ker\rho_{r+1}\) for r≥0. Then \(E_r=F_r\oplus E_{r+1}\), so \(C/E_r=\bigoplus_{j<r}F_j\), compatibly with truncation. The exact sequence of towers \(0\to E_r\to C\to C/E_r\to0\) gives
\[
 \varprojlim{}^1 E_r=\left(\prod_r F_r\right)/\delta(C),
 \qquad
 \delta_r(f)=(1-\rho_{r+1})\rho_1\cdots\rho_r f.
\]
The product uses no uniform convergence assumption. Its submodule \(c_0(F_r)=\{(z_r):\|z_r\|\to0\}\) is contained in \(\delta(C)\): the sum of the z_r in C converges and has precisely these projected components by the nested direct decompositions.

Let B be the submodule of C supported on indices free of every q_i, and put \(J=\delta|_B\). Every function supported away from these blocked indices has \(\delta_r(f)\to0\): finite-support functions there are killed by finitely many of the projections \(\rho_i\), and approximate the whole submodule in supremum norm. Thus
\[
                    \delta(C)=c_0(F_r)+J(B).
\]
For b∈B, the norm of \(J_r(b)\) is exactly \(|\lambda_{r+1}|_p\|b\|\). Indeed before applying \(1-\rho_{r+1}\) the function is supported on q_(r+1)-free indices; the output is its negative eigen-extension on the positive q_(r+1)-powers. The first such power already attains the bound, while earlier prime factors multiply the values by quantities of norm ≤1. Therefore when \(\lambda_i\to0\), the full answer simplifies to \((\prod F_r)/c_0(F_r)\). When the rates do not tend to zero, \(J(B)\) injects into this quotient and exactly that submodule must be divided out. This identifies the moving transition solution and not just one obstruction witness.
