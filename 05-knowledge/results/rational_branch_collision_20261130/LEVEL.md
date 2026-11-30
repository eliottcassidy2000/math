# Degrees of a fourth map, the level-88 pairing, and a fixed stress net

## A split pair forces both rational Weierstrass points into one fiber

**PROVED.** Write the twelve branch points of the genus-five seed as the zeros of
\[
D=UVAB,\quad U=t^4+1,\quad V=t^4+6t^2+1,\quad
 A=t^2+2t-1,\quad B=t^2-2t-1 .
\]
These four factors are irreducible over \(\mathbb Q\). For instance \(U=\Phi_8\), and \(V\) has a root \(i(1+\sqrt2)\) whose four conjugates under \(\mathbb Q(i,\sqrt2)/\mathbb Q\) are distinct. Let \(q\) be any binary quadratic form with distinct rational roots \(a,b\), including infinity, and any nonzero rational scalar. The complementary hyperelliptic curve \(C_q:y^2=Dq\) has genus six. The inherited three elliptic factors survive pullback. By the two quadratic characters, a fourth rational copy exists exactly when \(C_q\) admits a nonconstant rational map to \(E:y^2=x^3-36x\). The rational point over \(a\) allows us to recover such a curve map from a Jacobian quotient. [Character decomposition and seed maps](../hopf_pullback_socket_metagraph_20261130/PULLBACK.md)

Translate any such map \(f\) by its value on the Weierstrass point over \(a\) so this point maps to the origin. The hyperelliptic involution now acts by negation on \(f\), since the two points of each hyperelliptic fiber sum to twice that Weierstrass point in the divisor class group. On quotient lines we obtain a degree-\(d\) rational function \(R=P/Q\), where \(d=\deg f\). The four points \(\infty,0,6,-6\) are rational and correspond to the four 2-torsion points of \(E\). The support of the odd multiplicities in their four fibers is exactly the branch set of \(Dq\), by pulling back the Kummer equation \(y^2=x(x-6)(x+6)\). The extension it generates is the full quadratic extension of \(\mathbb Q(t)\), since a nonconstant map from the projective line to an elliptic curve is impossible.

Each fiber has total degree \(d\). At odd \(d\), each of the four must contain an odd-degree Galois orbit occurring with odd multiplicity. There are only two such orbits, \(a,b\). Thus \(d\) is even, and \(a,b\) belong to the same fiber, which we normalized to \(\infty\). In particular the rational two-torsion class \([W_a-W_b]\) lies in the kernel of every rational elliptic quotient to this target. The fourteen branch points imply \(4d\ge14\). For \(d=4\), each of \(U,V\) fills one entire fiber. A target coordinate change therefore gives \(R=cU/V\). This degree-four function is invariant under \(t\mapsto-t,1/t\), which generate a group of order four. A rational point with trivial stabilizer lies in an orbit of four rational points with the same local degree. The exceptional rational orbits are \(\{0,\infty\}\) and \(\{1,-1\}\), each with stabilizer two and even ramification degree in this quotient. Neither case can give precisely two rational points of odd multiplicity. This rules out degree four at **all** split branch heights.

## The collision at 5 excludes degree six at every height

**PROVED using the finite-exact pencil enumeration below.** Any possible fourth rational quotient for a rational split pair requires a map of **even degree at least eight** from \(C_q\) to \(E\). At degree eight, all four roots of \(AB\) must map to the same 2-torsion point, and at least one of the four target 2-torsion fibers contains no Weierstrass point.

By the [split-pair obstruction](../hopf_branch_prym_torsion_tiers_20261130/README.md), \(a,b\) reduce to the same \(r\in\mathbb P^1(\mathbb F_5)\). The seed \(D\) has good reduction there and has no rational branch value at 5. The complementary curve has, after removing a scalar of odd valuation via a ramified quadratic extension if necessary, a nodal model with special equation \(y^2=uD L_r^2\), where \(u\) is a unit and \(L_r\) is the homogeneous linear form vanishing at \(r\). The normalization is a smooth genus-five curve. There is exactly one geometric node and no other singularity of the special fiber. Locally at the collision, absorb the square root of the smooth unit after étale localization and complete the square in the two nearby linear factors. The resulting surface has equation \(xy=\pi^{2n}\) up to a unit, with \(n\) the valuation of the difference of the two branch coordinates. A chain of rational components resolves the node. One may change the integral coordinate near infinity without changing the original quotient line.

The elliptic target has good reduction. Resolve the graph of the rational map from the regular surface model to its smooth proper elliptic model, using point blowups if necessary. Every additional exceptional curve is rational and maps constantly to the elliptic special fiber. The degree of the pullback of the zero-section line bundle on a fiber is constant by flatness. Its entire special-fiber degree is therefore carried by the genus-five component, which has multiplicity one. Thus the specialized map on the normalization still has degree \(d\), including any inseparable degree. The original coordinate \(t\) has degree two there. Normalize the coefficient vectors of the two binary forms \(P,Q\) simultaneously to be 5-integral and primitive. Their reduction on the \(t\)-line must have degree \(d\), by composing the specialized map with the degree-two target quotient. In particular they have no common root, including at infinity. The projective coefficients of \(R\) reduce in \(\mathbb F_5\) even if an extension was used to construct the curve model. Changes in the unit \(u\) or its squareclass do not affect these necessary conditions.

To enumerate, distribute the **four rational factors** \(U,V,A,B\) in all \(4^4\) ways among the four ordered forms
\[
                    Q,\quad P,\quad P-6Q,\quad P+6Q .
\]
In characteristic zero each of them is a scalar times the product assigned to it times a binary square, with the additional factor \(q\) in \(Q\). Their projective reductions still have these forms because the primitive factors and a primitive square each retain their full homogeneous degree, and coprimality prevents any fiber form from reducing identically to zero. At 5 the added factor becomes \(L_r^2\) up to scalar. For a forced part \(H\) list every projective form \(HS^2\) of degree \(d\) over \(\mathbb F_5\). Choose candidate forms for the two smallest lists, discard common factors, try the four relative nonzero scalars, and test the other two fiber forms in their required lists. This enumerates every pencil: two distinct target values determine the numerator and denominator up to the one common scalar. The use of primitive *rational* factors before reduction preserves the Galois-orbit restrictions from characteristic zero.

| Common residue \(r\) | 0 | 1 | 2 | 3 | 4 | ∞ |
|---|---:|---:|---:|---:|---:|---:|
| Distinct degree-six pencils | 0 | 0 | 0 | 0 | 0 | 0 |
| Distinct degree-eight pencils | 14 | 14 | 14 | 14 | 14 | 14 |

At 5 the twelve original roots split into six quadratic orbits. As a hostile control, distributing those six local orbits independently yields **16 degree-six pencils at each of the six possible common residues**. They all violate the grouping of Frobenius orbits imposed by the rational quartics. This pinpoints the arithmetic reason for the degree bound.

The 33 surviving allocations across the degree-eight rows always put \(A,B\) together and leave one finite fiber empty of Weierstrass points. The infinity fiber contains \(a,b\) by construction. One positive control at \(r=0\) has \(P=1+t^4+t^8\), \(Q=t^2+t^6\). Directly in \(\mathbb F_5[t]\),
\[
             PQ(P-6Q)(P+6Q)=D\,[t(t^4-1)^2]^2 .
\]
This is an actual map on the limiting normalization. Its unique normalized local lift keeps the old squareclass. The exact test also eliminates the other degree-eight possibilities. [Explicit lift](LIFT.md) · [Degree-eight classification](HENSEL.md) Run `python3 level.py` to reproduce the projective enumeration and the independent polynomial identity.

## Level 88 measures the new direction

**PROVED.** Let \(v_j:J_0(88)\to E_{11}=X_0(11)\) be the four degeneracy maps on Jacobians, induced by \(z\mapsto 2^jz\), \(0\le j\le3\). Using the canonical polarizations, the integer matrix of \(v_i v_j^\vee\) is
\[
G=\begin{pmatrix}
12&-8&2&2\\
-8&12&-8&2\\
2&-8&12&-8\\
2&2&-8&12
\end{pmatrix}.
\]
On the generic moduli fiber a cyclic 8-isogeny is a nonbacktracking length-three path of 2-isogenies. The 11-subgroup transports uniquely at each step. Fixing a vertex in the path gives twelve choices. Fixing the subpath between vertices \(i,j\) leaves 4, 2, 1 choices of completion at distances 1, 2, 3. The cyclic correspondences at these distances are \(T_2, T_2^2-3, T_2^3-5T_2\). The first subtraction removes the three two-step returns at a fixed vertex. The second follows from extending a length-two nonbacktracking segment and subtracting the two forbidden returns per one-step segment. On level 11 the eigenvalue of \(T_2\) is \(-2\). This gives the displayed pairing. [Degeneracy maps, Diamond–Im §7.3](https://wstein.org/msri06/refs/Diamond-Im-Modular_forms_and_modular_curves.pdf) · [Level-11 form and Fourier coefficients](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/)

The leading \(3\times3\) block has determinant 400. The full determinant is 2000. In \(\operatorname{Hom}\otimes\mathbb Q\), the part of the fourth map orthogonal to the first three is \(v_3+v_2+v_1/2\), of norm five for this pairing. The two maps from level 88 down to 44 pull the old three directions to \((v_0,v_1,v_2)\) and \((v_1,v_2,v_3)\). Their intersection is exactly the two displayed common directions. In the hyperelliptic problem the degree-two pullback likewise preserves the first three, since trace after pullback is multiplication by two. For a candidate fourth map \(g\) on the common cover, the direction to test is \(g-g\circ\sigma\) modulo constants, for the parameter-cover involution \(\sigma\). A nonzero differential there proves independence. The genus-six map criterion above is the resulting anti-invariant test. The level-88 example supplies the method of isolating the new direction and has a different elliptic target.

## Exactly the same isothermal net for colliding and noncolliding pairs

**PROVED in the local linear elasticity model.** Given any distinct finite rational branch values \(a,b\), take the rational parameter
\[
             Z_{a,b}(z)=\frac{a-bz^2}{1-z^2}
                       =b+\frac{a-b}{1-z^2}.
\]
Its critical values are \(a,b\), attained at \(0,\infty\). All these functions differ by a real affine change of target. Hence their real and imaginary level curves give exactly the same orthogonal net, up to relabeling. The two pairs \(\{0,1\}\) and \(\{0,265\}\) give identical nets, while their branch determinants are 1 and 265.

Neményi's construction in homogeneous isotropic plane elasticity, without body force, gives five real parameters locally on a simply connected chart where \(Z'\ne0\). For the fixed chart above the deviator has the form \((Z')^2\lambda\), with \(\lambda=A|z|^2+Bz+\bar B\bar z+C\), where \(A,C\) are real, \(B\) is complex and the remaining parameter is hydrostatic. On \(\mathbb C\setminus\{-1,0,1\}\) discard the common positive scale in \((Z')^2\), giving \(h=z^2/(1-z^2)^4\). At \(z=1,-1\) the residues of \((h,zh,z^2 h)\) are respectively \(\pm(1,0,-1)/32\). The puncture at zero contributes no period. Substitution in the inherited period equations gives \(\operatorname{Im}B=0\) for single-valued stress, leaving four parameters. Single-valued displacement additionally requires \(B=0\) and \(C=-\kappa A\), leaving two, including hydrostatic pressure. These exact dimensions agree for both arithmetic cases. The net retains the conformal coordinate up to a target relabeling that can alter its reductions at 5 and 53. [Neményi, 1933](https://doi.org/10.1002/zamm.19330130506) · [Local equations, elasticity assumptions and period tests](../five_stress_connection_atlas_20261112/STRESS.md)
