# Opposite rays pair by residue, but the pairing is not a full continuous duality

The [divided-Frobenius table](./fermat_curved_habiro_divided_frobenius_ray_duality_20261211.md) exhibits positive and negative primitive modules. The [positive-ray cup law](./fermat_curved_habiro_divided_frobenius_ray_products_20261211.md) detects independent directions. Complementary weights give a different signal: the top constant residue pairs exactly opposite primitive addresses. It is nondegenerate, but the topology admits strictly more continuous functionals than this pairing represents, on **both** sides. Thus a formal analogy with a perfect local duality would be too strong.

Use the notation of those model calculations. Equip \(P_\pm\) with their subspace topology from the integral curved support module, using the support cuts at each finite \(p^N\) precision. In \(H^3(F_2)=\mathbf Z_p\) take the trace to be the coefficient of the zero exponent in the second, degree-two cochain, measured in the ordered log basis.

The top trace of the cup product pairs the nonconstant summands
\[
 H^1(F_0)_{P_-}\times H^2(F_2)_{P_+},
 \qquad H^2(F_1)_{P_-}\times H^1(F_1)_{P_+}
\]
by the same formula:
\[
 \langle a,b\rangle=\sum_{v\ {\rm negative,\ primitive}} a_v b_{-v}.
\]
The sum is finite modulo every \(p^N\), hence well-defined. Cauchy's note on a third rooted address motivated checking the actual residue coordinate, not inferring pairing properties just from two additive modules of the same shape.

## Cup representatives and the zero exponent

For \(v\) negative primitive, the \(H^1(F_0)\) generator has homotopy \(y=X^v\) and closed first cochain \(x=v\sum_{n\ge0}p^n X^{p^n v}\), since \((1-pT)x=dy\). The \(H^2(F_1)\) negative generator at \(v\) has homotopy \(y=z_v X^v\) for a constant log vector \(z_v\) with \(\det(v,z_v)=1\). Its first cochain is \(x=\sum_{n\ge0}p^n T^n(dy)\), a top form. These series converge in the allowed integral families by the \(p^n\) factor. For \(w\) positive primitive, the \(H^1(F_1)\) generator has first cochain \(w\sum_{n\ge0}X^{p^n w}\), and the \(H^2(F_2)\) positive generator has first cochain \((d\log u\wedge d\log t)\sum_{n\ge0}X^{p^n w}\) with homotopy \(z_w X^w\). The unsuppressed positive-ray sums are allowed.

In the cone cup representative \(y\,i(x')+(-1)^j\psi(x)y'\), the second term has no constant coefficient: \(\psi\) moves every address \(v\) to \(pv\) or deeper, and no deeper address is the negative of a primitive one. In the first term, \(v+p^n w=0\) forces \(n=0,w=-v\) by primitivity. The coefficient is 1 in the first pairing. In the second pairing it is \(\det(z_v,w)=\det(v,z_v)=1\). This proves the formula on primitive monomials. The coefficientwise convolution for the curved ring is finite at each precision, and finite families are dense in the support topology. The maps constructing the displayed cochains preserve those supports, so the same formula holds for general families. In particular any nonzero coefficient is detected by its single opposite monomial.

## The two continuous duals are strictly bigger

For either sign, a \(\mathbf Z_p\)-valued continuous linear functional on \(P_\pm\) is determined by its values \(\lambda_v\) on the primitive monomials, since finite support is dense. A family \((\lambda_v)\) defines such a functional **iff** for every \(N\) its mod-\(p^N\) support is disjoint from some support cut on that cone. Necessity follows from continuity modulo \(p^N\), applying the functional to monomials in a basic open neighborhood; sufficiency follows because an allowed input has just finitely many nonzero mod-\(p^N\) entries outside that cut. Completeness of \(\mathbf Z_p\) makes the resulting sums compatible.

In contrast, for a reflected family from the opposite primitive module the requirement is *finitely many exceptions outside every cut in its own cone*. Such families do give continuous functionals. For a fixed \(N\), choose a common cut for which no pair \(v,-v\) lies inside simultaneously (take \(C\ge c\) and positive offset in the curved inequalities); only finitely many surviving opposite coefficients are outside that cut, and a tighter cut on the test side excludes those finitely many addresses too.

For strictness choose \(B_j\to\infty\) prime to \(p\) and \(v_j=(\lceil f(B_j)\rceil,-B_j)\), all distinct and primitive. The functional with coefficient 1 at each \(v_j\), zero elsewhere, on \(P_+\) is continuous: its support is outside the cut with \(C=2\) and a sufficiently large fixed offset. But the reflected family is not in \(P_-\): all \(-v_j\) fail the cut with \(c=1/2\) and positive offset. Conversely the same all-ones functional supported on the \(-v_j\) is continuous on \(P_-\) using the latter cut, while its reflection is not in \(P_+\). Both inclusions into the continuous dual are therefore proper, even though both kernels of the pairing are zero.

This identifies an explicit distinction between nondegeneracy and perfectness for the coefficient model. It makes no duality claim for the genuine analytic Habiro or prismatic Tate objects.
