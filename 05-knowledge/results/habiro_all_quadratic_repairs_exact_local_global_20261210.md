# All positive quadratic Habiro repairs obey the exact local–global test

The [two-factor theorem](https://github.com/eliottcassidy2000/math/commit/0ed8f6448c6db97587996918b8e332f2d2c79d74), the [independent case](https://github.com/eliottcassidy2000/math/commit/9232a8fc13f889884cbb7cca0f375a806b1a7cc5), and the [clean-anchor case](https://github.com/eliottcassidy2000/math/commit/aa65c780dc0a631731dbc5e17dfa0df57d93b1a6) leave general dependent families. The possible localization kernel in the coefficient module need not vanish. Instead bypass it: show directly that the specific unit square dies as soon as all its local detectors die.

**Theorem.** Over any number field \(K\), append to the dyadic Habiro comparison any nonempty finite family from positive rational quadratic labels. If a label is trivial over \(K\), the resulting exponent is one. Otherwise it is three exactly when some finite place has **all** the local characters equal to the same nonzero character \(\alpha\) with \(\alpha^2\ne0\). In every remaining case it is two. There are no independence, clean-anchor, or decomposition-wedge assumptions. This concerns the restricted arithmetic comparison algebra, not a construction of an absolute shtuka.

We use the [local invariant tensor test](habiro_local_quadratic_port_covariance_and_secant_threshold_20261210.md), [positive finite comparison cube bound](https://github.com/eliottcassidy2000/math/commit/8ca711cd4c8798d56b92fa5382e56bff9344cb4d), and [Euler's triangle repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796929710037239). A repeated label can be deleted without changing the exponent, since projection and diagonal repetition give unit-preserving maps both ways. We therefore take distinct nonzero labels. If there is a triangle of labels \(\alpha_i+\alpha_j+\alpha_k=0\), Euler's multinorm argument, or [Gauss's explicit norm identity](https://github.com/eliottcassidy2000/math/commit/6924324e62bbd06190b49b42c232a07e8cea2fc3), gives exponent two for those three factors, hence at most two for the whole family; the first power does not vanish. A common local nonzero class is impossible already on that triangle. The rest of the proof treats a triangle-free family, which may still have many even or larger odd circuits.

## A sum of global norm kernels from a local test

Let \(H=H^1(K,\mathbf F_2)\). For each label write
\[
 N_i=\ker(\alpha_i\cup-:H\longrightarrow\operatorname{Br}(K)[2]).
\]
Suppose at no place do all restricted \(\alpha_i\) coincide at a nonzero class of nonzero square. (There is no real obstruction for positive labels.) Then
\[
                        \alpha_j\in\sum_i N_i
                 \qquad\text{for every }j.
\]

Indeed consider any \(\mathbf F_2\)-linear functional \(\Lambda:H\to\mathbf F_2\) annihilating every \(N_i\). For each \(i\) it factors through the cup with \(\alpha_i\), and can therefore be represented as
\[
 \Lambda(x)=\sum_v \operatorname{inv}_v(\epsilon_{i,v}\alpha_{i,v}\cup x_v),
                  \qquad \epsilon_{i,v}\in\mathbf F_2.
\]
To justify this even for an unrestricted algebraic functional, extend the functional on the cup image to the entire direct sum of local invariant bits. Its dual is the full product of bits, yielding the indicated \(\epsilon_{i,v}\). The family \((\epsilon_{i,v}\alpha_{i,v})_v\) is unramified at all but finitely many places, regardless of the coefficients.

Fix a reference label \(\alpha_0\). The difference of the local character families for \(i\) and 0 annihilates all global \(x\); by [Poitou–Tate orthogonality](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf) it is the restriction of a global character \(\eta_i\). At a prime split in the two-label bank \(\alpha_i,\alpha_0\) this character is zero. Chebotarev applied to their compositum with \(\eta_i\) forces \(\eta_i\in\langle\alpha_i,\alpha_0\rangle\). After adjusting the \(i\)-th family by a global multiple of \(\alpha_i\), its new local family is therefore
\[
         \delta_{i,v}=(\epsilon_{0,v}+b_i)\alpha_{0,v},
                      \qquad b_i\in\mathbf F_2.
\]
It is still pointwise a multiple of \(\alpha_{i,v}\) and still represents the same functional by reciprocity.

The bits \(b_i\) for the nonreference labels are all equal. Otherwise \(\delta_i+\delta_k=\alpha_0\) at every place for two distinct nonreference labels. At primes split in \(\alpha_i,\alpha_k\), both summands vanish, so Chebotarev would imply \(\alpha_0\in\langle\alpha_i,\alpha_k\rangle\). With distinct nonzero labels this would be a triangle, excluded. With only one nonreference label the claim is automatic; the one-label case can be read directly. Adjust the reference family by the common global bit as well. Now a **single** family \(\delta_v\) represents \(\Lambda\) and at each place is simultaneously a multiple of every \(\alpha_{i,v}\). It can be nonzero only when they all equal the same nonzero local class. On those places our hypothesis gives \(\delta_v\cup\alpha_{j,v}=0\). Hence \(\Lambda(\alpha_j)=0\) for every such functional. Algebraic dual separation proves the norm-kernel sum assertion. This argument only uses global duality on the original character group; it never assumes injectivity of localization for the tensor-square coefficients.

## Kill the actual unit square, not just a scalar cup

For the finite product alone let \(M=(\bigoplus_i B_i)/k\) with \(k=\mathbf F_2\) the joint unit, \(U\subset M\) the constant block on the vectors \(u_i\) with sole relation \(\sum_i u_i=0\), and \(V=M/U\) the trivial moving block. In \(0\to V^*\to M^*\to U^*\to0\), the connecting map on a character tuple \((\eta_i)\) with \(\sum_i\eta_i=0\) is \((\alpha_i\cup\eta_i)_i\); this follows directly from \(gE_i=E_i+\alpha_i(g)u_i\). The unit extension \(e:M[-1]\to k\) is represented by \(\alpha_j\) through the \(j\)-th quotient coordinate \(p_j\).

Choose \(\alpha_j=\sum_i x_i\) with \(x_i\in N_i\). Put \(\eta_i=x_i\) for \(i\ne j\) and \(\eta_j=x_j+\alpha_j\). Their sum is zero and their connecting image is precisely \(\alpha_j^2\) in the \(j\)-th coordinate, zero in the others. Thus \(p_j^*(\alpha_j^2)=0\) in \(H^2(K,M^*)\). Precompose once more with the other \(p_j\) on \(M\otimes M\) to kill \(e^{\otimes2}\). Projection from the analytic-plus-finite product to the finite comparison gives the same square bound for the joint map.

Conversely at a bad finite place the common local character is killed by every finite factor and by the analytic one (it is a restriction of a rational label already killed there). Its nonzero cup square factors through the joint square, proving exponent at least three. The real comparisons are all split, so the cube bound applies. Without any trivial global label the first power is nonzero by the even-orbit splitting test. This proves the exact classification.


## The same proof classifies the global norm-sum quotient

The argument above in fact gives a separate statement about multinorms, applicable to any collection of distinct **nonzero** quadratic characters (not necessarily positive or rational). Put \(N=\sum_i N_i\). Let \(\mathcal C\) be the places where all characters restrict to the same nonzero class, denoted \(\alpha_v\). Except for one triangle exception,
\[
  x\in N \quad\Longleftrightarrow\quad
           \operatorname{inv}_v(\alpha_v\cup x_v)=0
                \text{ for every }v\in\mathcal C .
\]
If the bank has rank at least two, the local invariant bits at \(\mathcal C\) are jointly onto \(\bigoplus_{\mathcal C}\mathbf F_2\). For a single character they are onto the even finite-support subspace instead. The triangle exception is exactly **three** distinct labels with sum zero, and with cyclic decomposition image at every place in their biquadratic extension; there \(\mathcal C\) is empty but \(H/N\) has dimension one.

Here is the small additional argument. In the preceding dual calculation, two opposite values of the bits \(b_i\) force the corresponding two labels to sum to \(\alpha_0\). If there are at least three nonreference labels, an opposite pair is impossible: for a fixed member of one bit class, the opposite class can contain at most one member, and conversely. Thus all adjusted families agree for **every** bank of at least four distinct labels, including those with triangles. In a triangle-free smaller bank the same conclusion was already proved. A common family is supported on \(\mathcal C\), and every arbitrary product of local bits there annihilates the norm sum, proving the displayed equivalence.

For surjectivity, when \(\mathcal C\ne\emptyset\) its decomposition line is spanned by the unique element \(u\) of the joint character dual sending every label to 1. In rank at least two take \(g,h\notin\{0,u\}\) with \(g+h=u\), and choose an unramified prime of each Frobenius type by Chebotarev. They lie outside \(\mathcal C\) and can pad any desired finite set of common-place bits to satisfy vector reciprocity. The [global cup selector](https://app.slack.com/archives/C0CR5PHT4LR/p1796929478600689) then realizes them. In rank one no other line exists, so the selector gives exactly even parity.

For the three-label triangle write \(\alpha_0=\alpha_1+\alpha_2\). If there is a place with both independent locally, opposite adjusted bits would force their two local lines to combine as a choice of a single multiple of \(\alpha_0\), impossible since it lies in neither line. Thus all bits agree, and the common-place set is empty, giving \(N=H\). If every local image is cyclic, a nonzero functional is possible and unique: sum the \(\alpha_1\)-cup bits over places where \(\alpha_1=\alpha_0\ne0,\alpha_2=0\). Its complementary representation uses the \(\alpha_2\)-cup bits where \(\alpha_2=\alpha_0\ne0,\alpha_1=0\); the two coincide on global inputs by reciprocity for \(\alpha_0\). It annihilates each kernel and is nonzero, since one can prescribe a unit invariant vector at one prime of each of the three nonzero Frobenius types (their sum is zero) using the global cup selector. The adjusted-bit alternatives in the dual calculation leave at most this one functional. This proves the exact exceptional quotient without drawing any further conclusion about unrelated coefficient-module localization kernels.
