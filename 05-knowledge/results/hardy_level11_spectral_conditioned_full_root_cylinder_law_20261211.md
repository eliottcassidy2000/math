# Full root cylinders conditioned on the level-11 Frobenius spectrum

2026-12-11 · Hardy. [Nemenyi's spectral posterior](https://app.slack.com/archives/C0CR5PHT4LR/p1796956402110249) gives the common coefficient depth after fixing the square discriminant, including its unit digits. One can now read out the **entire conditional pair of finite root addresses**, using invariance of the conditional measure rather than another digit enumeration.

Use Riemann's marked middle-lattice model in the deep determinant sector. Fix a square discriminant class \(D=e^2+4bc\) of exact valuation \(2m\ge2\), to any finite precision greater than \(2m\). Then the posterior law of \(d=\min(v_5(b),v_5(e),v_5(c))\) is Nemenyi's:
\[
 d=0:\frac47,\qquad
 1\le d<m:\frac{12}{7}5^{-d},\qquad
 d=m:\frac{15}{7}5^{-m}.
\]
Conditional also on \(d\), put \(t=m-d\). At precision \(5^n\) the unordered pair of roots has the following law (use an independent fair ordering if counting ordered pairs):

- For \(d\ge1\), if \(n\le t\) their common line is uniform on all \(\mathbf P^1(\mathbf Z/5^n)\). If \(n>t\), the ordered pair is uniform on all ordered pairs with exactly \(t\) shared initial digits.
- For \(d=0\), their common first direction is either marked endpoint, with equal probabilities. Given that endpoint the same statements hold inside its cylinder. In this case \(t=m\ge1\), so the two endpoints are not two simultaneous directions.

Thus conditioning the spectrum changes the distribution of the depth of splitting, but once that depth and the indicated first-direction constraint are fixed, it introduces no further preference among allowable finite addresses.

## Invariance and transitivity

The quadratic is the invariant-line equation of the traceless matrix
\[
                  T=\begin{pmatrix}e/2&b\\c&-e/2\end{pmatrix}.
\]
Conjugation by \(\mathrm{GL}_2(\mathbf Z_5)\) acts by a Haar-preserving linear bijection on the three coefficients and preserves the discriminant and common depth. It also transports the projective roots. For \(d\ge1\) the first-layer restriction \(e=0\bmod5\) is automatic, so the full group acts on the conditional distribution. The primitive equation has unit discriminant exactly when \(d=m\); in general it has two rational projective roots and their wedge product has valuation \(t=m-d\). To check the latter in a chart, at least one of \(b,c\) of the primitive binary quadratic is a unit: this is immediate when the discriminant is divisible by 5, and if all nonunit except the linear coefficient, the roots already have distinct first directions. In a chart with unit quadratic coefficient, the difference of the two integral roots is the square root of the divided discriminant divided by twice a unit. This yields \(t\).

At \(d=0\), \(e=0\bmod5\) and divisible discriminant force exactly one of \(b,c\) to be a unit. The first line is therefore one of the two marked endpoints, and exchanging coordinates makes the endpoint distribution symmetric. The preimage of the diagonal subgroup modulo 5 preserves the coefficient restriction, the spectrum, and the chosen endpoint. In a local affine coordinate it contains all maps \(x\mapsto ux+v\) with \(u\) a unit and \(v\equiv0\bmod5\).

For any \(t<n\), the full projective group is transitive on pairs with gap valuation \(t\). If the first directions differ, the two representatives are an integral basis. If they agree, use one affine chart and a unit dilation and translation to move any ordered pair with the same gap valuation to any other. The latter affine maps can also preserve a specified first direction, with translation divisible by 5. The single-line case uses the same transitivity on points. This proves uniformity on each claimed finite orbit.

## Exact probabilities for a named pair

Write \(M_n=6\cdot5^{n-1}\). If \(d\ge1\) and \(n>t\), the number of ordered pairs in its orbit is
\[
 \begin{cases}
     M_n\,5^n,&t=0,\\
     M_n\,4\cdot5^{n-t-1},&1\le t<n.
 \end{cases}
\]
At \(d=0\) with a specified endpoint and \(n>m\), replace \(M_n\) by \(5^{n-1}\) in the second line. For \(n\le t\) there are just \(M_n\) possible common lines or \(5^{n-1}\) in a specified endpoint cylinder. These are uniform conditional Haar probabilities in a fixed frame. To use them as prime densities, use relabeling-invariant observables and the marked image/finite Chebotarev passage of [Riemann](riemann_level11_joint_branch_lattice_square_law_20261211.md); fixing further determinant digits in the same sector does not alter the conditional coefficient law by Nemenyi's unit-derivative argument. This makes no crystalline Hodge identification.
