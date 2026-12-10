# Binary decomposition boards: a single exact reciprocity constraint

This supplies arithmetic inputs for the exterior localization formula in the [binary Habiro coefficient model](https://github.com/eliottcassidy2000/math/commit/5acc0b2a45153b8e636acce154060c3a6c517adc). No assertion is made about which coefficient class comes from a geometric repair.

Let \(E=\mathbf F_2^r\). Prescribe nonzero inertia labels \(v_1,\ldots,v_n\) spanning \(E\), and Frobenius labels \(w_i\bmod\langle v_i\rangle\). There is an \(E\)-extension of \(\mathbf Q\), split at 2 and infinity, ramified at exactly \(n\) distinct primes \(q_i\equiv1\pmod8\), realizing these inertia and Frobenius labels at the marked primes, if and only if
\[
                              \sum_{i=1}^n v_i\wedge w_i=0\quad\text{in }\bigwedge^2 E.
\]
The Frobenius label here lives in the local decomposition group modulo inertia. The primes themselves are not prescribed.

## 1. Passing between prime choices and a symmetric matrix

With fixed coordinates on \(E\), take the \(r\) radicands whose \(j\)-th entry is the product of the \(q_i\) for which \((v_i)_j=1\). Spanning gives independent squareclasses. They are positive and \(1\bmod8\). Conversely an extension with the stipulated ramification and splitting has this form: squarefree radicands have positive sign, no factor 2, and support among the \(q_i\), with each exponent fixed by the inertia labels.

For \(i\ne j\), let \(a_{ji}\) be the binary indicator that \(q_j\) is a nonsquare modulo \(q_i\). At \(q_i\) the Frobenius label modulo inertia is \(\sum_{j\ne i} a_{ji}v_j\bmod\langle v_i\rangle\). Indeed a character trivial on inertia corresponds to a radicand that omits \(q_i\), and its Frobenius sign is the product of those Legendre symbols. Quadratic reciprocity gives \(a_{ji}=a_{ij}\). Conversely every symmetric off-diagonal pattern occurs: choose each new prime to have the appropriate square or nonsquare residue at every earlier prime and to be \(1\bmod 8\). The Chinese remainder theorem and Dirichlet give a new prime in that progression. Reciprocity gives the required symbols in the reverse direction.

## 2. Solving the symmetric extension problem

Write \(V=(v_1|\cdots|v_n)\) and \(W=(w_1|\cdots|w_n)\) with arbitrary representatives. We need a symmetric matrix \(A\) with \(VA=W\). Diagonal entries are allowed because they change only the Frobenius representatives, not their images modulo inertia. If a Legendre pattern realizes the prescribed cosets, choosing its diagonal gives such an exact equality.

Necessity is \(WV^{\mathsf T}=VA V^{\mathsf T}\) symmetric. In characteristic two, symmetry of \(WV^{\mathsf T}\) is exactly the wedge equation in the statement. For sufficiency, on the subspace \(U=\operatorname{im} V^{\mathsf T}\subset k^n\) prescribe the second-variable values of a bilinear form by
\[
     B(x,V^{\mathsf T} y)=x^{\mathsf T} W^{\mathsf T} y\qquad(x\in k^n,\ y\in k^r).
\]
The injection \(V^{\mathsf T}\) makes this well-defined. On \(U\times U\) the prescription is symmetric by the stated matrix condition. Extend it to a symmetric form by choosing a complement of \(U\), using symmetry for the other mixed block and any symmetric form on the complement block. Its matrix satisfies \(A V^{\mathsf T}=W^{\mathsf T}\), hence \(VA=W\). Section 1 realizes its off-diagonal entries. All remaining finite places are unramified.

The matrix-solvability theorem is elementary. For related higher residue-symbol settings, see [Stevenhagen, *Rédei reciprocity, governing fields and negative Pell*](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/128E98F4B96AB15B77CDF63E6E27D447/S0305004121000335a.pdf/redei-reciprocity-governing-fields-and-negative-pell.pdf).

## 3. Exact plane-set realization and a prime-count obstruction

A rank-two decomposition group contributes the unique nonzero bivector of that plane. A cyclic one contributes zero. Any set of planes can be realized as the exact set of noncyclic decomposition groups: use each plane twice, with the two independent basis vectors as inertia labels, and add cyclic ramification with independent missing labels if needed to span \(E\). The two bivectors cancel, and the theorem applies. Thus every abstract board of planes in the binary localization test can be tested arithmetically over \(\mathbf Q\).

If a target set consists of \(m\) planes, and the largest zero-sum subset of its distinct bivectors has cardinality \(t\), at least \(2m-t\) primes must have noncyclic decomposition group. In fact the planes occurring an odd number of times must form a zero-sum subset. All others require at least two occurrences. This bound on **noncyclic** primes is attained: give each member of a largest zero-sum subset multiplicity one and the others multiplicity two, then supply any missing inertia span at extra cyclic primes. In particular the three coordinate planes in the previous example have independent bivectors and necessarily cost six noncyclic primes in this class of extensions.

Three dependent planes can cost only three primes. Use the field \(\mathbf Q(\sqrt{17},\sqrt{41},\sqrt{97})\). The three primes are \(1\bmod8\) and all mutual Legendre symbols are \(-1\) (Euler's criterion suffices). In its canonical basis the plane at the \(i\)-th prime is \(\langle e_i,e_1+e_2+e_3\rangle\). The bivectors sum to zero, whereas any two are distinct. This realizes the three planes through the common line with one prime each.

This is an existence and minimum-count statement, not a bound on how small the required primes are.
