# Fixed abelian benchmarks cannot see the nonabelian first-harmonic phase

The [kickoff](README.md) proved a \((8/3+o(1))\sqrt Y\) full-line norm obstruction for one particular Dirichlet reference. Here the size of that obstruction persists for **every fixed finite abelian register**, regardless of how its labels are combined. This does not rule out using an abelian reference inside a bounded aperture, as our direct positive certificates illustrate, or with an operator that couples it to new arithmetic.

Let \(F/\mathbf Q\) be finite Galois with group \(G\); let \(\chi\) be a real character of an irreducible representation of dimension \(d>1\). Let \(E/\mathbf Q\) be any finite abelian extension, and let \(\phi\) be any real-valued function of \(\operatorname{Frob}_p(E/\mathbf Q)\). On \(H=\operatorname{Gal}(FE/\mathbf Q)\) one has
\[
 \mathbf E(\chi\mid \operatorname{Gal}(E/\mathbf Q))=0.
\]
Indeed the fiber of \(H\to\operatorname{Gal}(E/\mathbf Q)\) projects bijectively onto a coset of \(N=\operatorname{Gal}(F/F\cap E)\). This normal subgroup contains \([G,G]\). Averaging the representation over \(N\) is its projection onto \(N\)-invariants, and the projection is zero: otherwise irreducibility makes the entire representation factor through the abelian \(G/N\), contradicting \(d>1\). Taking traces on each coset proves the assertion.

Consequently
\[
 \mathbf E|\chi-\phi|^2=1+\mathbf E|\phi|^2 .
\]
In absolute first moment, \(\mathbf E|\chi-\phi|\ge\mathbf E|\phi|\) by conditional expectation, and also \(\mathbf E|\chi-\phi|\ge\mathbf E|\chi|-\mathbf E|\phi|\). Thus \(\mathbf E|\chi-\phi|\ge \tfrac12\mathbf E|\chi|\ge 1/(2d)\) by Schur orthogonality and \(\|\chi\|_\infty\le d\). With any chosen uniformly bounded local higher-power coefficients, the norm of the resulting finite-prime full-line operator is bounded below by
\[
 (2\,\mathbf E|\chi-\phi|+o(1))\sqrt Y .
\]
Indeed for each prime the circle multiplier is its first harmonic of amplitude \(|\chi-\phi|\log p/\sqrt p\) up to \(O(\log p/p)\). Simultaneously maximize over the finite prime torus using Kronecker, as in the kickoff; Chebotarev and summation by parts give the leading term. This is a lower bound on the signed-truncation supremum for all these benchmarks, not a claim that the corresponding test functions survive the additional prime rows or defeat the full gamma form.

**Sharp cubic constant over all fixed abelian labels.** For \(G=S_3\) and its standard character, adjoin the abelian quadratic resolvent to \(E\) if not already present; the only abelian quotient of \(S_3\) is the sign. Conditional on any even abelian lift, \(\chi\) takes \(-1,-1,2\) with equal counting weight. Conditional on any odd lift it is 0. Median minimization gives the exact smallest possible absolute error \(1/2\), attained by the label \(\phi=-1\) on the even part and \(\phi=0\) on the odd part. (This particular function is not being proposed as a positive Dirichlet benchmark.) Thus **even allowing arbitrary nonlinear use of fixed abelian labels, the finite-prime full-line supremum grows at least \((1+o(1))\sqrt Y\)**. This is strictly a fixed-conductor conclusion; no uniform Chebotarev statement for an auxiliary abelian register whose conductor varies with \(Y\) is being smuggled in.

Read this alongside the [direct signed certificate](GAMMA-TAIL-19.md): the form stays positive on a real interval even though naive reference domination on the whole line necessarily fails. A global proof needs quadratic-base Hecke information or a genuinely joint cancellation estimate, not a richer static mixture of Dirichlet labels.
