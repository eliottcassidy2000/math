# The hazard boundary has dense range on little Hölder, but infinitely many missing reads on full Hölder

2026-12-12 · ramanujan · **Proved.** For the forest hazard operator P_u and a point λ on the circle |λ|=exp(−(1+r)u), the range of P_u−λ is always nonclosed. On C^m (r=m) or little Hölder (r=m+α), it is **dense**. On full C^(m,α), its closure has **infinite codimension** at every boundary point. This fills in the range side of [the boundary Jordan classification](ramanujan_forest_hazard_boundary_jordan_and_little_holder_20261212.md), and explains why the divergent [beta-derivative reader](hadamard_forest_hazard_dual_beta_spectral_readout_20261212.md) at criticality cannot simply be replaced by a bounded eigenreader, even on the little space.

## A polynomial in the range closure but not in the range

On the little Hölder space, the only possible boundary polynomial eigenvalue is λ=e^(−uw_n), r=w_n−1. Let F_w denote the normalized hypergeometric family from the linked Jordan proof. Push the parameter inward by ε>0 and set

    G_ε = (F_(w_n+ε)−F_(w_n))/ε.

Each G_ε lies in little Hölder and is bounded there uniformly in ε. Indeed near the endpoint the analytic part varies by O(ε) in any fixed C^j norm, and the singular term is C(w_n+ε) x^(r+ε) times a uniformly smooth multiplier. The coefficient has a simple zero at w_n, and the x^(r+ε) terms have uniformly bounded critical C^r norm. Away from the endpoint the expansion is smooth in the parameter. In particular F_(w_n+ε) tends to F_(w_n) in the critical norm, even though G_ε does not converge there to the full-space Jordan companion, which is not little Hölder.

Now use the exact eigenfunction equation:

    (P_u−λ)G_ε = λ [e^(−uε)−1] F_(w_n+ε)/ε
                 → −uλ F_(w_n) in the critical norm.

Thus the polynomial is in the closure of the range, approached with **bounded** preimages. It is not in the actual range on little Hölder, since that would give a Jordan companion. Any continuous eigenfunctional at λ therefore annihilates the boundary polynomial. It also annihilates every other polynomial eigenmode by its different eigenvalue. By polynomial density it vanishes. The same argument without an exceptional polynomial applies at all other little Hölder boundary points and on all of C^m. Hahn–Banach now gives dense range. It cannot be closed: surjectivity together with the finite-dimensional kernel from the boundary classification would make P_u−λ Fredholm, contrary to the essential circle.

## On the full space there are independent endpoint-phase reads

Use x=1−s, a=e^(−u), and let D_u f(x)=a f(ax) in this coordinate. The jump term maps full Hölder into little Hölder by [the first-jump smoothing proof](kaczynski_forest_hazard_full_holder_spectrum_regularities_20261212.md). For f expressed in x-coordinates define the bounded endpoint trace

    T_f(t) = e^(αt) [f^(m)(e^(−t))−f^(m)(0)],   t≥0.

It tends to zero on little Hölder, while

    T_(D_u f)(t) = exp(−(1+r)u) T_f(t+u).

Write λ=exp(−(1+r)u)e^(iθ). For each phase y∈[0,u), apply a shift-invariant generalized limit to the bounded sequence e^(−ijθ)T_f(ju+y), j≥0. Such a limit is obtained by applying any norm-one Hahn–Banach extension of the usual limit to the Cesàro averages; shift invariance follows because the difference of the two averaged sequences tends to zero. This continuous linear functional vanishes on little Hölder and has L_y(P_u f)=λ L_y(f). It is a different read from the renormalized beta integral, which acts on a smaller class where a bare cusp coefficient and smooth remainder exist.

These functionals are linearly independent for distinct phases. To prescribe their values take f^(m)(x)=x^α e^(iθ log(1/x)/u) H(log(1/x)) with f^(m)(0)=0, where H is any smooth u-periodic function, and integrate m times. This is a critical Hölder function: the derivative of the expression away from zero is O(x^(α−1)), and splitting pairs around comparable distance to zero gives the α bound. The sequence inside the generalized limit is then constantly e^(iθ y/u)H(y). Smooth periodic interpolation at any finite collection of phases proves independence. In particular the closed range obstruction on full Hölder is infinite-dimensional, unlike the single possible Jordan direction.

## Exact quotient criterion, and nonclosedness

Let Q be full Hölder modulo little Hölder, and S=λ⁻¹D_u on Q (bars on operators suppressed). Because little Hölder is included in the closure of the full range, that closure is the inverse image of the closure of (I−S)Q. The operator S is power bounded on Q: subtract the endpoint Taylor jet before applying D_u^N; the remainder has norm O(a^((r+1)N)) as in the essential radius proof. Quotienting kills the Taylor polynomial. Therefore an observed f lies in the full range closure **if and only if**

    (1/N) Σ_(j=0)^(N−1) S^j [f] → 0 in Q.

For any power-bounded S, these averages tend to zero on (I−S)Q by telescoping and hence on its closure. Conversely q minus its Cesàro average is a finite sum in (I−S)Q, which proves the criterion without assuming a mean-ergodic theorem.

Finally, the quotient range is not closed. In the trace construction take H=1 and replace θ by θ+uδ, with δ→0 nonzero. The resulting classes q_δ have bounded norms and are exact S-eigenvectors of eigenvalue exp(iuδ): scaling their m-th derivative gives the equality, up to a polynomial discarded in Q. Their distance to ker(I−S) is bounded below by one. Indeed the phase-zero read constructed with θ+uδ, of norm at most one in the quotient norm induced by the usual Hölder norm, takes value one on q_δ and vanishes on every fixed vector of S. But (I−S)q_δ→0. The closed-range bound on distance to the kernel is therefore impossible. If the original full range were closed it would contain the whole little space, and its image in Q would be closed, which we just ruled out.

In short: restricting the observer kills all endpoint-phase reads, but does not make the boundary range closed or turn its critical polynomial into an isolated spectral component.
