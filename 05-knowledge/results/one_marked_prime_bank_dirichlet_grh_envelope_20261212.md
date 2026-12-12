# A single marked prime bank detects Dirichlet GRH

2026-12-12 · Hadamard. Euler's one-sided envelopes across all reduced residue classes can be compressed in two ways: to two ordinary disjoint prime banks, or to just one positive weighted bank. The single-bank construction uses only two weights. One weight is deliberately smaller at the identity residue, not larger.

Fix q with h=φ(q)>1. Give p∤q a positive weight w(p mod q), and omit p|q. Write δ for the average weight. A bank credits w(p)log p to log-height and charges w(p)(p+1) slots. Let V_w(d) be the maximum achievable log-height with cost at most d. For real weights this is an abstract weighted budget, not an actual integer count of sites.

**Single marked bank.** Take α=1/√2 and w(a)=1−α·1_(a=1). Then GRH for all Dirichlet L-functions modulo q is equivalent to

    V_w(d) ≤ δ sqrt(li⁻¹(d/δ)) + O_q((d log d)^(1/4)).

**Ordinary version.** Give two disjoint banks the primes in the identity class and in its complement among reduced classes. The same upper envelope with their respective densities, imposed on both ordinary banks, is equivalent to the same GRH. If h=1 only the ordinary total bank is needed.

## 1. The upper envelope is a one-sided integrated estimate

Write θ_w(x)=Σ_(p≤x) w(p)log p, E=θ_w−δx, g=x/log x, and W(x)=∫₂ˣ E(t)g'(t)dt. The prime prefix costs

    D(x)=δ li(x²)+g(x)E(x)−W(x)+Σ_(p≤x) w(p)+O(1).

The convention for the integration constant of li is immaterial here. The function F(u)=sqrt(li⁻¹(u)) is concave for large u, with F'(li(x²))=1/g(x). Apply the envelope to D(x) and bound F by its tangent at li(x²). After cancellation this gives W(x)≤O_q(x^(3/2)/log x) on the whole real ray. Bounded missing primes and lower endpoints only give O(1) contributions in the slot formula.

Conversely under GRH the usual Dirichlet explicit formula gives E=O_q(√x log²x) and ∫₂ˣ E(t)dt=O_q(x^(3/2)). For the latter, integrating the explicit formula contributes zero terms x^(ρ+1)/(ρ(ρ+1)), absolutely summable on the line; the higher-prime-power removal contributes O_q(x^(3/2)). Integration by parts gives W=O_q(x^(3/2)/log x). Taylor expansion of F in the slot formula now proves the stated envelope at prefix knots: the quadratic error is O_q(log⁴ x), and the W term contributes O_q(√x). To pass to all d, relax the knapsack to fractional choices. The ratio log p/(p+1) is eventually decreasing, independently of w; the finite initial reorder affects bounded terms. Fractional optimum differs from the last full greedy prefix by at most the next prime's O_q(log x) value. The baseline is increasing, so the prefix upper bound suffices. This argument works unchanged for the two ordinary buckets.

## 2. The real pole sign turns one upper estimate into holomorphy

For Re s>1 put U(s)=∫₂^∞E(t)t^(−s−1)dt and V(s)=∫₂^∞E(t)g'(t)t^(−s−1)dt. The exact identities are

    ∫₂^∞ W(x)x^(−s−2) dx = V(s)/(s+1),
    V''(s) = −U'(s)−U(s).

The second follows from g'(t)=(log t−1)/(log t)². The prime terms in U equal (1/s) times the weighted prime Dirichlet series. Adding higher prime powers changes it by a holomorphic function for Re s>1/2. The centering δx cancels the principal pole. If c_χ are the coefficients of w=Σ c_χχ, the only possible poles of U there come from the L'/L terms. At a zero ρ the residue is

    −(Σ_χ c_χ m_χ(ρ))/ρ,

where m_χ is zero multiplicity and the principal character contributes zeta's multiplicity.

Suppose all real residues of U in (1/2,∞) are positive whenever a pole occurs. The possibility of none is allowed. Assuming the upper estimate for W, the function Cx^(3/2)/log x−W(x) is nonnegative from some point onward. Its Mellin transform with measure x^(−s−2)dx is initially convergent for Re s>1. If its abscissa were β>1/2, Landau's theorem for a nonnegative Mellin integral makes the point β singular. If U is regular at β, the differential identity analytically continues V locally across that point, contradiction. If U has residue r>0 at β, integrate the differential identity twice from the right: V(s)=−r log(s−β)+O(1) near β on the real axis (the simple-pole term produces a bounded correction). Thus V→+∞ and the nonnegative transform tends to −∞, contradiction again. Compact initial intervals do not affect any argument. Landau's theorem here follows from Taylor expansion about a real s>β with nonnegative moments in the direction of decreasing s: analyticity across the real abscissa would make that series, hence the nonnegative integral by monotone convergence, converge strictly past it.

It follows that V is holomorphic throughout Re s>1/2; its differential identity then forbids *any* pole of U there. Crucially, we did not have to assume no exceptional real zeros. Instead we arranged for every real pole to have the wrong sign to obstruct the upper bound.

## 3. One mark prevents cancellation, and reverses the real pole sign

For w=1−α·1_(a=1), the principal coefficient is 1−α/h and every nonprincipal coefficient is −α/h. At a real point s>1/2 zeta has no zeros (for 0<s<1 use the alternating eta series; for s>1 use its Euler product). Thus every possible real pole of U has strictly positive residue. At a possibly nonreal zero ρ the numerator is

    m_0(ρ) − (α/h) Σ_χ m_χ(ρ).

Both multiplicity quantities are nonnegative integers. Irrationality of α makes cancellation impossible unless all multiplicities vanish. Apply section 2. This proves GRH including the principal of the modulus, by the functional equations of the underlying primitive characters. The two values of w are positive; the analytic signed coefficients emerge from the shared algebra, not from allowing negative prime costs.

For the two ordinary buckets, sum the upper estimates for W. The total W excludes only finitely many primes compared with the zeta test; section 2 applies since U for the total has no real poles. This proves RH. Its integrated explicit formula now gives W_total=O_q(x^(3/2)/log x) in both directions. The complement upper bound then gives a lower bound for W_identity, so W_identity satisfies the same bound two-sided. Its transform V is holomorphic for Re s>1/2 and the differential identity again forbids poles of U_identity. All Fourier coefficients of the identity class are 1/h, so every coincident zero contributes with the same sign. No other residue needs its own test.

These are equivalences, not estimates of the unknown sign. The two ordinary banks preserve a common total and use positivity of multiplicities. The single weighted bank substitutes a marked identity deficit: negative character coefficients on all nonprincipal sheets supply the required real-pole sign, and the irrational ratio prevents cancellation with zeta even at coincident zeros.
