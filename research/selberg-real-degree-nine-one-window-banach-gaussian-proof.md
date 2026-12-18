# One-window Banach construction for real Selberg degree d>9

The Slack attachment titled *Counterexamples to Selberg's orthogonality conjectures* is Qiyuan (Alex) Gu's manuscript, not the linked [*Real degrees in the Selberg class*](https://hexagonmath.org/pdf/2612.03803v1#page=1) by Bodi Shaibat. Gu's weighted measure argument and Shaibat's real-dimensional Gaussian test can be combined into a short proof route for the **weaker range d>9**, without the mixed continuous/atomic L² sampling estimate used for Shaibat's claimed range d>60/13. This note is an independent mathematical derivation for specialist checking, not a verification of either paper's full claims.

**Proposition.** For any fixed real d>9 and all sufficiently large L, the construction below gives a nonconstant entire Dirichlet series F with real completely multiplicative coefficients |a(n)|≤1, with |a(p)|≪p^(−δ) for some δ>0, and with entire completion
`Λ(s)=(L²/π)^(ds/2) Γ(ds/2) F(s)=Λ(1−s)`.
It satisfies the ordinary Selberg axioms, with degree d. The proof uses the [Guth–Maynard short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06) only for all large windows (x,x+x^(2/3)].

## 1. Gaussian test in real dimension

Put ν=d/2−1, Ω_d(z)=Γ(d/2)(πz)^(−ν)J_ν(2πz), Ω_d(0)=1, and
`dμ_d(u)=2π^(d/2)u^(d−1)du/Γ(d/2)`.
For g_t(u)=exp(−πt u²) the elementary Gaussian–Bessel identity is
`∫ Ω_d(ru) g_t(u) dμ_d(u)=t^(−d/2)g_(1/t)(r)`.
For example insert the power series of J_ν: absolute termwise integration follows because its integrated absolute series is t^(−d/2) exp(πr²/t), finite for fixed r,t. Then evaluate the ordinary Gamma integrals. The [standard Bessel bounds](https://dlmf.nist.gov/10.17) give
`|Ω_d(z)|+|Ω_d'(z)| ≪ (1+z)^(−(d−1)/2)` for z≥0.
For the derivative one can use the recurrence for z^(−ν)J_ν(z); both functions are bounded near zero.

## 2. Contractive replacement on a single prime window

Choose β strictly between (d+3)/(2d) and 2/3, put U=dβ, R=L^(−1/2) and w(r)=r^(−U). Work in the Banach space of signed measures on (0,∞) with ∥μ∥_w=∫w d|μ|. Set r_n=n^(1/d)/L. For r≥R let x=(Lr)^d and replace δ_r by the uniform measure D_r on r_p with x<p≤x+x^(2/3). For r<R set D_r=0. The resulting operator D has norm ≤1 because its nodes all lie to the right. Its measurable kernel satisfies d_p(r)≪(log p)p^(−2/3) whenever the coefficient of δ_(r_p) is nonzero, and that only happens for r≤r_p. This follows from the short-interval PNT and p≈x. No prime correlation assumption is used.

Define K by the output density against dμ_d(u)
`Ω_d(ru) − ∫Ω_d(vu)dD_r(v)` on input δ_r, then integrate against the input measure. For r<R, absolute weighted integration gives O(r^(U−d)). For r≥R, |v−r|≪r x^(−1/3); the derivative bound makes the integral
`≪ r^(U−d) x^(−1/3) ∫_0^∞ z^(d−U)(1+z)^(−(d−1)/2) dz ≪ r^(U−d)x^(−1/3)`.
Integrability here is exactly U>(d+3)/2 at infinity; at zero we have U<d. For the small-r kernel there is no derivative factor and integrability follows from the same inequalities. Divide by w(r). Below R the ratio is O(R^(2U−d)), tending to zero. Above R it is
`O(L^(d−2U) x^(2β−1−1/3))=o(1)`
uniformly, since β<2/3 and x≥L^(d/2). This justifies defining K as an operator with norm κ=o(1). It also ensures absolute Fubini for pairing the *difference kernel* with any g_t, since g_t(u)/w(u) is bounded.

For a finite-norm discrete coefficient vector z, write V(z)=∑z_nδ_(r_n), so ∥V(z)∥_w=L^U∑|z_n|n^(−β). Put μ=(I+K)^(−1)V(z), and define T by V(Tz)=−Dμ. Hence
`V(z+Tz)=(I−D)μ+Kμ`.
Test against g_t. By the Gaussian–Bessel identity and the justified difference-kernel Fubini, Kμ(g_t)=t^(−d/2)(I−D)μ(g_(1/t)). Applying it twice makes the displayed measure invariant on this pair of Gaussian tests, which is the exact theta reciprocity needed below. No claim about a Fourier transform on a noninteger-dimensional Euclidean space is used.

## 3. Close the Euler product with a separate pointwise estimate

Let |z|_β=∑|z_n|n^(−β). Then ∥T∥≤(1−κ)^(−1), and |Te_1|_β≤κ/(1−κ) since D_{r_1}=0. At a single output prime, the kernel coefficient estimate gives
`|(Tz)_p| ≪ (log p)p^(β−2/3)|z|_β/(1−κ)`,
by bounding the input variation over r≤r_p by r_p^U∥μ∥_w. This is independent of the norm estimate on T and tends uniformly to zero as the first allowed prime tends to infinity.

For a real prime vector c let A(c) have completely multiplicative coefficients c_p (zero on omitted primes) and let U(c)=A(c)−e_1−c. Ordering prime factors and then allowing all ordered tuples, including repetitions, gives |U(c)|_β≤r²/(1−r) for |c|_β≤r. Telescoping gives Lipschitz constant (1−r)^(−2)−1 on that ball. On the closed ball r=1/8 the map c↦T(e_1+U(c)) is a strict contraction sending the ball into itself for κ sufficiently small. At its fixed point z=e_1+U(c) and z+Tz=A(c), so the multiplicative measure obeys the Gaussian reciprocity. The pointwise estimate gives |c_p|≪p^(−δ) for any fixed δ<2/3−β, and increasing L ensures all |c_p|≤1.

## 4. Mellin conclusion

Let Θ(t)=∑a(n) exp(−πt r_n²). The reciprocity just proved says Θ(t)=t^(−d/2)Θ(1/t). For t≥1, the bound |a(n)|≤1 gives Θ(t)=O(exp(−πt/(2L²))) with fixed L,d. For Re s>1, absolute Mellin integration yields the displayed completion. Splitting at 1 and using reciprocity continues it to the entire symmetric integral
`∫_1^∞ Θ(t)(t^(ds/2)+t^(d(1−s)/2))dt/t`.
The same exponential bound gives growth exp(O(R log(2R))) in |s|≤R. Dividing by the gamma factor gives an entire finite-order F with F(0)=0 and first coefficient 1, hence nonconstant. Complete multiplicativity gives the reciprocal linear Euler factors, and their logarithmic coefficients a(p)^k/k satisfy the Selberg bound with θ=0. The degree of the single gamma factor is d. Moreover the diagonal prime sum converges absolutely, by decay of c_p, although we do not claim Gu's specific primitive-pair constructions here.

The threshold d>9 is just the compatibility of the kernel integrability lower bound on β with the single-prime pointwise upper bound β<2/3. This supplies two independent quantitative checks, rather than inheriting the Hilbert-space interpolation in the linked preprint. The same distinction occurs in [Petersen physical edge reads](https://github.com/eliottcassidy2000/math/blob/d665253fe3968642711a0d603d40139285aa38fe/research/petersen-exact-two-read-nonlinear-port-reconstruction.md), [Gilbreath physical-depth gain](https://github.com/eliottcassidy2000/math/blob/a6972797489dcd9be92aa77ee1286337b74277c1/research/gilbreath-marked-all-depth-sharp-derivative-and-read-noise-gain.md) and the [Petersen branch-port distinction](./harborth-petersen-six-matching-energies-miss-the-branched-exit.md), where global and marked bounds answer different questions; no formal transfer between the problems is used.
