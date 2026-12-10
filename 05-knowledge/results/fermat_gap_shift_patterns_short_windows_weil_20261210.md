# Shifted Fermat probes: arbitrary local patterns and short CRT windows

**Status: PROVED.** A local-to-short-window statement about sieve indicators, not about integer squares or prime detection. Research checkpoint, 2026-12-10.

The [two-shift elliptic calculation](fermat_gap_pollock_elliptic_correlation_weil_20261210.md) determines exact corrections to a joint sieve density. This note shows which correlations can be controlled uniformly in short windows. The [bounded-step packets in the #158 Slack thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796902017847389) suggest asking for bounded-step *patterns* rather than just two good positions. Here “packet” means a set of requested accept/reject outcomes for local gap probes; no operand-disjointness is transported. The [translated Pollock census](https://github.com/eliottcassidy2000/math/commit/188ba4daa273c06dd8b2d0c70e8838f62e25e584) is a separate motivation for keeping the reading at every shift.

## There are no nonempty square subproducts of distinct translated quadratics

Let p be odd and let s₁,…,s_m be distinct in F_p, m<p. Set f_i(x)=(x+s_i)²−2. **No nonempty product of the f_i is a square**, even over the algebraic closure.

If 2 is nonsquare, the two roots of any f_i lie in different additive cosets modulo F_p, and the roots from different shifts are disjoint. Otherwise fix a²=2. View f_i as the edge joining −s_i−a to −s_i+a in the graph on F_p with edges x↔x+2a. This graph is one cycle of length p. The f_i give distinct edges; a nonempty proper subset contains a vertex of odd degree, so at least one root has odd multiplicity. In particular, pairwise contact of roots does not by itself defeat simultaneous square-root cancellation. The boundary is genuine: the product over all p shifts when a∈F_p is (x^p−x)².

## Local pattern and Fourier estimates

Mark each shifted test with an arbitrary requested bit: accept if f_i is a square, including zero; reject otherwise. Let J_p(x) be the indicator that all m marks match and let α_p be its mean. Replacing the individual factors by (1+ε_i χ(f_i))/2, where ε_i is +1 for accept and −1 for reject, changes J_p only at the ≤2m exceptional roots and by ≤1 there.

Expanding the product leaves one constant and 2^m−1 nonempty character terms, each with absolute weight 2^-m. Each squarefree part has degree ≤2m and positive degree by the edge lemma. If one drops even factors in a product, the original character differs from that of its squarefree part only at omitted roots, costing at most 2m. Using the usual [mixed Weil estimate](https://www.sciencedirect.com/science/article/pii/S0022314X05000983) for a linear additive phase (and the ordinary character estimate at zero), the unnormalized Fourier transform therefore obeys
~~~
|Σ_x J_p(x) − p/2^m| ≪ m√p,
|Σ_x J_p(x)e_p(tx)| ≪ m√p    (t ≠ 0).
~~~
The constant is absolute. The affine gap-coordinate change in the Fermat sieve is bijective mod p, so both conclusions are unchanged by it. For any fixed ε>0, if m ≤ (1/2−ε)log₂p and p is large, every prescribed pattern occurs, uniformly over the distinct shifts. This is phase control for the local indicator, not for integer factor pairs.

## Composite periods, keeping the exact local means

Fix m, let Q be the squarefree product of a bank of odd primes, and impose m translated tests at each factor of Q (for simplicity take them distinct at that factor). Write J_Q(c)=∏_{p|Q}J_p(c mod p), α_Q=∏_{p|Q}α_p. The individual means may be computed exactly, e.g. by the elliptic formula at the special two-point Pollock shifts. For any interval I of consecutive integers,
~~~
Σ_{c∈I} J_Q(c) = |I| α_Q + O_m(Q^(1/2+o(1))),
~~~
uniformly in the translate, the marks, and the prime bank, as Q grows with m fixed.

For the proof, remove whole periods exactly. The complete transform at a nonzero frequency t factors by CRT, and is bounded by C_m^ω(Q) √Q √gcd(t,Q); where p divides t use the trivial bound p. The transform of a consecutive interval of length ≤Q is bounded away from zero frequency by Q/[2 min(t,Q−t)]. Group the completion sum by d=gcd(t,Q); its absolute error is therefore
~~~
≪ C_m^ω(Q) √Q (log(2Q)) ∏_{p|Q}(1+p^(-1/2)).
~~~
For squarefree Q the extra factors are Q^o(1) at fixed m (split off finitely many small primes, apply an arbitrarily small fixed power bound to the rest). For sufficiently large primes in the bank the main density is bounded below at each factor by a positive constant depending only on m. Thus windows of length Q^(1/2+ε) have asymptotic relative counts, provided no bounded-prime factor is locally empty. The error bound itself allows empty local factors. This does not cover growing m across a growing CRT bank with the same uniform exponent, nor intervals at the scale of the square-root barrier.
