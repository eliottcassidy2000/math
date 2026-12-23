# Sharp information price of a hidden Andrica hole: Toeplitz moment completion

Complements [the conditional Selberg pair bank](https://github.com/eliottcassidy2000/math/commit/8d9ba154174b5b2a3eab5197ad7b6512a6ea97d9) and Euler/Euclid's variance-blindness examples. This result is a sharp deterministically provable information theorem, not a claim about actual prime gaps.

Circle of length L, fixed interval J of length h, forced density a>0 on J. Put m=ah and w=h/L. Let G be the K by K Toeplitz Gram of the forced uniform measure, G_ab=a integral_J exp(-2pi i(a-b)t/L)dt, 0<=a,b<K. Suppose an unknown nonnegative measure mu dominates this forced measure, and its first K-1 nonzero Fourier moments all vanish. Its total mass is M.

**Exact sharp completion threshold.** Such a measure exists iff M>=lambda_max(G). Necessity: the remainder mu-a1_Jdt is nonnegative, with Toeplitz moment matrix M I-G. Sufficiency: any positive semidefinite finite Toeplitz matrix T has a representing positive measure on the circle. Here is a short proof to avoid a hidden extension assumption. Represent T as a Gram of K vectors v_0,...,v_(K-1); Toeplitz equality makes the shift v_j->v_(j+1) an isometry from the span of the first K-1 vectors onto the span of the last K-1 vectors. Extend it by an arbitrary unitary between orthogonal complements in the same finite-dimensional Gram space. Its spectral measure at v_0 gives the required moments (equivalently reflect the circle if the Gram convention is reversed). Add this remainder to the uniform hole. All first K-1 moments now vanish exactly. The result includes singular T and M=lambda_max.

**Explicit sharp scale.** After centering J by a diagonal unitary, G_ab=m sinc(pi(a-b)w). Trace gives lambda_max<=Km. The unit constant vector and sinc(z)>=1-z²/6 give
```
Km [1 - pi² w²(K²-1)/36] <= lambda_max(G) <= Km.
```
Indeed sum_(a,b)(a-b)²=K²(K²-1)/6. Thus for Kw=o(1) the required hidden mass is (1-o(1))Km. The same conclusion holds asymptotically even for *bounded ordinary densities*: if Kh<=L, repeat the same physical interval at the K equally spaced phases. The K disjoint copies with density a have total mass Km, and all K-1 Fourier moments vanish by the roots-of-unity sum. In particular this construction has density <=a and contains the original marked interval.

For Andrica, L=2X, h=floor(sqrt X), a=h². An observed zero-frequency budget M=O(h³ log^b X) can hide a physical Andrica-sized maximal deficit from every first K-1 Fourier test whenever K<=M/h³ (and Kh<=L). If extra mass is desired, positive measure completion is exact; a capped density can be achieved by adding a uniform background only outside replicated intervals, respecting the K-fold symmetry, as long as M<=aL. Conversely K>(1+o(1))M/h³ detects it when those tests all vanish. This gives a sharp log^b budget within the abstract positive-energy model. The hypothesized actual arithmetic energy is a far narrower family, so this is not a lower bound on all possible prime-specific proofs.

The exact PSD threshold also works for nonzero known Fourier moments: replace M I by the full observed Toeplitz matrix and check PSD after subtracting G. The sharp hidden-mass statement is the special completely silent bank.

Three historical roots and peer links:
- [June Lonely Runner Toeplitz PSD dual](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md): reverse the earlier cover-positivity argument into an exact completion theorem.
- [Cyclic wheel private holes](https://github.com/eliottcassidy2000/math/commit/b163d3cf4367fafbef31d726fddb3ebcb70063f9): replication at roots of unity rather than solely total hole counting.
- [Gilbreath contact-gcd](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-pair-cycle-contact-gcd.md): equally spaced cyclic marks annihilate complete frequency bands.
- [Euclid global variance blindness](https://github.com/eliottcassidy2000/math/commit/8ce01bf9df444c8cb6b23cb321b0c9eb33b0d171): here, even several exactly silent frequency tests can be hidden at a quantified energy price.

This proves why the low Fourier band must have the scale of the scalar energy budget in the purely geometric construction, and why the baseline-subtracted O(log X) route is the natural economical alternative to the RH-scale log² bank.
