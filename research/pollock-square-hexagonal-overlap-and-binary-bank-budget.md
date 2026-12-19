# Square/hexagonal Pollock shells overlap at exponent 3/4

**Result.** The two planar sections have individually large but sparse norm images. Their intersection is of order X/(log X)^(3/4), not the independent estimate X/log X. Yet their union still has zero density. This quantifies what can and cannot be gained by combining [Euler's two exact positive sections](https://github.com/eliottcassidy2000/math/blob/decfa3d8c85f5e9a6888f4f47e4d1dffcc8b60fc/research/euler-pollock-square-and-hexagonal-four-term-sections.md). “Intersection” means common normalized norm labels, not equal raw tetrahedral sums, whose offsets are different.

Let G and E be the sets of positive integers represented by x²+y² and x²+xy+y², respectively. The Gaussian and Eisenstein Euclidean norm characterizations give G: even valuation at every prime 3 mod 4, and E: even valuation at every prime 2 mod 3. For G∩E the unconstrained primes are exactly those 1 mod 12. In particular 2 and 3 each require even valuation (each is inert on the *other* side). The shared norm Dirichlet series is
```
 D(s)=∏(p≡1 mod 12)(1-p^(-s))^(-1) ∏(p≠1 mod 12)(1-p^(-2s))^(-1).
```
For the good primes the product of the four real character factors modulo 12, each to the 1/4 power, has exactly the required local factor. At any other unit class two characters are positive and two negative, giving (1-p^(-2s))^(-1/2) before adding the correction. Thus D(s)=ζ(s)^(1/4) H(s), with
```
 H(1)= [(1-1/2)(1-1/3) ∏_(χ≠χ₀ mod 12) L(1,χ)]^(1/4)
       × (1-1/4)^(-1)(1-1/9)^(-1)
       × ∏_(p≡5,7,11 mod 12)(1-p^(-2))^(-1/2).
```
The second-order product converges absolutely for Re(s)>1/2. The fixed-modulus Dirichlet L-functions are nonzero at 1 and in a standard zero-free region with a possibly reduced constant, so [Selberg–Delange](https://tenenb.perso.math.cnrs.fr/PPP/On-SD.pdf) gives (H(1)/Γ(1/4)) X/(log X)^(3/4) with relative error O(1/log X). The identical argument for a single quadratic character yields leading constants K_G,K_E at exponent 1/2, each with relative error O(1/log X). Inclusion-exclusion therefore gives
```
 |(G∪E)∩[1,X]| = (K_G+K_E) X/(log X)^(1/2)
                   - (H(1)/Γ(1/4)) X/(log X)^(3/4)
                   + O(X/(log X)^(3/2)).
```
The ordinary shell sizes at X=10^6 are 216341 and 180874; exactly 46358 are shared. Direct enumeration needs only the nonnegative sector for the hexagonal form (rotate or reflect into x≥y≥0) and the nonnegative quadrant for the square form.

## A growing-menu requirement for this type of five-term proof

Use comparable index cap U and center m=O(U), for each chart fixed. For either Euler section there are O(U) possible positive fifth indices and only O(U²/√log U) possible normalized residual norms allowed by |x|,|y|=O(U); the latter follows from the above count with X=C U², for fixed C. Repetitions of outputs and positivity restrictions only decrease this bound. A bank of B(U) such chart instances, each with its own fixed center and either of Euler's choices of ratio, covers at most O(B(U)U³/√log U) bounded outputs. Consequently any such bank covering an interval of length ≍U³ must have B(U) ≫ √log U. In particular a bounded menu across comparable heights cannot overcome the binary-norm sparsity. This is a necessary complexity lower bound on this proof route, not on arbitrary positive representations or an upper bound on the actual number of centers needed. It also does not restrict Shannon's unsuppressed cubic FCC chart.

The operation follows the [Pollock local-versus-global card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/pollock-local-vs-global) and strengthens the [one-chart zero-density comparison](https://github.com/eliottcassidy2000/math/blob/5e9747617f20673d9fe10f906f20d25b8145f3d6/research/pollock-dyadic-shell-density-and-marked-solid-parity.md). The Euler factors compare the named norm channels before union, in the spirit of the [marked dyadic/ternary precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); they do not add new directions to an individual planar orbit. Compare [the fixed-moment bound](https://github.com/eliottcassidy2000/math/commit/5c940ef3dcb4f52cdf803f9d5ff4915980e4ffdc), where the scarcity is within a moment fiber rather than in the binary norm image.
