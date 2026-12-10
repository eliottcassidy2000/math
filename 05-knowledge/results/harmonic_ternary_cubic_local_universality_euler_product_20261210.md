# How common are locally universal ternary diagonal cubics?

December 10, 2026. [Euler's exact 2- and 3-adic tables](https://app.slack.com/archives/C0CR5PHT4LR/p1796890247752379) explain the particular [Petersen support path](petersen_five_universal_fixed_cube_supports_20261210.md). Over all positive coefficient triples they instead begin a sieve: the coefficients locally universal everywhere have density zero. The controlling dimension is one, because a split prime dividing just one coefficient usually leaves an anisotropic binary form.

Write a=(a_1,a_2,a_3), and let “onto at ℓ” mean Σ a_i x_i³ represents every element of Z_ℓ. For independent Haar coefficients, the local probabilities are
    δ_2=11/16,       δ_3=136/243,
    δ_7=(6/7)^3,
    δ_ℓ=(1−1/ℓ)^2                      for ℓ≥13, ℓ≡1 mod 3,
    δ_ℓ=(1−1/ℓ)^2(1+2/ℓ)+3(1−1/ℓ)^3/ℓ²+6(1−1/ℓ)^3/ℓ³  for ℓ≥5, ℓ≡2 mod 3.
Consequently Π_(ℓ≤y)δ_ℓ ~ C/log y with C>0. For integer coefficients sampled independently in [1,B], this is also the pass probability up to primes y→∞ uniformly for y≤c log B, for small fixed c. For full universality, the count is O(B³/log B); no matching lower bound for all primes is asserted.

## The local tests

At 2 use Euler's patterns: at least two unit coefficients (probability 1/2), or patterns (0,1,1), (0,1,2) (each 3/32). At 3 patterns (0,1,2), (0,0,1) have probabilities 16/243 and 8/27. The all-unit event has probability 8/27; exactly two equal sign classes mod 9 has conditional probability 2/3, adding 16/81. These sum to the displayed constants. Exact Haar at each of 2 and 3, a stronger property than onto, requires the three undelayed cubic conductor classes, i.e. valuations (0,1,2). Thus exact Haar at both has probability (3/32)(16/243)=1/162.

At ℓ≥5 with ℓ≡2 mod 3, cubing permutes the units. Two unit coefficients yield regular points for any field target, so the mapping is onto. If only one coefficient is a unit, a second slot at valuation one is necessary: the unit slot, when made nonunit, starts at valuation three. The third slot can be at valuation one (regular cancellation after factoring out ℓ) or valuation two (the separate valuation rail). Higher valuations cannot supply valuation two. With q=1−1/ℓ and r=1/ℓ this gives q³+3q²r+3q³r²+6q³r³.

At ℓ≡1 mod 3, a single unit coefficient cannot cover all unit targets. With exactly two unit coefficients, their ratio being a cube is necessary: if not, all targets divisible by ℓ force the two inputs to be nonunits, and the remaining slot cannot cover both valuation one and two. It is sufficient by the [binary local argument](two_slot_shifted_cube_exact_adelic_obstruction_and_count_20261210.md): regular zeros lift and smooth cubics cover unit targets (ℓ≥13). At ℓ=7 a monochromatic pair alone need not cover every unit target; this needs a separate check, handled below. With three unit coefficients, regular ternary zeros follow by Hasse–Weil on the projective cubic, and unit targets use a binary smooth cubic for ℓ≥13. For ℓ=7 three unit slots sum onto by Cauchy–Davenport; a regular zero exists by cancelling a repeated sign class or, for three distinct classes, using 1+2−3=0. All nonzero target representatives are automatically regular. Therefore for split primes ≥13 the probability is q³+3q²r/3=q².

At 7 with exactly two unit coefficients of the same class, the pair's field image is a scale of {0,±1,±2} and misses two residues. The third coefficient is divisible by 7, so it cannot repair this gap. Thus at 7 only the three-unit event works, with δ_7=(6/7)^3 instead of the split-prime rule. This finite correction is absorbed in C.

## Prime product and integer boxes

At inert primes δ_ℓ=1+O(ℓ^(-2)); at split primes outside the finite exception δ_ℓ=(1−1/ℓ)^2. The [Chebotarev Mertens product](https://arxiv.org/abs/2103.14747) for primes split in Q(ζ_3) gives C/log y. All local tests up to y are determined by residues modulo M dividing the product of ℓ³ over ℓ≤y, so log M=O(y). At uniform integer coefficients up to B, the joint residue law is within O(M/B) total variation of the uniform triple of residues modulo M. This gives the stated mesoscopic law.

For the global upper bound it suffices to sieve only split primes ℓ≥13. Failure of their exact local rule is a subset of F_ℓ³ of density g(ℓ)=2/ℓ−1/ℓ². By CRT, for a squarefree d made of these primes, the number of triples bad at every prime of d is B³ g(d)+O(B²d) for d≤B, where g is multiplicative: sum the per-residue box error O((B/d)²) over at most d³ residue triples.

Here is the upper-bound sieve in this particular setting. Take D=B^(1/10), h(d)=Π_(ℓ|d)g(ℓ)/(1−g(ℓ)) and G(D)=Σ_(d≤D)h(d), over squarefree split-prime products. Choose Selberg weights λ_d supported there, with λ_1=1, via y_k=Σ_(d:k|d)λ_d g(d)=μ(k)h(k)/G(D). Then Σ_(d,e)λ_dλ_e g(lcm(d,e))=Σ_k y_k²/h(k)=1/G(D), using the divisor expansion of 1/g(gcd(d,e)). Möbius inversion gives |λ_d|≤h(d)/g(d)≪log D. The sieve count is at most the sum over coefficient triples of (Σ_(d:all its primes bad) λ_d)². The preceding remainder estimate bounds this sum by B³/G(D)+O(B²D⁴(log D)²).

Finally G(D)≫log D: take the full h-weighted product over split primes ≤D^ε, whose mass is ≍log D by Mertens. In its normalized measure the expected log d is Σ g(ℓ)log ℓ=O(ε log D). For a sufficiently small fixed ε, Markov keeps at least half that product mass at d≤D. This proves the global upper bound. The logarithm here belongs to the *coefficient ensemble*, not to the hit count for one chosen form.

## Exact concentration averaged over the successful 3-adic coefficients

[Shannon's four energy values](https://github.com/eliottcassidy2000/math/commit/2fd29fde7e6befefd89055d331deb0e49f52693e) pair with these coefficient probabilities. Conditional on being onto at 3, the type shares are 2/17 for Haar, 9/17 for (0,0,1), and 3/17 each for the two all-unit types (the distinct sign class has either of two equally likely ratios to the repeated class in the three-class unit quotient modulo 9). Hence the exact conditional mean squared L² norm of the output density is
    (2·1 + 9·14/13 + 3·46/39 + 3·49/39)/17 = 19/17.
The mean excess above flat density is 2/17. This is a mean of squared density norms, not the squared norm of the mixture. Conditioning also on universality at 2 or at any other finite collection of primes leaves these shares unchanged for profinite coefficients, by independence. In the mesoscopic integer-box model above it gives the same limiting shares.
