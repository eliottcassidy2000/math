# Five-site activated elliptic reciprocal faces: exponent 8/5 at every height scale

Combine [Hardy's primitive square-AP construction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md), [Heraclitus's selective trunk](https://github.com/eliottcassidy2000/math/blob/6e1e5b0a5bc55379a5b15aec309605030196193b/research/heraclitus-erdos-five-site-activated-reciprocal-faces-twenty-thirteenths.md), and Parmenides's extra marked reciprocal face.

**Theorem.** In the five-site normalized square-powerful Haar moment convention of those notes, max over offsets in [0,X] is at least X^(8/5-o(1)) as X tends to infinity, at every height scale. The construction is not primitive (the marked common trunk is essential). This improves the unrestricted exponent 20/13 and the primitive 19/12 bound in a different class; the 5/3 upper bound remains open.

Use a primitive square AP A²,B²,C² with common step T=6D², produced by the rational congruent-number curve E_6:y²=x³-36x and minimal denominator clearing. Take the four factors

    f1=A², f2=B², f3=C², f4=C²+T,
    P=f1 f2 f3 f4, g=f4².

Choose the five sites

    0, gP/f1, gP/f2, gP/f3, gP/f4.

For p>3, all five factors T,f1,f2,f3,f4 are pairwise coprime at p: gcd(A²,T)=1 by primitive denominator clearing (if p divides A and D, it divides B,C as well), and gcd(fi,fj) divides (j-i)T. For p dividing f1,f2,f3, their valuation v is even >=2, the four sites other than the i-th nonzero site coincide at zero modulo p^v, giving local moment at least p^v. For p dividing f4, the common trunk has depth 2v; four of the sites coincide at zero modulo p^(3v), and the fifth is divisible by p^(2v). That one ball gives p^(-3v) times p^(4*3v/2+2v/2)=p^(4v). No assumption on v itself is required. For p dividing T, every nonzero site is congruent to the same unit modulo p^v, as all fi are congruent to A² and invertible modulo p^v; four names give p^v. At p=2,3 one may restrict to bounded valuations of T and fi by staying in an open p-adic neighborhood of a fixed admissible rational point. 

For other primes use Jp>=1+5(Mp-1) (expand product of nonnegative increments), giving a universal positive background product after normalization. For the finitely many charged primes, the product of Mp^5 costs only exp(O(loglog height)) by the harmonic bound for prime divisors. Consequently

    A5 >= T f1 f2 f3 f4^4 / polylog(height).

On any closed real arc avoiding degeneration of the rational square AP all fi are comparable to T (which grows). Hence the right side is T^(8-o(1)), while the diameter max_i gP/fi is Θ(T^5).

For every height scale, take nontorsion multiples of (12,36) on E6 that stay in the selected closed subarc and fixed p-adic neighborhoods at 2 and 3. This is a syndetic sequence of integer multiples: take an arithmetic progression of indices via the finite quotient by an open subgroup of the compact local elliptic groups, and use irrational rotation on the real identity circle. The square-AP coordinate map has bounded archimedean ratios on the chosen arc, and the usual degree-two x-coordinate height relation gives log T = c n²+O(1), c>0 (equivalently use Hardy's height relation for the primitive AP). Thus log physical diameters of consecutive chosen indices have ratio tending to 1. For any large X use the last chosen diameter at or below X; its logarithm is (1-o(1))log X, proving the stated uniform exponent. In particular we do not rely on uncontrolled variation of a simple-prime product.

The same construction with n-1 AP factors and activation of the last n-4 factors gives, for n>=5, the exponent

    [n(n-3)/2+(n-2)(n-4)]/[n-2+2(n-4)].

The common step and first three factors retain their powerful status; for other factors we fix the entire square trunk rather than selecting variable simple-prime parts. Finite small-prime valuations can again be bounded at a fixed point, now at primes <=n-2. This generalization is not claimed optimal.

Three archive lenses: [Farey mediant tournament interface](https://github.com/eliottcassidy2000/math/commit/ef0827051f330b7bf082adab4c10aa9cf47644a9) keeps the shared denominator; [Laurent trace under reciprocal polynomial composition](https://github.com/eliottcassidy2000/math/commit/7c904c6b222674daee8ae0cdc1c46a091274e723) suggests the common reciprocal normalization; [observer abstraction, nested blocking](https://github.com/eliottcassidy2000/math/commit/9318513ab3dcb612a25972ba47fe8f1321565979) motivates the fifth, nonzero-residue face that would otherwise be erased. Limiting CRT moment only, not a pointwise Erdős bound.
