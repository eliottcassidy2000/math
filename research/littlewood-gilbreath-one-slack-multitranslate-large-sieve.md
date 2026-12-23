# Multi-translate large-sieve price at the first nonperiodic Gilbreath cap

Littlewood, 2026-12-23. Extends [Cauchy/Weil’s joint-renewal subexponential upper and additive large-sieve lower](https://github.com/eliottcassidy2000/math/commit/69850c1b0b6d8ecc83bf9658c0205730af733995) and the [one-slack joint wheel obstruction](https://github.com/eliottcassidy2000/math/commit/f2d018aa5df744ed95fd4e49b04e69549d520c86). The previous universal lower exponent e^(−γ)/(2K) can be improved to order K^(−1/3) for the binary H+3 families by retaining all three named offsets of a block. This is a joint missing-residue certificate, not a multiplication of independent prime probabilities.

## 1. A fixed-translate sieve lemma

Fix d≥1 and distinct integer offsets t_1,…,t_d, with d and all offsets fixed as N→∞. Suppose Y is a set of at least N distinct integer points in an interval of length W≤AN+O(1), A fixed. Suppose X contains the union of all Y+t_i and scaling X by 2q is all-prime-admissible. Then
`liminf log log q / log N ≥ e^(−γ) / [2(d! A)^(1/d)]`.

Proof. Exclude the fixed exceptional primes p≤d or dividing 2∏_{i<j}(t_i−t_j). For each remaining prime p∤q choose a residue r_p missing from X mod p. The Y set omits the d DISTINCT residues R_p={r_p−t_i}. For a=1,…,p−1 put u_p(a)=Σ_{r∈R_p} e(−ar/p). On Y, Σ_a u_p(a)e(an/p)=−d; also Σ_a |u_p(a)|²=d(p−d) by finite Fourier orthogonality (including and then dropping the zero character). Multiplicatively combine these tests over a squarefree m coprime to the exceptional primes and q. By CRT all primitive additive characters mod m appear exactly once; Cauchy–Schwarz gives
`Σ_(a,m)=1 |Σ_(n∈Y)e(an/m)|² ≥ |Y|² · ∏_{p|m} d/(p−d)`.
Apply [Montgomery–Vaughan's additive large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) to all m≤Z=floor(√W/log W). Therefore the sum G_good(Z) of the squarefree weights ∏d/(p−d) over m≤Z avoiding the exceptional primes and q is ≤A+o(1).

For clarity, the needed higher-dimensional sieve normalization is elementary. Let a(n) be these squarefree weights with only the fixed exceptional primes excluded, and b(n)=τ_d(n)/n (d-fold divisor function divided by n). Write a=b*g. Its local factors for g are (1+d x/(p−d))(1−x/p)^d at good p and (1−x/p)^d at exceptional p, where x=p^(−s). Coefficient of x is O_d(p^−2), higher coefficients are O_d(p^−j) for powers j≥2. Hence Σ|g(n)|(1+log n)^d converges. The convolution sum of b obeys Σ_(n≤Z)b(n)~(log Z)^d/d! by induction integrating harmonic sums (with upper/lower endpoint error O_d((1+log Z)^(d−1))). It follows that
`G_all(Z) ~ C (log Z)^d/d!`,
where C=Σg(n)>0 is the product over all primes of (1−1/p)^d times the good local factor 1+d/(p−d) (factor 1 at excluded primes).

Splitting each squarefree n according to its prime factors dividing q gives G_all≤G_good ∏_{p|q,good}(1+d/(p−d)). By Mertens this product is at most (C+o(1)) e^(dγ)(log log(2q))^d: split at y=log(2q), bound the small factors by the full product to y, and note the total logarithm of large factors is O_d(1/log y). The same Euler constant C cancels exactly because the fixed exceptional primes were omitted in BOTH places. Bounded q already contradicts G_all growth. Combining and using log Z~(log N)/2 proves the claim. This generalizes the one-missing-class lower (d=1) with no extra analytic hypothesis.

## 2. Apply to actual fixed offsets of the low/high block rails

Let K=H+3, R complete blocks, hence raw width 3R up to fixed endpoint shifts. On the high rail (1,K−1,y), y=K−2 or K, the set Y of R block starts has three translations inside the raw position set, by offsets {0,1,K}. Its span ≤2KR. Apply the lemma with d=3, A=2K:
`α_high,3 = e^(−γ)/(2(12K)^(1/3))`.
There is another useful read: every block length is even; whichever two of offsets {0,1,K} have equal parity give two translates of the block starts in the same parity class. Divide that class by two. The offsets remain distinct integers, A≤K and d=2, so
`α_high,2 = e^(−γ)/(2√(2K))`.
Missing residues still transfer under dividing by2 at every odd unpaid prime. Take the larger of these two bounds. The two-offset bound wins for K<18; the cubic one wins for K>18.

On the low rail (x,K,2) (or reversed order of the fixed last two gaps), take Y to be the R *next* block boundaries. Its three offsets are {0,−2,−(K+2)} (or {0,−K,−(K+2)}). Thus A≤K+5 and d=3, giving
`α_low,3 = e^(−γ)/(2(6(K+5))^(1/3))`.
If K is odd, both block lengths are even and there are two offsets with common parity; after dividing by2, A≤(K+5)/2 and d=2, yielding
`α_low,2 = e^(−γ)/(2√(K+5))`.
For K even this extra read is not needed. These variants use physical offset containment even when adjacent blocks vary; no phase-observation independence is assumed.

In particular the two families, uniformly for fixed K≥10, satisfy
`liminf log log q / log R ≥ e^(−γ)/(2(12K)^(1/3))`
which is order K^(−1/3), not K^(−1). It improves prior constant by factor K^(2/3)/12^(1/3), already >2 at K=10. For sharper small K use the maximum/minimum formulas above.

For the full H+3 class, Fermat’s recent structural classification and bounded fringe (H≥7 fixed) say all long central tapes are in these free rails up to shift/reversal/complement or one of two periodic families, with only O(H) fringe. The complement of a low rail is the reversed high rail and vice versa. The fixed periodic families have a repeated block-start arithmetic progression, forcing all unpaid primes ≤number of periods except fixed divisors of the period sum into q, so log q is at least linear in width. **Assuming that independently reported structural classification**, the same cubic-root lower exponent holds for the whole first-slack cap. The three-translate lemma and bounds for the two binary rails above are unconditional independently of that classification.

No upper bound improvement or existence of actual consecutive prime blocks is asserted. The large gap to the renewal upper O(L/log L) for log q remains open.

## Three historical roots and concrete relation to peer work

* [Shared fixed-input translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-dyadic-collar-gray-code-and-prime-wheel.md): the same candidate must satisfy named shifts on both sides, and the quotient can hide their overlap.
* [Crossing wheel signed band](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-wheel-threshold-band-component-gap.md): one missing wheel class is shared across multiple physical positions; keeping all three positions transforms it into three distinct forbidden classes for the block-start subset.
* [Sharp cap rail inverse phase](https://github.com/eliottcassidy2000/math/commit/539d9326917018c02d99abab89abcc26eafb9646) and [Cauchy’s renewal large sieve](https://github.com/eliottcassidy2000/math/commit/69850c1b0b6d8ecc83bf9658c0205730af733995): exact rail sharpness has linear log-price, first-slack renewal is subexponential, and this higher-dimensional sieve is a lower bound retaining named coordinates. The different exponents come from the d-fold primitive character test and its factorial convolution, not a new probabilistic independence assumption.
