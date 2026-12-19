# Relative prime correlations would put prescribed consecutive gaps in every fixed carry chamber

The [rough adjacency construction](https://github.com/eliottcassidy2000/math/blob/75607885bf8fb35ca1d6b9b6118df144f1c2c4a5/research/euler-gilbreath-rough-adjacency-in-every-carry-chamber.md) makes all interveners composite but does not turn the selected survivors into primes. The distinction can be expressed in terms of relationships between prime tuples, without giving the individual prime labels hidden extra information.

**Conditional result.** Assume the usual Hardy–Littlewood first-moment asymptotic for fixed admissible primitive affine prime tuples, and the averaged two-translate correlation hypothesis below. Then for every fixed finite positive integer half-gap word, one fixed odd dilation of it occurs on actual consecutive primes in *every prescribed fixed nonempty Zeckendorf carry chamber*, infinitely often. The same initial seed can have all six sandwich flanks prime. No assertion is made for growing gap length or growing chamber depth here. In particular this does not decide the wall anchored at the first prime 2.

## 1. The relative hypothesis and the phase it decides

Let L_i(n)=a_i n+b_i, 1≤i≤k, be a fixed admissible primitive tuple with distinct rational roots and a_i>0. Set f(n)=∏_i Λ(L_i(n)). Write S>0 for its singular series. The first-moment assumption is X^(-1)∑_{n≤X} f(n)→S. For h≥1 let S(h) be the local singular series of L_i(n) and L_i(n+h) together when all their rational roots are distinct. There are only finitely many excluded shifts. With H=⌊(log X)^(k+2)⌋, assume
    (1/H) sum_{1≤h≤H, distinct roots} | X^(-1)∑_{n≤X}f(n)f(n+h) − S(h) | → 0.
Uniform prime-tuple asymptotics for these shifts suffice, but this mean condition is weaker. The theorem needs actual two-translate information, not merely separate prime counts in each residue class.

For every irrational θ we prove X^(-1)∑_{n≤X}f(n)e(θn)→0, with e(t)=exp(2πit). The shift-averaged van der Corput inequality bounds its squared modulus by the diagonal O((log X)^k/H), plus twice the real part of the triangular Cesàro average
    (1/H) ∑_{h=1}^{H-1}(1−h/H)e(−θh)S(h) + o(1).
The diagonal bound follows from f(n)≪(log X)^k and the assumed first moment; the same total error handles the finitely many overlapping-root shifts (from the same supremum and first moment). Endpoint shifts of length H cost o(1) since H is polylogarithmic. The mean correlation hypothesis handles the remaining replacement.

Here is why the singular-series average with irrational twist vanishes. For each fixed y its product over primes p≤y is bounded and periodic in h. Hence its irrational twisted average is zero. For p>y (larger than the fixed bad primes of the tuple), the local factor is 1+O_k(1/p²) unless a root of one translate meets a root of the other modulo p. Such a collision requires p|G(h), where
    G(h)=∏_{i,j}(a_i b_j − a_j b_i + a_i a_j h).
The factors at collision primes are 1+O_k(1/p). Ignoring the finite exceptional h with G(h)=0, the tail error is bounded by O_k(1/y) plus a constant multiple of
    ∑_{d|G(h), d>1, all prime factors >y} μ²(d)C_k^ω(d)/d,
with a bounded additional product factor. For d≤H, the number of collision roots modulo d is at most (k²)^ω(d), by CRT, so the average of this divisor sum is bounded by the convergent Euler tail ∑ (C_k k²)^ω(d)/d²=O_k(1/y) with the displayed restrictions. For d>H, use the elementary fixed-power divisor bound ∑_{d|m} μ²(d)C_k^ω(d)≪_{k,η}|m|^η with η<1/(2k²), since G(h) has size O(H^(k²)). That portion is O_k(H^(-1/2)). Thus the full S(h) differs from its periodic truncation in mean by O_k((log y)^(2k)/y)+o(1), using the elementary upper bound for the truncated product. Let H and then y grow. The triangular weights do not affect the error estimate; for a fixed periodic sequence their averages also vanish by summation by parts.

Weighted Weyl equidistribution now gives (|J|S+o(1))X for the f-weight in any fixed open phase interval J (or finite union of them). Remove true prime powers of exponent at least two from the von Mangoldt weight: only O_k(√X log X) possible n are affected for fixed affine forms, and f is polylogarithmically bounded. Positive main weight therefore supplies an unbounded set of actual prime tuples in each such interval.

## 2. Make the marked primes genuinely consecutive

Take a strictly increasing list of offsets 0=s₀<s₁<⋯<s_m giving the desired positive half-gap word. Let D be the product of odd primes at most m+6. The designated positions at seed u are
    2u+1+2D s_j,   0≤j≤m.
Also require 2u±1,4u±1,8u±1 prime, counting their shared first position just once. For each odd **position** omitted between the designated positions, i.e. each even offset v strictly between 0 and 2D s_m not on the list, choose a distinct prime q_v larger than 4(1+2D s_m)+m+10 and set u≡−(1+v)/2 mod q_v. Thus the omitted integer 2u+1+v is composite for large u. These primes divide no designated value and no sandwich flank in the chosen residue: reducing any such form gives a nonzero integer of magnitude <q_v. Omitted even integers are already composite. Set u≡0 at the small primes used in D, so the endpoints and flanks are ±1 there. CRT gives a single progression u=r+M n. Its required affine forms are admissible: forced classes clear all primes dividing M, and any other odd prime exceeds the number of required forms. The prime 2 is automatically clear. The odd dilation D preserves every absolute-difference comparison sign and its parity structure.

Apply section 1 with θ=αM for the golden companion rotation x(u)={α(u+1)}. Each fixed carry chamber is an interval test on this irrational phase (possibly split by the circle endpoint). Every occurrence with all forms prime now consists of genuinely consecutive **marked** primes, rather than merely consecutive sieve survivors. The proof extends the CRT blocking construction by specifying exactly enough relative prime correlation to populate a chamber with true primes.

## 3. What remains for Gilbreath

For comparison, the unconditional [Banks–Freiberg–Turnage-Butterbaugh theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) already gives arbitrarily long consecutive-prime strings in any fixed reduced residue class modulo 2W. Their half-gaps, and hence every cell of their internal difference arrays, are divisible by W. So even actual adjacency does not imply uniform residue mixing in each individual finite block. This says nothing about the size of a normalized block relative to its position or depth.

The [deterministic inverse theorem in the Cramér comparison](https://arxiv.org/html/2607.08712v1#S1.SS4) asks to rule out *scale-dependent* zero and shallow two-valued blocks under a bound on input heights. The conditional construction above gives arbitrary fixed-scale shapes, with a chosen dilation and starting positions that may be very large. It does not produce a shape of the required length compared to its position and height, and it does not attach it to the initial 2. Thus it is consistent with Gilbreath. The missing arithmetic is a scale-sensitive constraint coupling consecutive gaps and absolute heights, not another fixed carry mark or a separate prime-density estimate.
