# Universal Collatz read primes impose a logarithmic height surcharge

[Euler's fixed-page height bound](./collatz-fixed-page-universal-read-radius-lower-bound.md) counts distinct square roots for a single fixed stencil with D desired labelled tournaments. The actual **least-prime** selector forces more separation than this geometric count. In its original construction, with one root class mod B=3·2^b, the necessary radius is
     
    R ≫ B² D² log D.

For mere equality of the three Collatz coordinates modulo 2^L, the necessary radius is
     
    R ≫ 2^L D² log D.

These estimates hold uniformly as D grows, with absolute constants. The same logarithmic surcharge applies without the dyadic pin (B=1). A band of square layers K on the page requires width ≫ B sqrt(R) D sqrt(log D) in the one-class case. This is a restriction on the original least-prime selector, not arbitrary tournament encodings or existence of a Collatz orbit.

## Where the half-dimensional sieve enters

Keep the exact selected triple
     
    w=(8k²−9)/21, x=(4k²−1)/7, y=(3k²+1)/7.

The read prime is the least prime 3 mod 4 dividing y. Distinct tournament outputs require distinct read primes as well as distinct k. For a prime p≡7 mod 12 other than 7 there are exactly two classes of k modulo p where p divides y, because −3 is a square mod p; those are exactly the roots of 3k²+1≡0. Omit the special p=7. If the read prime exceeds z, both offending classes must be avoided for every such p≤z. At most z of the D distinct chosen tags can have read prime ≤z, so at least D−z chosen roots satisfy all these avoidance constraints.

In a root class k=k₀+Bj with B coprime to the selected primes, these are two distinct classes of j modulo p. For a contiguous interval of N possibilities for j, the number surviving the sieve through z satisfies
     
    S(N,z) ≪ N/(sqrt(log z)) + z⁶,

uniformly in the location of the j interval and the root class. This only needs the simple upper-bound sieve proved below, not a distribution conjecture for the polynomial or its factors. Choose z=D^(1/10). The error z⁶=o(D), so a programming interval in each root class, or in a union of a bounded number of such classes, must have ≫D sqrt(log D) integer steps. The geometric allowed k-range has length O(sqrt(R)). This gives the first bound. If just the actual coordinate residues mod 2^L are fixed, Euler's square-root argument puts k in at most four classes of period at least 2^ceil(L/2). Apply the same uniform sieve to each of the classes, with B a power of two, to obtain the second bound. A band in K=k² with k≥sqrt(R) consumes at least 2sqrt(R) times its span in k, giving the stated layer surcharge.

## A direct sieve certificate

Use squarefree d≤z supported on the primes just specified. For their simultaneous offending classes, set ρ(d)=2^ω(d), g(d)=ρ(d)/d, and h(d)=∏_(p|d)(1/g(p)−1). Here h is a sieve weight, not a Collatz exponent. Each residue-bank intersection has size Ng(d)+O(ρ(d)) by CRT. For a survivor, the divisor weight sum with λ₁=1 is 1, so its count is bounded by the total square of that sum. The main quadratic form diagonalizes since
     
    g(lcm(d,e)) = g(d)g(e) Σ_(r|gcd(d,e)) h(r).

Write Y_r=Σ_(r|d) λ_d g(d). Set Y_r=μ(r)/(h(r)G(z)), where G(z)=Σ_(r≤z)1/h(r) over the same squarefree support. Möbius inversion gives λ₁=1 and a main cost N/G(z). The inversion also yields |λ_d|≤1/(h(d)g(d))≤d: the remaining coprime inner sum is at most G(z). Thus the total error from all ordered pairs d,e≤z is O(z⁶), using ρ(lcm(d,e))≤de.

Finally G(z)≫sqrt(log z). On primes p≤z^c in this progression, weight all squarefree products by 1/h(d). The full product of these weights is ∏(1−2/p)^(-1) ≫sqrt(log z) by [Williams's Mertens theorem for arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), with exponent 2/φ(12)=1/2. In the normalized product law each p is selected with probability 2/p, so E log d=O(c log z) by the elementary prime-weight bound Σ_(p≤x)log p/p=O(log x). For a fixed sufficiently small c, Markov leaves at least half the mass on d≤z. This proves the uniform sieve bound and the radius surcharge.

The [overlap-corrected one-mark density](./chord-collatz-single-mark-density-gcd-component-formula.md) counts a different union of congruence classes; the [Gilbreath first joint veto](./gilbreath-depth118-singleton-bank-first-joint-veto.md) exhibits the distinction between individual local slots and a jointly realized one; and the [time–height barrier for paired Collatz joins](./chord-collatz-low-landing-height-time-barrier.md) constrains a different physical resource. The new loss comes specifically from needing many *different least-prime labels*, not just many different square roots.
