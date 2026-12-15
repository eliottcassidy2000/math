# Exact j-height with growing prime lists and an input real interval

We extend the [fixed-bank j-height algorithm](https://github.com/eliottcassidy2000/math/blob/e7e273d7e9b0b6eb08223fbbf5b5541d7860aece/research/marked-eight-torsion-exact-j-height-minimization.md), using the same torsion curve and four forms. Given k distinct marked odd primes (including good pins), arbitrary supplied contact depths, and any positive rational interval [α,β] of positive length lying in the valid parameter domain, minimize the actual logarithmic j-height in deterministic time 2^{O(k)} poly(L). Here L is the binary input length **with the prime powers supplied as integers** (or equivalently includes the sum of depth times log prime), plus the height of the rational endpoints. No loop length is polynomial in the value of the largest prime, the product of primes, or the reciprocal interval width. This concerns exact finite optimization; it makes no uniform growing-prime asymptotic height claim.

## 1. Encode good reduction in the lattice, exactness as forbidden lines

In one rank-two lattice Λ put l_p(a,b)≡0 mod p^{m_p} at bad pins and a−t_l b≡0 mod l at affine good pins. Its index is the product of these moduli. Use the basis-coordinate pair (i,j). At each bad p, require both l_p(a,b)/p^{m_p} and a complementary unimodular form to be nonzero mod p. Each is a nonzero linear form in (i,j) mod p, by the local index computation. At each good l, b must be nonzero: this is again a nonzero linear form modulo l on Λ/lΛ. In particular we will not enumerate all good residue values or multiply them into an ambient spacing. The restrictions exclude at most two lines per marked prime.

## 2. Normalize the real interval without a height penalty

The rational invertible change of coordinates
```
X = (β+1)(a−αb)/(β−α),
Y = (α+1)(βb−a)/(β−α)
```
identifies the positive sector α≤a/b≤β with the nonnegative quadrant, excluding the origin. On this sector X+Y=a+b, exactly, so the Euclidean norm in the transformed plane is comparable to H(a,b) with absolute constants; no deterioration when β−α is tiny. Gauss-reduce the transformed rational lattice with the ordinary Euclidean metric (clear a common denominator for the reduction). Keep the preimages u,v of the reducing basis, and let λ₂ be the longer scale in the transformed lattice. Both transformed basis vectors have length O(λ₂) and the component of the second perpendicular to the first is Ω(λ₂). These constants are absolute.

## 3. Two consecutive one-dimensional sieves

For one interval of T consecutive integers with ν_p≤2 forbidden classes at each of k odd primes, exact CRT inclusion-exclusion gives

    count = T∏(1−ν_p/p) + error,  |error| ≤ ∏(1+ν_p) ≤3^k.

The density is ≥3^(−k), so a block of B=2·9^k consecutive integers always contains an allowed integer. This crude elementary bound is independent of the prime sizes.

Among the forms in (i,j), first enforce the forms with zero i coefficient by choosing j. Each excludes at most one residue of j at its prime. For an allowed j the other forms each exclude at most one residue of i, and the same bound chooses i. Thus in *every* coefficient box consisting of B consecutive choices per coordinate there is an admissible locally primitive vector. Center such a box at the coefficients of a point well inside the positive quadrant, for example at X=Y=C Bλ₂ with an absolute C large enough. The entire box stays in the quadrant and has height O(Bλ₂); this follows by bounding the possible shift by B times the sum of the two reduced basis lengths. Reduce any content away from the marked primes. This proves an effective upper bound on a witness and leaves at most O(B) transverse indices j to search for an actual j-height minimizer, because the fixed homogeneous j-map compares exp(h(j-invariant)) with H(a,b)^48 by absolute effective constants.

## 4. Exact minimum without enumerating a giant modulus

The transverse value j=0 gives only the primitive slope of u. For every remaining j in the box, primitivity outside the marked set is enforced by excluding i=0 modulo each unmarked prime dividing j: the basis is invertible modulo such a prime. Factor |j| by trial division in time 2^{O(k)}. At marked primes the earlier exclusions give primitivity.

Use the previous algorithm's fixed homogeneous forms N,D and cancellation constant C₀. On each of the fixed number of classes i mod C₀ the cancellable content of (N,D) is constant on primitive pairs. Transfer all variable forbidden classes to the quotient coordinate of that progression (an exclusion at a prime dividing C₀ becomes a fixed pass or fail). Partition the real interval in i by the roots of N,D,N±D and their relevant derivatives just as in the fixed-bank argument. Each height piece is monotone. Instead of searching its admissible progression point by point, count allowed integers in any subinterval by CRT inclusion-exclusion. Binary search for the first or last one and compare exact height numerators across the pieces. A zero-count piece is skipped. Distinct roots, isolated integer roots, and closed endpoints are handled by exact fixed-degree root isolation. For each such count there are at most 3^k·2^{ω(|j|)} terms; even the crude bound 2^{ω(|j|)}≤|j| and the O(B) transverse count give 2^{O(k)} overall. Moduli, floor counts, and fixed-degree polynomials have bit sizes polynomial in L+k. The output is a primitive rational parameter and its exact rational j-invariant.

The elemental change is to retain just the forbidden lines and a bounded set of transverse indices, rather than enumerate a prime-dependent residue bank. The 2^{O(k)} is a bound for this rank-two problem only. The underlying sieve count was spot-checked against interval enumeration in 320 small instances; the proof does not rest on that check.

Archive draws: [square-sum positive cone with Jacobsthal bounds](https://github.com/eliottcassidy2000/math/commit/1a95b8936f3eb229005c6baf781f1c1d06e12ed1) already separates obtaining a positive representative from finding a primitive one; [the Pascal tournament deletion comparison](https://github.com/eliottcassidy2000/math/commit/5e973fb09b909775511ee79a6127cf862da7afd2) distinguishes a signal map from an operation on its carrier; [the old Legendre three-set correction](https://github.com/eliottcassidy2000/math/commit/e364336364cfc90a3ab27608d6811bd32dcc4693) is another case where counting the intersections correctly matters more than listing the entire period.
