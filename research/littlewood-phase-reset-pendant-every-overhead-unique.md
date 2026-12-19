# Every positive positivity surcharge occurs with a sparse pendant correction

The [even-overhead pendant construction](https://github.com/eliottcassidy2000/math/blob/6e518def59b69e2930626cacda41c0d8992aa9cd/research/weil-bicyclic-pendant-any-even-positivity-overhead.md) extends to odd overheads as well. For every m≥2 there are connected bicyclic edge-product reset graphs with exact overhead m, with a unique optimal correction up to scale, while the cheapest orientation overhead tends to infinity. The correction has the form

    [p](1+z^a),     p a prime divisor of m,     a=m−p+1,
    [p]=1+z+…+z^(p−1).

For odd m the useful detail is to take the *far pendant label even*, rather than require every label prime. Shared modulus gcd is still one; the vertex labels are pairwise coprime.

## Construction

For even m choose p=2, a=m−1 and a large prime q. For odd m choose an odd prime divisor p of m, let a=m−p+1, and choose q=2q′ with q′ a large prime. In both cases L=pq is even, a is odd, and gcd(L,a)=1 (use p|m, hence a≡1 mod p). In a five-edge K₄-minus-edge core put L−a and L+a at its two degree-two vertices and two distinct primes much larger than 2L at the other two vertices. Attach a p–q pendant to one of the large vertices R. The two small core labels are odd and coprime, because a common divisor would divide 2a and L−a. They are coprime to p and q, and the large labels are new primes. Denote the core root polynomial by C and the full one by P=C[p]_(z^R)[q]_(z^p).

For the upper bound, multiply by [p](1+z^a) and use

    (1+z^a)[L]=[L+a]+z^a[L−a].

Both box lengths are named core vertex labels, so multiplication of C by either one is nonnegative by the [bicyclic core smoothing theorem](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md). The total multiplier degree is m.

## Exact lower bound, including p odd

Suppose deg H≤m and PH is nonnegative, with H(0)>0 after shifting off any initial zeros. Below degree L−a, the full root polynomial equals 1/[p] as a formal series. Divide H=[p]G+K, with deg K<p−1. The tail of K/[p]=(1−z)K/(1−z^p) is a repeating nonzero block of length p with zero sum if K≠0; it must have a negative coefficient. Taking L sufficiently large compared with fixed m gives a whole such block below L−a beyond the polynomial G, impossible. Hence K=0, deg G≤a, and G is coefficientwise nonnegative from the same low-degree comparison.

Through degree L+a−1 the full product PH agrees with (1−z^L)(1+z^(L−a))G. This is because the degree-two small label L−a contributes a single denominator factor, while the other labels and all edge numerator factors start later. At degree L the coefficient is G_a−G_0, forcing G_a≥G_0>0. For L+j, 1≤j<a, it is −G_j, forcing all interior G_j to vanish. Apply the degree-L test to the reversed multiplier (the root polynomial is reciprocal) to obtain G_0≥G_a. Thus only the stated multiplier works at minimum degree.

The cheapest orientation must spend at least one extra factor on a core vertex and can spend it at the smallest one, so its overhead is L−a−1. For an odd example m=3, take p=3, a=1, L=42, core labels 41,43,89,97 and pendant 89–3–14. Its unique degree-three correction is [3](1+z), while the orientation correction has degree 40. For m=1 the [small pendant correction](https://github.com/eliottcassidy2000/math/blob/60c0a30953657040f2f624b40297b188d6816c17/research/littlewood-phase-reset-pendant-path-beats-orientation.md) already gives the same unbounded contrast. These are exact phase-reset claims, not results on prime gaps or on arbitrary automorphism towers.
