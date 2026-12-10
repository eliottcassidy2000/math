# Composite Pollock centers beat the sharp prime scale

December 10, 2026. The [prime-center theorem](pollock_small_prime_center_scale_sharp_cauchy_20261210.md) needs centers of order X^(2/9)(log X)^(1/2). Allowing squarefree composite centers gives a positive proportion of actual five-term sums in [X,2X] already at

    X^(2/9) (log X)^(1/3) (log log X)^(1/3).

The mechanism is a split in the overlap count. For different singleton indices, a quadratic congruence usually cancels the cost of the common divisor of the centers. The same singleton index is exceptional and has to be paid for with an average gcd bound. Neither the unrestricted optimum nor density one follows.

## Bank and first moment

Put R=X^(1/3), L=log X, Z=exp(√L/log L), and choose Y comparable to (R² L log L)^(1/3). Take centers a=qp in [Y,2Y], with 2≤q≤Z squarefree and coprime to 6, and p prime. Then p≥Y/Z>Z, so the factorization is unique and all centers are squarefree. The prime number theorem, uniform here since Y/Z tends to infinity and log(Y/Z) is comparable to L, gives

    K = #centers ≍ (Y/L) log Z.

Here the harmonic sum of squarefree q coprime to 6 is of order log Z, by the usual square-divisor inclusion-exclusion. Write T(c)=(c³−c)/6 and take integer c in [2R,2.1R]. For each a use the strings of integers

    4T(a)+T(c)+a s,    s=u²+v²≤(a−1)².

These are actual sums of the five tetrahedral values at a±u,a±v,c. They lie in [X,2X] for large X. Two strings, at the same center or different centers, can meet only when their singleton indices differ by at most W=ceil(CY³/R²) for a sufficiently large fixed C. Thus W≍L log L.

At one center, a collision between indices c and c+h (0<|h|≤W) requires T(c+h)=T(c) mod p. After dividing by h (nonzero mod p), this is a quadratic with at most two roots. Deleting all implicated indices costs O(W(R/p+1))=o(R), uniformly. The surviving strings at that center form a disjoint union E_a. The [Landau sum-of-two-squares estimate](pollock_equal_pair_center_integer_capacity_cauchy_20261210.md) gives |E_a|≍RY²/√L. It follows that the first moment is of order X, since Y³ log Z ≍ R² L^(3/2).

## Pair sieve with a common divisor

For distinct a,b, set g=gcd(a,b), U=4T(a)+T(c), V=4T(b)+T(c+h), Δ=V−U. An intersection requires g|Δ. In that case the common progression has step ab/g and the available progression parameter interval has length O(Yg). The two linear forms giving the square-sum offsets have slopes b/g and a/g, and their determinant is, up to sign, Δ/g.

When Δ≠0, run the [valuation-one pair sieve](pollock_prime_center_bank_positive_density_cauchy_20261210.md) with z=Y^(1/10). At primes r≡3 mod 4, 7≤r≤z, coprime to abΔ, the two root classes are disjoint, excluding exactly 2(r−1) residues mod r². The omitted primes dividing ab have bounded total cost relative to the weight for primes dividing Δ: since a,b are squarefree, any prime dividing both divides Δ at a compatible pair, and all remaining slope primes may be charged as follows. The large prime factors p are bigger than z. A small prime dividing one center but not the other can be skipped for an extra factor (1−2(r−1)/r²)^(-1). Denote the product of these extra factors over r|ab by F(a)F(b), where

    F(a) = ∏_(r|a, r≥7, r≡3 mod 4) (1−2(r−1)/r²)^(-1).

Thus the sieve bound is O(Yg F(a)F(b) D(Δ)/L), where D(n) is the same product over r|n. The O(z³) remainder is absorbed uniformly. For Δ=0 use O(Yg). Uniformly for 0<|n|=O(Y³), D(n)≪log L: use Mertens in the progression 3 mod 4 for r≤L, and the size of n to bound the reciprocal sum over r>L. We keep F rather than charging its supremum.

## Different singleton indices

For h≠0 and r≥5, Δ is quadratic in c modulo r, with leading coefficient h/2. There are at most

    A(g,h) = gcd(g,h) · 2^ω(g)

compatible classes modulo the squarefree g. Fix one of these classes. Primes dividing g can be omitted from D(Δ) at a cost D(g), already of the same product type as F(a)F(b). Primes dividing h cost D(h). For the other primes, expand using the bound 1+4/r on each factor, keeping only primes ≤εL, with fixed small ε. Larger primes have bounded product by the size bound on Δ. Every divisor m in the expansion is coprime to g and at most X^(2ε) by the prime number theorem. Since R/g≥R/(2Y)≫X^(1/10), choose 2ε<1/10. The quadratic gives at most 2^ω(m) classes in the progression parameter, hence the singular weight summed over c in the fixed compatible class, excluding Δ=0, is

    ≪ (R/g) D(g) D(h) ∑_(m squarefree) 8^ω(m)/m²
    ≪ (R/g) D(g) D(h).

The factor D(h) averages well even on multiples: ∑_(h≤W, d|h) D(h)≪D(d)W/d, by the convergent mean-value Euler product. Expanding gcd(g,h)=∑_(d|g,d|h) φ(d), then using D(d)≤2^ω(d), gives ∑_(1≤h≤W) A(g,h)D(h)≪W·6^ω(g). Negative h costs the same. Consequently the nonzero determinants in this part contribute per pair

    ≪ (RWY/L) F(a)F(b)·12^ω(g),

using D(g)≤2^ω(g). For the zero determinants there are at most two c per nonzero h, since the polynomial is genuinely quadratic over Q. Their overall cost is O(K²WY²)=o(K²RWY/L), since YL=o(R).

The remaining center weight has bounded average. Indeed g=gcd(q,q') or p·gcd(q,q'); the extra common large prime costs at most 12 in the weight. Also F(a)≪F(q) since the prime factor p contributes a bounded factor. For squarefree d, the weighted number of centers whose cofactor is divisible by d is

    ∑_(a=qp, d|q) F(q) ≪ (Y/L) F(d) (log Z)/d ≪ K F(d)/d.

This follows by the prime counting upper bound, submultiplicativity of F, and ∑_(j≤Z)F(j)/j ≪ log Z (expand F with prime coefficients O(1/r)). Now expand 12^ω(gcd(q,q')) by squarefree divisors with weights 11^ω(d). The resulting Euler product with local contributions 11F(r)²/r² converges. The different-singleton contribution is therefore O(K²RWY/L).

## The same singleton index

For h=0, distinct centers have Δ=4(T(b)−T(a))≠0. It suffices, by the pointwise D bound, to prove

    ∑_(a,b) gcd(a,b) F(a)F(b) ≪ K² L.

For pairs with different large primes, use the weighted divisibility estimate above and the totient expansion of gcd(q,q'). This gives O(K² log Z), using ∑_(d≤Z) F(d)²/d ≪ log Z, again by the convergent mean-value product.

For pairs sharing their large prime, split the possible q,q' into O(log Z) dyadic ranges q,q'≍t; adjacent ranges may be grouped, since both centers are in [Y,2Y]. Then p≍Y/t and the sum of those primes is O(Y²/(t²L)). Also

    ∑_(q,q'≍t, q,q' squarefree) gcd(q,q') F(q)F(q') ≪ t² log(2t).

To see this, expand the gcd and use ∑_(q≍t, d|q) F(q) ≪ (t/d)F(d), following from ∑_(j≤v)F(j)≪v by the same divisor expansion. The resulting harmonic sum of F(d)² is O(log(2t)). The shared-prime contribution over all t is O(Y²(log Z)²/L)=O(K²L). This estimate may include diagonal terms even though the pair sieve did not.

The same-singleton overlap is at most O((RY log L/L)K²L)=O(K²RWY/L), as W≍L log L. This is why the exceptional diagonal forces a different center scale than the raw count of available offsets suggests.

## Conclusion

The off-diagonal second moment is O(K²RWY/L)=O(X), since W≍Y³/R² and Y³ log Z ≍R²L^(3/2). Adding the diagonal first moment and applying Cauchy–Schwarz gives ≫X distinct integers in [X,2X]. The construction lowers the provable center cap, not the known elementary lower bound X^(2/9)(log X)^(1/6) for the unrestricted-center problem. The proof still uses only five slots in the equal-pair-plus-singleton pattern.
