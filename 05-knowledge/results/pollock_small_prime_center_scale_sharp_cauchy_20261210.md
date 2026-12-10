# The sharp prime-center scale for positive Pollock density is X^(2/9)√log X

December 10, 2026. This uses a longer singleton bank and a shorter center scale than [the previous common-center proof](pollock_prime_center_bank_positive_density_cauchy_20261210.md). It counts actual five-term sums in [X,2X]. The two symmetric pairs have a common **prime** center; the singleton is free.

**Theorem.** The prime centers in [Y,2Y] with Y=floor(X^(2/9)√log X) give a fixed positive proportion of the integers in [X,2X]. Conversely, a prime center cap H=o(X^(2/9)√log X) covers o(X) integers there, even if all eligible primes and all singleton indices are used. Thus the scale is sharp up to constant factors for positive density with prime common centers. No such sharp logarithm is claimed when composite centers are also allowed.

## Keep the long singleton bank

Let R=X^(1/3) and T(x)=(x³−x)/6. Use c in the integer interval I=[2R,2.1R] and consider

    N=4T(a)+T(c)+a s,        s=u²+v²≤(a−1)²,       a∈[Y,2Y] prime.

For large X, these integers are all in [X,2X]. Indeed T(c) lies between about 4X/3 and 1.544X, and the pair contribution is O(Y³)=o(X). The shift T(d)−T(c) for c,d∈I has magnitude ≫R²|d−c|. Thus two singleton strings, even from different centers in the bank, can intersect only if |d−c|≤W for some W=ceil(C Y³/R²) with a fixed C. Here W≍(log X)^(3/2).

At the same center a, intersection also requires T(c+h)≡T(c) mod a, where 1≤h≤W<a for distinct indices. After dividing by h and clearing six, this is a nonzero quadratic in c, since a>3. It has at most two roots mod a. Summing over h shows that O(W(R/a+1))=o(R) pairs of distinct singleton strings can intersect. Remove every implicated index and keep the rest. The remaining strings are disjoint even though their singleton indices span a long interval, far longer than a complete residue period mod a. Thus the set E_a at each center satisfies

    |E_a| ≍ R Y²/√log X,

by the [sum-of-two-squares counting bound](pollock_equal_pair_center_integer_capacity_cauchy_20261210.md).

## Overlap of two short strings at different centers

For a≠b, write U=4T(a)+T(c), V=4T(b)+T(d) and Δ=V−U. An overlap has N=N₀+ab t by CRT, but now t ranges over an interval of length O(Y), not O(X/Y²): the individual string lies inside [U,U+a(a−1)²]. If Δ≠0, the [same valuation-one sieve](pollock_prime_center_bank_positive_density_cauchy_20261210.md) bounds hits in that interval by

    O(Y W_Δ/log X + Y^(3/10)),
    W_Δ= ∏_(r|Δ, r≡3 mod 4, r≥7) [1−2(r−1)/r²]^(-1).

Only |d−c|≤W can contribute. In that range |Δ|=O(Y³); the [logarithmic endpoint weight argument](pollock_center_bank_cubic_step_endpoint_cauchy_20261210.md) applies with a long c interval of length O(R) and a separate d interval of length at most 2W+1 for each fixed c. More explicitly, cut the small-prime expansion at (log W)/4 so that its divisor products are ≤W. For each fixed c, the cubic congruence in d gives at most 3^ω(m) roots mod a squarefree m, hence O(W·3^ω(m)/m) d for those m. The large-factor tail is bounded on average exactly as in the endpoint note: W_Δ≪log log X; the mean tail reciprocal sum is O(1/log W+(log log X)/W), and log W≍log log X. Therefore the summed weight is O(RW). The determinant-zero pairs contribute O(RY), since there is at most one d for each c. This is absorbed because W≫log X. We obtain

    |E_a ∩ E_b| ≪ RWY/log X ≍ Y⁴/(R log X).

## Second moment and necessity

The prime number theorem gives K≍Y/log X centers. The first moment is ≍K RY²/√log X ≍X. The second moment is

    O(K RY²/√log X + K²Y⁴/(R log X)) = O(X),

using Y³≍R²(log X)^(3/2). Thus the bank's union contains ≫X integers.

For the converse, any actual target ≤2X has c=O(R). For each prime a≤H and each c there are O(a²/√log(2a)) offsets. Dyadic summation over primes gives an upper bound O(R H³/(log(2H))^(3/2)) for the union. A positive proportion first forces H≫X^(2/9) even by dropping logarithms, so log H is comparable with log X in the range relevant to an optimum; retaining the logarithm then forces H≫X^(2/9)√log X.

The argument counts integers represented by a particular five-slot pattern. It does not give density one. The remaining width gap for unrestricted integer centers is logarithmic: counting alone forces H≫X^(2/9)(log X)^(1/6) when all centers are allowed, whereas the prime bank above suffices at the square-root logarithm.
