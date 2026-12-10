# A logarithmic endpoint for the Pollock center-bank sieve

December 10, 2026. Refines the [short-interval common-center argument](pollock_center_bank_short_interval_positive_density_cauchy_20261210.md). No pointwise conjecture is claimed.

For sufficiently large X and 200 X^(2/3)≤L≤X, the number of integers in [X,X+L] which are sums of five nonnegative tetrahedral numbers is at least

    c L min(1, L / [X^(2/3) (log X)^(3/2)]),

where c>0 is absolute. Both symmetric pairs can have the same prime center. In particular the positive-proportion result holds for L≥X^(2/3)(log X)^(3/2), rather than requiring any fixed positive power loss.

Keep the construction from the previous proof: Y=floor(L^(1/3)/100), J=floor(L/(100X^(2/3))), prime centers a∈[Y,2Y], and one singleton c per attained residue in an interval of length J starting at the first T(c)≥X. Here J≥2 and J≤Y; the singleton overshoot is O(X^(2/3)), with constant less than five for large X, and the selected sums remain in [X,X+L]. The one-center sets each have size ≍JY²/√log X. Use the entire prime bank, of size K≍Y/log X.

The determinant Δ for a pair of chosen singleton indices has |Δ|=O(L), and Δ=0 still gives O(JY) candidate integer hits per pair of centers. For Δ≠0 the valuation-one sieve has bound

    O(Y W(Δ)/log X + Y^(3/10)),
    W(Δ)=∏_(r|Δ, r≡3 mod 4, r≥7) [1−2(r−1)/r²]^(-1).

Here we retain the actual local factor, not the looser product over all primes. By Mertens in the progression 3 mod 4, its product over r≤z is O(log(2z)). Cutting the primes dividing Δ at log L and bounding the reciprocal sum of larger prime divisors directly thus gives W(Δ)≪log log X, uniformly.

## The averaged weight remains bounded on logarithmic windows

Suppose J≥log X and let Z=(log J)/4. Split W=W_small W_large at Z. The expansion of W_small has weights at most 4^ω(m)/m; the product of all primes up to Z is at most J for large J. The cubic root bound on the singleton window then gives ∑_(c,d:Δ≠0) W_small≪J², exactly as in the earlier short-interval argument.

The difference is controlled before expanding:

    0≤W−W_small ≤ W·log W_large
      ≪ (log log X) ∑_(r|Δ, r>Z) 1/r.

The sums over r in this difference may be confined to primes dividing a nonzero Δ with |Δ|≪L. For each fixed c and sifting prime r≥7, the condition r|Δ leaves at most three residue classes for d. Its relative frequency in the length-J window is O(1/r+1/J), even when r>J. Therefore the mean difference is

    ≪ (log log X) [1/Z + (log log X)/J] = O(1).

Here Z≫log log X when J≥log X. This proves the uniform average W=O(1) in the required logarithmic range. Consequently the overlap of two distinct center sets is O(J²Y/log X + JY); the sieve remainder is absorbed by the first term.

## Second moment also handles the shortest windows

Write μ=J/(log X)^(3/2). The first moment over the whole prime bank is ≍Y³μ. For J≥log X, the overlap bound gives second moment O(Y³(μ+μ²)): the extra determinant-zero contribution K²JY is smaller than the diagonal. For 2≤J<log X, use the pointwise bound W≪log log X instead. The extra off-diagonal term is now O(Y³ μ² log log X), still O(Y³μ) since μ≤1/√log X. In both ranges Cauchy–Schwarz yields at least cY³ min(1,μ) distinct represented integers. Since Y³≍L and J≍L/X^(2/3), this proves the stated bound.

The estimate still loses a factor (log X)^(3/2) around the cubic step length itself. It does not eliminate exceptional integers.
