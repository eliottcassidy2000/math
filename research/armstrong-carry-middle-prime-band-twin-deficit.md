# The middle-radix carry criterion for the Hardy–Littlewood triangle deficit

The proof-relevant part of the Armstrong construction is the *marked carry*, not how many fixed points each radix has. The [older fixed-radix test](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-littlewood-narcissistic-carries-twin-depth-tests.md) measures geometric tails in a few named radices. Here we change basis: take every prime radix in one moving middle band, keep just its first carry, and sum with logarithmic weights. Both discarded ends and all repeat carries have a uniform unconditional bound.

## Exact reduction and target

Write A(X) for the number of twin starts p≤X and s₂=2C₂ for the twin singular-series constant. For 2≤Y≤X^(1/4) define

    M(X,Y)= Σ_(Y<ℓ≤X/Y, ℓ prime) (log ℓ) #{p≤X : p,p+2 prime, ℓ|p+1}.

Then, uniformly in Y,

    A(X) log X = M(X,Y) + O(X(1+log Y)/log² X).

In prime radix ℓ, adding 2 to a sufficiently large twin start carries precisely when its last digit is ℓ−1; the other possible digit, ℓ−2, would make the upper endpoint divisible by ℓ. The finitely exceptional small cases at ℓ=p+2 do not matter here: the divisor identity uses the center p+1 exactly, and the assertion about the digit is intended only when p+2>ℓ. In this sum ℓ divides p+1, so the mark is always a real carry. For Y→∞ with log Y=o(log X), the displayed formula proves that the subquadratic twin triangle deficit is equivalent to the single bulk estimate

    M(X,Y) ~ s₂ X/log X.

For example one may take Y=exp(sqrt(log X)) at large X, with relative reduction error O(1/sqrt(log X)) at the main-term scale. No GRH is needed for this equivalence, and the bulk estimate is not proved here.

A sharper, sufficient open estimate is to get o(X/log X) on the **one signed pooled error**

    Σ_(Y<ℓ≤X/Y, ℓ prime) log ℓ ·
        [ # {a : aℓ≤X+1, aℓ−1 and aℓ+1 prime} − s₂ X/((ℓ−2)log² X) ].

For ℓ≥5, the local model of the first-carry class at ℓ is one out of ℓ−2 admissible classes. The subtracted sum is asymptotic to s₂ X/log X by the weighted prime harmonic sum (both omitted ends cost O(log Y)). This tests three simultaneous primes on a multiplicative band, not uniform pointwise twin distribution in every residue class. The exact carry geometry changes the coordinates from p to aℓ=p+1, interchanging a divisor register and its complementary register.

## Proof of the error budget

Let T_q(X)=#{p≤X : p,p+2 prime, q|p+1}. Unique factorization gives the exact identity

    Σ_(p≤X, twin) log(p+1) = Σ_(ℓ^j≤X+1) (log ℓ) T_(ℓ^j)(X).

The standard two-form Selberg upper sieve for qt±1 gives T_q(X) ≪ X/(q log² X) for prime powers q≤sqrt(X). This is uniform: at primes not dividing q the root count is the usual two (one at 2); at the one prime dividing q it is zero, changing the singular product by a bounded factor. The same bound at q=1 gives A(t) ≪ t/log²t. By partial summation, changing each log(p+1) to log X costs O(X/log² X). The first-power terms ℓ≤Y cost O(X(1+log Y)/log² X), by Σ_(ℓ≤Y) log ℓ/ℓ = log Y+O(1).

For repeat powers ℓ^j≤sqrt(X), j≥2, the bound just proved and convergence of Σ_ℓ log ℓ/[ℓ(ℓ−1)] give O(X/log² X). For higher repeat powers, use T_q≤(X+1)/q. On q~U there are O(sqrt(U) log U) proper prime powers, even if their bases are not tested for primality; summing dyadically from sqrt(X) costs O(X^(3/4) log² X).

For first powers ℓ>X/Y write p+1=aℓ, so a≤2Y. Sieve the three forms t,at−1,at+1 over 1≤t≤(X+1)/a. At primes r≥5 not dividing a these forms have three distinct forbidden roots. At r|a they have one. If 6∤a, there is a local obstruction at 2 or 3 and only O(1) possible exceptional t per a. Otherwise the singular factor is uniformly bounded by a constant times
     
    g(a)=∏_(r|a,r≥5) (1+2/(r−3)).

The three-form upper sieve therefore bounds the number at level a by O(g(a)X/(a log³ X)), with bounded small-prime exceptions separately allowed; log((X+1)/a) is comparable to log X throughout. These sieve bounds use the interval remainder O(1) per forbidden residue and a fixed small power of interval length as sieve cutoff; the local root count is uniformly ≤3. Only finitely many t per form may give a prime no larger than that sieve cutoff, at most the cutoff itself, negligible uniformly (also after summing over a≤2Y). For the standard Selberg sieve setting for linear forms and discriminants, see [Ford, Green, Konyagin, Maynard and Tao](https://www.ford126.web.illinois.edu/wwwpapers/primegaps2.pdf).

Expanding the product over squarefree d|a gives Σ_(a≤Z)g(a)/a ≪ log(2Z), because Σ_d μ²(d)/d ∏_(r|d)2/(r−3) converges (restrict r≥5). Multiply the three-form bound by log(X+1) and sum a≤2Y. This prices the large first-power end by O(X(1+log Y)/log² X). The exceptional O(Y log X) terms fit that error. Combining the four bounds proves the reduction.

The archive's [parallel-pair method](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md) pools horizontal lags, whereas [fixed-cut four-Möbius dispersion](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-twin-chowla-fixed-cut-four-mobius-dispersion.md) pools signed complementary divisor cells. This new read pools positive hits by radial factor and proves that the end registers can be forgotten quantitatively. It is also analogous to the [Ferrers exponent box and guarded radix code](https://github.com/eliottcassidy2000/numerology/blob/main/atlases/narcissistic-base-counts-carry-and-twin-deficit.md): the first-power register collapses a whole stack of digits to its occupied column, but only after separately bounding repeated occupancy.

## Term-by-term numerical cross-index

The supplied row is indexed by radix 2 through 16; its entries are counts, not decimal Armstrong values. The [audited census](https://github.com/eliottcassidy2000/math/blob/main/research/narcissistic-count-census-and-marked-twin-offset.md) uses 202 positive entries at radix 15, not 203 (adding zero would also increase every other count). Across the corrected row the sum is 1,351. The divisor columns below give each count a Ferrers-style factor address; the unordered rectangle count includes 1×N. Neither this address nor repeated counts in unrelated constructions are evidence about prime frequencies.

| Radix | Positive count N | Multidigit count | Divisors of N | Proper-divisor sum | Unordered factor rectangles | N written in this radix (a,b,… are digits 10,11,…) |
|---|---|---|---|---|---|---|
| 2 | 1 | 0 | 1 | 0 | 1 | `1` |
| 3 | 5 | 3 | 1, 5 | 1 | 1 | `12` |
| 4 | 11 | 8 | 1, 11 | 1 | 1 | `23` |
| 5 | 17 | 13 | 1, 17 | 1 | 1 | `32` |
| 6 | 30 | 25 | 1, 2, 3, 5, 6, 10, 15, 30 | 42 | 4 | `50` |
| 7 | 59 | 53 | 1, 59 | 1 | 1 | `113` |
| 8 | 62 | 55 | 1, 2, 31, 62 | 34 | 2 | `76` |
| 9 | 58 | 50 | 1, 2, 29, 58 | 32 | 2 | `64` |
| 10 | 88 | 79 | 1, 2, 4, 8, 11, 22, 44, 88 | 92 | 4 | `88` |
| 11 | 134 | 124 | 1, 2, 67, 134 | 70 | 2 | `112` |
| 12 | 87 | 76 | 1, 3, 29, 87 | 33 | 2 | `73` |
| 13 | 201 | 189 | 1, 3, 67, 201 | 71 | 2 | `126` |
| 14 | 103 | 90 | 1, 103 | 1 | 1 | `75` |
| 15 | 202 | 188 | 1, 2, 101, 202 | 104 | 2 | `d7` |
| 16 | 293 | 278 | 1, 293 | 1 | 1 | `125` |

The supplied alternative 203=7·29 has divisors 1,7,29,203, proper-divisor sum 37, two rectangles, and base-15 word d8. Corrected 202=2·101 has a different divisor profile and aliquot successor 104. Applying the digit-power equation to each count *in its own indexed radix* keeps only 1 and 5, with 5=12₃=1²+2². This is a different check from either being a square norm or being Armstrong in a different radix.

The equal-scale pairs 58→87 and 134→201 share a pattern with an exact factor-register explanation: (2r,3r) for primes r=29,67, with proper-divisor sums r+3 and r+4, hence adjacent aliquot outputs. The count 30 has four rectangles and goes to 42 by aliquot. The roles of 11,59,103 as Paley orders and 88 as the order-seven self-converse census are numerical cross-indexes only; the underlying [radix and tournament calculation](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) separates the objects.

Finite sanity check: at X=10,000,000 and Y=100 the Eratosthenes sieve gives 58,980 twin starts. Factoring each center, the logs paid by small, middle, large first powers, and repeat powers are respectively 291919.814973, 390403.046606, 108119.956891, 91111.419683. Their total is 881554.238153, the direct log-center sum. These values are rounded only after exact primality and factor checks; the finite test is not an asymptotic estimate.
