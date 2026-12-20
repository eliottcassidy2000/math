# Erdős 935: exact all-width exponent from center-weighted fixed-step tests

The [unweighted fixed-width residue packing](https://github.com/eliottcassidy2000/math/blob/76f004621187f5e58ad5be4cf7d7207139f30a47/research/heraclitus-erdos935-exact-fixed-width-triple-test-residues.md) can be strengthened by retaining the center coefficient from the announced OpenAI height theorem. The exact optimal exponent in this weighted test bank is independent of starting residue once the width is five. This is a deduction under that manuscript's input, not verification of its height proof or resolution of #935.

Write P(m) for the product of primes dividing m exactly once, χ=5/3−sqrt(5/2), λ=2−sqrt(5/2)=χ+1/3, and W=∏(n+i), 0≤i<k. Then P(W) ≫_k n^E where the sharp exponents *for the weighted test system* are

    k=1,2: 0
    k=3:   χ
    k=4:   2χ/(1+λ)
    k≥5:   kχ/(2+λ).

Thus the exponent per site is about 0.03536 at every width ≥5, versus the unweighted limiting χ/3 ≈0.02851. This is a fixed-width estimate with a k-dependent constant, not a uniform growing-width estimate.

## Transfer without a divisibility mark

For any fixed d and any triple n+i,n+i+d,n+i+2d, divide by g=gcd(n+i+d,d). Apply the [primitive progression inequality and explicit normalization at b*](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex) to N=(n+i+d)/g, D=d/g. The coefficients after multiplying by 2/R are χ on log N and λ on log P(N); the coefficient on log P(N²−D²) is 1. Discard the nonnegative higher-power term; (5/3)log D and the tabulated constants are O_k(1). Replacing the neighbor product by separate singleton-prime logs can only increase the right side, and division by g changes any log P by O_k(1), supported on primes dividing d. Hence each fixed-step progression gives

    log P(n+i) + λ log P(n+i+d) + log P(n+i+2d) ≥ χ log n − O_k(1).

In particular no penalty to the exponent is required for nondivisible centers. Also, log P(W) differs from the sum of the individual logs by O_k(1): a prime occurring at multiple sites is <k.

## A weighted partition of every interval of width at least five

A row means (i,i+d,i+2d) with coefficient vector (1,λ,1). The table specifies (first start, reflected start, step; row weight), applied once if the two starts coincide. Put t=1/(2+λ), u=(1−λ)t, A=(1−2λ)/(2−λ−λ²), B=2/(4−λ²). Every row weight is nonnegative since 0<λ<1/2.

    5: (0,2,1;A), (1,1,1;1−λA), (0,0,2;1−A)
    6: (0,3,1;t), (1,2,1;u), (0,1,2;1−t)
    7: (0,4,1;2t), (1,3,1;t), (1,1,2;u), (0,0,3;1−2t)
    8: (0,5,1;B), (1,4,1;(1−λ)B), (2,3,1;1−B−λ(1−λ)B), (0,1,3;1−B)
    9: (0,6,1;(1+u)/2), (1,5,1;u), (2,4,1;u/2), (0,4,2;(1−u)/2), (1,3,2;1/2)

At each site the weighted incident sum is exactly 1, by substitution. Every k≥5 is a disjoint concatenation of width five and a final width 5–9. Each row has total coefficient 2+λ, so the total row weight is k/(2+λ). This proves the lower bound on total log P. The constant assignment χ/(2+λ) is feasible for every weighted triple, proving sharpness in that inequality system. At width four, weight both rows by 1/(1+λ); the two central scores χ/(1+λ) and zero at the endpoints attain equality. At width three the single row is optimized by assigning χ to an endpoint.

Keeping the higher-power term, combining different height inputs, or using restrictions on which score assignments arise from actual integers may give stronger bounds. The argument here optimizes the precise center-weighted singleton-prime bank, not those larger systems.
