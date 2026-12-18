# Subpower short-window carry normalization with a tunable endpoint band

The [power-width carry theorem](https://github.com/eliottcassidy2000/math/blob/68a2024ef2171e51a649983278b122e81e9a8a73/research/hardy-littlewood-localized-middle-carries-power-width-rectangles.md) assumes H is a fixed positive power of X. The same all-depth *normalization* works in subpower windows, without estimating any prime main term. This is complementary to the [reciprocal-phase depth improvements](https://github.com/eliottcassidy2000/math/blob/929a28258f64e08b49ade3cb8a42f309e04185d6/research/hardy-littlewood-reciprocal-phase-carry-depth-thresholds.md), which reduce the number of retained depths at power widths.

Fix an admissible pattern of k distinct prime offsets and a marked center outside it. Write I=(X−H,X], L=log X, and B=log H, with H≤X/2 and B→∞. Take 2≤Y≤H^(1/8). Let C be the sum over prime tuples in I of the log-weighted full valuations of their marked centers at prime radices Y<ℓ≤X/Y. Then, with constants depending only on the fixed pattern and center,

    |C−L A(I)| ≪ H(1+log Y)/B^k
                  + Y(√H+1)L
                  + H L(1+log Y)/B^(k+1).

In particular if H=exp(L^γ) with k/(k+1)<γ<1, choosing Y=log X makes this error o(H/L^(k−1)), the expected size of the weighted count. For twins this gives every γ>2/3; for fixed prime triplets it gives every γ>3/4. This is not an asymptotic for primes in those windows and does not by itself establish the earlier nested-rectangle forecasts.

**Proof.** All radices and depths sum exactly to the log of the marked center. Its difference from L throughout the window is O((H+1)/X), while the interval upper sieve bounds A(I)≪H/B^k. For small radices ℓ≤Y and q=ℓ^j≤√H, the progression condition gives k forms in an interval of length at least comparable to √H, so its count is O(H/(q B^k)). Only the prime below q and the fixed offset collisions change the local root count; their contribution to the upper sieve constant is bounded. Summation with log ℓ gives the first term, since Σ_{ℓ≤Y,j≥1}(log ℓ)/ℓ^j≪1+log Y. For higher powers in these same radix columns use H/q+1≤√H+1. The total log weight per column is O(L), giving the second term.

In the upper omitted band ℓ>X/Y no repeat power fits for large X. Write the center as aℓ, where a≤2Y. The companion variable ℓ ranges over an interval of length H/a, whose log is comparable to B. The (k+1)-form upper sieve counts O((H/a)g(a)/B^(k+1)) solutions, with the usual nonnegative local correction g(a)=∏_{p|a,p≫k}(1+O_k(1/p)). The constants can depend on the fixed pattern; an obstructing prime only supplies bounded exceptional values. Summing g(a)/a costs O(1+log Y) by divisor expansion, and log ℓ≤O(L) gives the last term. This is the same sieve used in the [global tuple reduction](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md), with log interval size kept separate from log height.

For H=exp(L^γ), the second term is negligible at any logarithmic scale for Y=L. The first term is lower order if γ>(k−1)/k, and the last term if γ>k/(k+1), which is the stronger condition. Unlike the first-depth estimates, this proof retains all medium powers.
