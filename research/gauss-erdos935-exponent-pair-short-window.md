# Exponent-pair short-window refinement for Erdős 935(iii)

Keep the setup of [the curvature count](./erdos935-localizing-large-fraction-exceptions-without-log-loss.md): fixed block length and retained fraction, window [X,X+H], 1≤H≤X, two small cores counted by Pell spacing. The short-window plateau drops from X^(1/7) to X^(2/15), unconditionally:

    E(X,H) ≪ X^(2/15) + (H/√X)^(4/5)/(log(2+H/√X))^(1/5).

In particular E(X,H)≪X^(2/15) for H≤X^(2/3). This is not a pointwise exclusion.

On a dyadic core shell b≈A, the other coordinate has size V≈X^(1/2)A^(-3/2). For A>X^(1/5), use Cauchy's second-derivative estimate in the square-coordinate direction; its two endpoint errors are (AV)^(1/3) and V/√A, both decreasing in A and at most O(X^(2/15)) and O(X^(1/10)) at the crossover. The area cost in either direction is O(H/√(XA)).

For A≤X^(1/8), use the trivial floor cost O(A); it is summable by dyadic scale. For X^(1/8)≤A≤X^(1/5), slice by b. The endpoint phase is a fixed constant times b^(-3/2), with all derivatives at the standard monomial scales: the jth Fourier sum over b≈A has frequency parameter jV. The classical exponent pair (2/7,4/7), the B-transform of (1/14,11/14), gives O((jV)^(2/7) A^(2/7) + A/(jV)). See [Tao's exponent-pair database](https://teorth.github.io/expdb/blueprint/exponent-pairs-chapter.html) for the classical pair and operations. By Erdős–Turán, cutting off the Fourier sum at K≈A^(5/9)V^(-2/9) gives endpoint error O(A^(4/9)V^(2/9)+A/V). This K is at least a fixed positive constant exactly in the stated range, and can be rounded up. The main endpoint error is X^(1/9) A^(1/9), increasing geometrically to X^(2/15); A/V is bounded and its dyadic sum is O(1). Hence the large-core tail above B costs O(X^(2/15)+H/√(XB)).

Use [Hardy's pair sieve](./hardy-erdos935-pell-core-pair-sieve.md) for the small cores, contributing O(B²/log(2B)), with at most one Pell solution per pair per band. Put D=H/√X and B=max(1,D^(2/5)(log(2+D))^(2/5)). This proves the estimate. The three archive mechanisms are the chord-cap dual slice, shared frequency-window budgeting, and the marked Pell return ledger; the power improvement comes from switching estimates at different aspect ratios, not assuming either estimate is uniformly better.