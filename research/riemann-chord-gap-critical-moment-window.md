# Chord-gap moments in the critical window at p=1

Write Y_m for the adjacent balanced-palindrome score gap divided by 2^(2m), with the same uniform adjacent-pair convention as [the Gaussian dyadic tail](https://github.com/eliottcassidy2000/math/blob/96ea93a2bfb15133e60e6d321050149ae8e5e8c3/research/weil-chord-palindrome-gap-tail-square-root-gaussian-cutoff.md). The [fixed-p moment transition](https://github.com/eliottcassidy2000/math/blob/c6318661d97a7adc18c7e9c46cd6795127339639/research/cauchy-chord-palindrome-fractional-moments-and-macroscopic-saddle.md) has a critical window of width 1/sqrt(m). For any fixed real λ, let p_m=1+λ/sqrt(m). Then

    E[Y_m^p_m] / sqrt(m)
       → (1/2) ∫_0^∞ exp(λ log(2) t - t^2/4) dt
       = (sqrt(pi)/2) exp(c^2) (1+erf(c)),  c=λ log(2).

In particular λ=0 recovers the mean constant. The dyadic mantissa phase does not disappear pointwise; its integral over each band contributes exactly 1/2.

## Domination for a moving moment

The dyadic tail note proves the limit for k/sqrt(m) in a compact range. To justify summing the exponentially tilted bands, one needs the following uniform envelope for integers k≥0:

    2^k Pr(Y_m>2^k) ≤ C exp(-c_0 k^2/m).

Here is a proof using the same pivot parameters A,B. Put r=max(A,B), b=min(A,B), and s=r+b+2. A contributing pivot needs r≥k-4, since its normalized score is at most 9·2^r. The fixed suffix likelihood, relative to 2^-s, is the required remaining binomial point mass divided by the original central binomial point mass. For a fair binomial with n trials its atom at distance h from the center is ≤C (n+1)^(-1/2) exp(-c h²/(n+1)). This follows by comparing successive binomial coefficients to the central one and multiplying the ratios. In this application h is at least (r-b-1)/2, up to a harmless truncation at zero.

When s≤m, the ratio is therefore ≤C exp(-c (r-b-1)^2/m). For b≤r/2, summing the fair suffix weights with r≥k-4 yields the claimed bound, using (r-b-1)^2≥c' r² for r≥4. For b>r/2, summing the additional geometric penalty 2^-b gives O(exp(-c'k)), which is no larger than the desired Gaussian envelope because contributing k≤m+4.

When s>m, the likelihood ratio has an extra factor at most C sqrt(m) instead of a constant. If b≤r/2 then r is of order m and the imbalance already makes the ratio exponentially small in m, absorbing that factor. If b>r/2, then b is of order m and its geometric penalty absorbs the factor instead. In both cases sum the remaining 2^-r over r≥k-4 as before. Adjusting absolute constants handles bounded m and k. The normalization from omitting the final address is bounded independently of m.

## Passage to the limit

For sufficiently large m, p_m>0 and the integral identity for a positive moment applies. The part x<1 contributes at most 1. The k-th dyadic band contributes

    p_m 2^{k(p_m-1)}
       ∫_1^2 y^{p_m-1} [2^k Pr(Y_m>2^k y)] dy.

For k/sqrt(m)→t>0 the bracket tends uniformly in y to exp(-t²/4)(1-y/3). The new envelope bounds the full band by C_λ exp(|λ| log(2) k/sqrt(m) - c_0 k²/m). This is integrable on the rescaled k-axis. Hence the normalized band sum is a dominated Riemann sum, with mantissa integral ∫_1^2(1-y/3)dy=1/2. Completing the square gives the formula. This is about the chord family's adjacent gaps, not about pruning, circle discrepancy or Chan–Pak coverage.

## Joint phase under moment weighting

Under the probability law tilted by Y_m^{p_m}, let K=floor(log_2 Y_m) and U=Y_m/2^K in [1,2). Then (K/sqrt(m),U) converges to an independent pair: the first coordinate has density proportional to exp(c t−t²/4) on t≥0; the second has density 2u/3 on 1≤u≤2. The unweighted rescaled mass inside a band has density exp(−t²/4)/3 in u, by differences of the uniform tail limit (which also rules out atoms at the band endpoints). Multiplication by the moment weight adds the factor u and the separate scale factor exp(c t). The same Gaussian envelope bounds the tilted band sum; bins with K<0 have total tilted weight at most 1. Division by the moment gives the joint limit. Thus the phase density of a sampled, moment-weighted gap is not the phase profile 1−u/3 of the survival function.

## Critical-window length of the neighboring gap ladder

The [deterministic geometric shadow](https://github.com/eliottcassidy2000/math/blob/3e967674246b68c9ec2c6745ff0b1fc8544187fd/research/chord-palindrome-macroscopic-geometric-carry-shadow.md) also applies in the critical window. If L=max(A,B) is its length, then under critical moment weighting L/sqrt(m) has the same limit as K/sqrt(m). In particular the ladder length has a nondegenerate half-Gaussian limit after rescaling by sqrt(m) at the mean, unlike the near-deterministic macroscopic length at fixed p>1.

To check this, first restrict K=k to ε sqrt(m)≤k≤T sqrt(m), losing arbitrarily little tilted mass as ε→0 and T→∞. Always L≥k−4 by the score bound. For any h>0, in this band the probability that L≥k+h is at most C sqrt(m) 2^(-k-h) by the crude suffix likelihood bound and summing over both runs. Multiply by the maximal tilt 2^{(k+1)p_m}, sum O(sqrt(m)) bands, and divide by the critical moment, which is of order sqrt(m). Taking h proportional to sqrt(m) makes the resulting error vanish. Likewise the event min(A,B)≥h has the extra factor 2^-h on top of 2^-k. Therefore min(A,B)/sqrt(m)→0. With probability tending to one the long and short runs differ by a diverging number of bits, and the prefix retains m−O(sqrt(m)) ones after restricting to any fixed compact range of L/sqrt(m); its stripped integer z tends to infinity. The deterministic ladder estimate now has vanishing error uniformly through the end, including the terminal 3/4 correction. This supplements the limiting one-gap distribution with a one-sided neighborhood length.

## Actual mass deficit: the short run survives rescaling

Let S be the sum of the marked geometric shadow, g the central gap, L the longer carry, and b the shorter carry. The [exact shadow slopes](https://github.com/eliottcassidy2000/math/blob/c9b4a6339dd73970c8f0710726977e7f18324130/research/chord-palindrome-carry-shadow-exact-finite-deficit.md) and main slope give

    K = 8·2^b·4^L + 8·2^L(4^b−1) + 6 − 8·2^b,
    K_shadow = 2^b(8·4^L − 12·2^L + 4).

Consequently 2^L(1−S/g) tends conditionally on b to 3/2 + 2^b − 2^(−b). The error from replacing each affine score by its slope times z is O(2^L/z); it vanishes in the critical window, since L is O(sqrt(m)) with arbitrarily high tilted probability and the prefix retains m−O(sqrt(m)) ones on such bands. In particular, 3/2 is the actual leading coefficient only when the short run is zero.

The short run under critical weighting converges to Pr(b=j)=2^(−j−1), independently of the limiting rescaled log-length and mantissa. Indeed for each fixed j the dyadic tail summation in Weil's proof retains exactly the fraction 2^(−j−1): the two directions each have the same Gaussian factor and each suffix probability has the factor 2^(−j−2). For tail control in j, restrict to compact K/sqrt(m) as before. On s≤m the uniform central binomial ratio bound gives O(2^(−k−j)) for short run at least j; on s>m the long total suffix cost is exponentially small uniformly on those compact bands. This permits summing over j after tilting. Thus the rescaled *actual* deficit has a discrete limit, with masses 1/2, 1/4, 1/8 at 3/2, 3, 21/4 and subsequent masses given by the same geometric rule. No assertion about expectations of this unbounded rescaled deficit is needed.
