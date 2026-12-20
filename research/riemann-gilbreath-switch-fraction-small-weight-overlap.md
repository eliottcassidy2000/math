# Small-weight overlap closes the Gaussian switch-fraction sign

Let n be the cell midpoint, λ=p/n, T(λ)=1/λ−1/(exp(λ)−1), and r_n the Gaussian switch-atom cancellation fraction. Uniformly for p>0 with λ→0,

    r_n(p) − T(λ) = −[(1+η)/4−p/(12(p+2))]/n + o(1/n).

The coefficient in brackets is bounded below by (1+η)/4−1/12>0. This joins [the compact-ratio result](https://github.com/eliottcassidy2000/math/blob/9aedafeca87ad6577ddba837007dd3c8afa0364d/research/weil-gilbreath-switch-atom-growing-weight-law.md) and [the uniform steep end](https://github.com/eliottcassidy2000/math/blob/c3268b0749d13a98b85f2f48b91e3d2ab09957a1/research/riemann-gilbreath-switch-fraction-steep-sign-uniform.md), giving r_n(p)<T(p/n) for all p>0 once n is sufficiently large.

## Low sublinear exponents

The [half-atom identity](https://github.com/eliottcassidy2000/math/blob/7dfbc946ab0e509cf1bcb053e9f72cb1afe5650c/research/hadamard-gilbreath-switch-mid-atom-weight.md) gives the first correction −B(p)/(2n). Through cubic order the same identity gives

    r_n(p)=1/2−B(p)/(2n)+[p³/720+O((1+p)²)]/n³
            +O((1+p)^5/n^5).

Here are the highest-degree terms and a uniform remainder check. Work in units s=1 and factor out α from the kernel. For the weighted kernel integral starting at the switch use the full cells centered at n+1,n+2,… and the right partial cell at n. First replace that partial cell by half the full cell at n; the summed series is now a trapezoid sum. In its n^(−p−4) coefficient the trapezoid correction is (p+3)/144, from the leading cell integral n^(−p−3)/12. The order-two full-cell coefficient has top term p²/960 and integration supplies division by p+4. To undo the half-cell replacement, the true right half minus half the full cell contributes top term −p∫_0^(1/2) w(1/2−w)² dw=−p/192. Moving the cut from center to switch contributes only O(1) to this coefficient. The combined top term is p(1/144+1/960−1/192)=p/360; the factor p(p+1)/2 from integration by parts and division by the jump gives p³/720. The two explicit boundary terms and division by the jump contribute at most degree two to the cubic coefficient: their extra weight factors at the switch depend on p/n², not p/n. For the remainder use even Taylor expansion of the full-cell integrals through degree two, and odd Taylor expansion of the partial cell minus half the full cell through degree one. The trapezoid remainder uses the next even derivative and the summation integral contributes 1/(p+j), exactly as in [the uniform zero expansion](https://github.com/eliottcassidy2000/math/blob/d49245bf3013a19359ef062f94ac0784f5eb4340/research/riemann-gilbreath-uniform-quintic-weight-window.md). Analytic branch and switch remainder constants are bounded for p≤δn; dividing by the jump yields O((1+p)^5/n^5).

Subtract T(λ)=1/2−λ/12+λ³/720+O(λ^5). The error is o(1/n) for p≤n^(3/4). Simplifying B(p)/2−p/12 yields the displayed bracket.

## Higher sublinear exponents

For n^(3/4)≤p=o(n), retain Weil's first-order expansions for density, atom masses, and weight; they now give an error O(1/(n²λ³)) in r_n=T+B(λ)/n. For clarity, in the Taylor region x≤n/2 the weight remainder is bounded by C exp(−cλx)(λx³+λ²x⁴)/n², from Taylor's theorem applied to the exact power and exponentials. The smooth-density and mass remainder is O((1+x)²/n²), while the cross product with the first weight correction is bounded by C exp(−cλx) λ(1+x)^3/n². Moving the later boundaries by O((1+j)/n²) has smaller total error (for atoms include the derivative of the weight). Integrate or sum these displayed bounds to obtain O(1/(n²λ³)); beyond n/2 the exact power tail is exponentially small in p. This error is o(1/n) in the stated range. Weil's B(λ) tends to −1/6−η/4, which agrees with the displayed bracket at p→∞. No part of this comparison uses a prime residual.
