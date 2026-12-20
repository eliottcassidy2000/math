# Two correction terms for the odd lazy-walk return threshold

[Cauchy's threshold ladder](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md) gives a unique activity q_n for every positive odd n at which the n- and (n+1)-step return probabilities coincide, and 2n(1−q_n)=log(4n)+o(1). Keeping the exact beta ratio gives the sharper expansion. Write L=log(4n); then

    2n(1−q_n)
      = L + (1−L−L²/2)/n
          + (L³/6 + 9L²/8 − L/8 − 21/16)/n²
          + O(L⁴/n³).

The absolute error of the leading term is still about 0.07033 at n=501. Including the 1/n correction drops it to 0.0005382, and including the 1/n² term drops it to 0.00000372. These numerical values come from direct lazy-step convolution with bisection, not from the proof.

## Uniform expansion

Set r=2q_n−1 and s=1+r. Cauchy's Fourier root condition equates the integrals on the positive and reflected-negative intervals. Substitute x=u on [0,1] and x=ru on [0,r]. The two expressions are

    I+ = s^(-1/2) B(n+1,3/2) E[(1−Z+/s)^(-1/2)],
    I− = r^(n+1/2) s^(1/2) B(n+1,1/2) E[(1−r Z−/s)^(1/2)],

where Z+~Beta(3/2,n+1), Z−~Beta(1/2,n+1). For a Beta(α,n+1) variable, E[Z]=α/(n+1+α), E[Z²]=α(α+1)/((n+1+α)(n+2+α)), and E[Z³]=O(n^(-3)). Since r→1, all Taylor remainders of these two factors are uniformly bounded by a constant times Z³ for all Z∈[0,1] once r≥1/2. Write the two bracket factors as 1+A₁/n+A₂/n²+O(n^(-3)) and 1+B₁/n+B₂/n²+O(n^(-3)). The coefficients are

    A₁ = 3/(4s),        A₂ = −15/(8s)+45/(32s²),
    B₁ = −r/(4s),       B₂ = 3r/(8s)−3r²/(32s²).

The exact ratio B(n+1,3/2)/B(n+1,1/2) is 1/(2n+3). Taking logarithms of I+=I− gives

    n log r = −log(2n+3) − (log r)/2 − log s
                + (A₁−B₁)/n
                + [(A₂−B₂)−(A₁²−B₁²)/2]/n² + O(n^(-3)).

Put λ=n(1−r). Cauchy's leading estimate supplies λ=O(L). Use A₁−B₁=1/2+(1−r)/8+O((1−r)²); the quadratic coefficient in brackets at r=1 equals −13/16, with error O(1−r). Expanding both sides now gives

    λ = L + A(λ)/n + B(λ)/n² + O(L⁴/n³),
    A(y)=1−y−y²/2,
    B(y)=−y³/3−3y²/8−y/8−5/16.

First this yields λ−L=O(L²/n), then λ−L−A(L)/n=O(L³/n²). A final substitution gives λ=L+A(L)/n+[A'(L)A(L)+B(L)]/n²+O(L⁴/n³), the displayed formula. This only sharpens the abstract walk/mean-detour threshold. It is not a prime statistic or a new elliptic chart.
