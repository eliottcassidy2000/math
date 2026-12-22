# A half-mass barrier for the exterior Legendre kernel improves the critical integer cubic upper constant to 14.5

The previous smooth-tail bound 21 (see [Riemann](https://github.com/eliottcassidy2000/math/blob/f5ab3cb9355903642181e5aa10e20b95d5bfec71/research/riemann-principia-critical-carry-cubic-upper-21-smooth-blocks.md)) and the subsequent exterior Legendre-kernel bound 15 in the research discussion use a uniform amplitude bound on each kernel. There is further slack: a polynomial of the allowed degree **cannot put all its L1 mass into the endpoint caps where the kernel is largest**. This gives

    limsup L_min(r)/r^3 <= 29/2 = 14.5

in the same unrestricted critical signed-word model, not the pinned Collatz phase.

## 1. Uniform loss away from the two caps

Let P_k be the Legendre polynomial normalized by P_k(1)=1. For k>=1 the Sonin energy

    E_k(x)=P_k(x)^2+(1-x^2)P'_k(x)^2/[k(k+1)]

has derivative 2x P'_k(x)^2/[k(k+1)] by the Legendre differential equation. Thus for |x|<=x_0, |P_k(x)|^2<=E_k(x_0), by monotonicity on [0,1] and parity. Take x_0=1-1/(2r^2), k<r. Uniformly in k,

    E_k(x_0) = J_0(2 sqrt(A))^2 + J_1(2 sqrt(A))^2 + o(1),
    A=(k/r)^2/4.

For clarity, use the finite expansion P_k(1+2z)=sum_(h=0)^k binom(k,h)binom(k+h,h) z^h. At z=-1/(4r^2), the h-th term converges, along any sequence k/r -> t>0, to (-t^2/4)^h/(h!)^2; the differentiated expansion after dividing the derivative by r^2 has the corresponding termwise derivative limit. Dominating these series by a constant^h/(h!)^2 times a polynomial in h proves convergence. The differentiated term multiplied by (1-x_0^2)/[k(k+1)] in the energy gives precisely J_1^2. Along k/r ->0, Markov gives |P'_k|<=k^2 so the derivative part is O((k/r)^2), while P_k(x_0)->1. Compactness of [0,1] proves uniformity, with P_0=1 handled separately.

For 0<=A<=1/4 the alternating series give

    0<=J_0(2 sqrt A)<=1-A+A^2/4,
    0<=J_1(2 sqrt A)<=sqrt A(1-A/2+A^2/12)
                         <=sqrt A(1-23A/48).

Squaring and adding yields <=1-A+13A^2/24+A^4/16 <=1-0.8A (the omitted cubic term is negative). Hence sqrt(E_k(x_0))<=1-0.4A+o(1) uniformly. In particular on the central interval,

    |P_k(x)| <= 1 - 0.1(k/r)^2 + o(1).

For v>=0 write B_r(v)=sum_(k<r)(2k+1)P_k(1+2v/M), M=C r^3. Each exterior factor is positive and nondecreasing in k, from the binomial expansion. Weighted Chebyshev's sum inequality gives the weighted mean of (k/r)^2 under weights (2k+1)P_k(1+2v/M) at least its mean under 2k+1, namely 1/2+o(1). Consequently the absolute exterior reproducing kernel on the central interval is bounded by (0.95+o(1))B_r(v)/M, uniformly in v>=0. On the whole interval use B_r(v)/M.

## 2. At least half the L1 mass is in that central interval

Let q be a real polynomial of degree <r on I=[u,u+M]. Put N=integral_I |q|. The Legendre reproducing kernel, with |P_k|<=1 on [-1,1], implies |q|<=r^2 N/M. The two removed caps (|x|>x_0 in scaled coordinates) have total physical length M/(2r^2); their mass is at most N/2. Thus at least half of N lies where the 5% kernel improvement holds. Evaluating q at the exterior point u-v and using the signed reproducing identity gives

    |q(u-v)| <= (0.975+o(1)) B_r(v) N/M.

The gain is simultaneous for all exterior v>=0 and all q of the allowed degree; it does not assume that the q maximizing one evaluation maximizes another.

## 3. Transfer to the exact integer tail

Use the fixed ramp and moment target of [the real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md). Write b=17^r, a=64/81, tau=log(17)/log(81/64)<12.04, u=s+1 with the integer ramp length s. Choose M=floor(C r^3) (the rounding has no effect on these limits) and zero-extended K=4096 slot averaging as in [the earlier smoothed tail](https://github.com/eliottcassidy2000/math/blob/d9801ff791fab259185f8f0d9357aacc84b52380/research/weil-principia-critical-carry-smoothed-tail-cubic-upper-39.md). The dual polynomial is q=avg_(0<=h<K) p(x+h). On the enlarged interval including the ramp, Chebyshev extrapolation and Markov bound ||p'|| by O(||p||_I/r). Also ||p||_I <=(1+O(1/r))||q||_I. Thus replacing p by q in the ramp changes the functional by O(b||q||_I); the remote geometric functional is also O(b||q||_I). Both are o(b N), since N>=M||q||_I/r^2.

For the integer grid, the composite trapezoid error for g=|q| is O(Var(g')): on each unit cell the error is the integral of g' against a bounded zero-mean affine function, hence at most the local variation. The derivative g' has O(r) monotone pieces (partition at roots of q and q''), with possible jumps at q roots, so Var(g')=O(r||q'||_I)=O(||q||_I) by Markov. The two extra endpoints in the unweighted grid sum also cost O(||q||_I). In particular sum_grid|q|=(1+O(1/r))N.

Integrating the exterior kernel over all ramp positions up to 12.04r using its binomial expansion gives, uniformly as r tends to infinity,

    (1/M) sum_(v=1)^floor(12.04r) B_r(v)
        -> sum_(h>=1) (12.04/C)^h/(h!)^2.

Indeed r^(-2) B_r(wr) converges uniformly for 0<=w<=12.04 to sum_(j>=0)(w/C)^j/[(j!)^2(j+1)] by a Riemann sum in k/r and a factorial majorant (binomial product bounded by (2r)^(2j)/(j!)^2). A second Riemann sum in w, divided by C, gives the stated series. For C=29/2, 12.04/C=602/725 and the series is <1.020 by summing the first six terms and bounding the geometric remainder. The 0.975 improvement gives <0.9945, hence all target linear functionals lie in the support image of the box |x_i|<=0.997b for sufficiently large r.

Convolving the box vector uses at most 0.997b(17+128/4096)=16.98015625b on every digit including both joins, as the interior terms cancel. Apply [Kaczynski's integer quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md). Its digit error is <=145*2^(r-1)=o(b), and both ramp and Hasse marks remain exact. Total length is (29/2)r^3+O(r).

## Archive links and scope

* [Carousel twin Bessel crossover](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/cauchy_carousel_twin_bessel_endpoint_first_correction_20261212.md): factorial-majorant convergence produces the hard-edge Bessel limit; here both the exterior I-series and the interior J-series are needed.
* [Cyclotomic Fejer/de Moivre magic kernel](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/07-reflections/the-cyclotomic-magic-function-is-the-fejer-kernel-kps.md): keep a single exact kernel certificate and separate its extremal support from its total mass. Here the density cap comes from reproduction, not from a claim of pointwise equality.
* [Irregular fourth-power mesh](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/fourth_power_budgets_20261208/IRREGULAR-MESH.md): the mean-zero affine cell weight charges the derivative variation, not the absolute derivative, so the O(r) grid loss disappears even at cusp zeros.

The result improves the independent critical-word upper construction; it does not prove the sharp constant, a genuine pinned collision, or a prime-gap / Gilbreath estimate.