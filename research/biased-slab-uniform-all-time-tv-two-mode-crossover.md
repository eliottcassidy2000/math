# A uniform all-time two-mode slab mixing law

2026-12-21. Extends [Gauss's two-step crossover](https://github.com/eliottcassidy2000/math/commit/6df3c04d8ee91ba15941f3807f4f15c72015f91d) and [Euclid's biased spectral comparison](euclid-biased-slab-matching-spectral-crossover.md). Named balanced matching refresh, not an actual-prime distribution theorem.

Start at a specified m-subset, stationary pi uniform on the m-of-2m slice. Each matched pair retains the old endpoint with probability (1+q)/2. Put
 b=q²+(1−q²)/(2m), D_2=m(2m−3),
 A=√(2m−1) q^t, B=D_2 b^t/[2(m−1)].
For each fixed C and all |q|≤C m^(−1/2), uniformly over every integer t≥2, the exact TV has asymptotic
 TV_t = (1/2) E|A G+B(G²−1)| + o(|A|+B),   G standard normal.
The error divided by |A|+B tends to zero uniformly in t and q. On the opposition quotient,
 TV_t^opp ∼ 2 φ(1) B
uniformly over the same range. In particular the theorem still applies when t increases with m and the two amplitudes become extremely small. They are on the same overlap coordinate, not independent normals.

## Uniform tail

Write Z=(overlap−m/2)/sigma_m under pi, sigma_m²=m²/[4(2m−1)]. The degree-one and degree-two likelihood components at time t are exactly AZ and B(Z²−1) from the zonal polynomials. For the rest, transitivity and orthogonality give squared norm Σ D_j lambda_j^(2t). Gauss's degree estimates at step two imply even j≥4 L² remainder O(m^-2), and odd j≥3 L² remainder O(q²/√m), uniformly for |q|≤C m^-1/2. In the latter estimate keep q⁴ in the squared norm O(m q⁴ U_1)=O(q⁴/m), rather than replacing it prematurely by its cap. These are the same U_r estimates of that proof, absorbing the exp(O(√r)) factor into geometric decay. At later t, Euclid's eigenvalue comparison multiplies the even remainder by at most b^(t−2), and the odd remainder by at most |q|^(t−2), with the odd part identically zero when q=0. Because b≥1/(2m) and D_2/[2(m−1)] is comparable to m, the even bound is O(B/m). The odd bound is O(|A|/m). Thus both relative tail costs hold uniformly, even at arbitrary large t.

The hypergeometric overlap Z converges in distribution to G with convergent second moments (indeed exactly E Z²=1), giving uniform integrability. For normalized coefficients (A,B)/(|A|+B) the functions |aZ+b(Z²−1)| have expectations converging uniformly to their Gaussian counterparts: coefficients lie in a compact set and the expectation difference for two coefficient pairs is bounded by their difference times E(|Z|+|Z²−1|)≤3. A finite net proves uniform convergence. The displayed formula follows from TV as half the L¹ norm. For the quotient pair X and complement X the odd likelihood cancels, leaving exactly the even components and the same folded radial expectation.

## Closed profile and dynamic crossover

Define eta=|A|/B, v=(√(eta²+4)−eta)/2. Then
 (1/2)E|A G+B(G²−1)| = B[φ(v)/v+v φ(1/v)].
Indeed the quadratic roots are −1/v and v; integrate the two positive tails (mean zero). The normalized profile F(eta) is strictly increasing for eta>0, with F(0)=2φ(1), F'(eta)=φ(v)−φ(1/v)>0, F(eta)=2φ(1)+(φ(1)/2)eta²+o(eta²). As eta→∞ it is asymptotic to eta/√(2π). Folding erases the linear mode, but the TV difference is only second-order in a small amplitude ratio; one must not treat the information loss as linear in the erased coefficient.

For fixed t≥2 the exact known-source bias threshold is |q| of order m^(-1+1/(2t)). At q=kappa m^(-1+1/(2t)),
 m^(t−1) TV_t → (1/2)E|√2 kappa^t G+2^(−t)(G²−1)|.
It recovers the two-step m^-3/4 threshold and tends toward the spectral 1/m threshold as t increases.

At q=kappa/m, the eigenvalue crossover is around |kappa|=1/2, yet the source-profile amplitude ratio is
 eta = (√(2/m)+O(m^-3/2)) (|q|/b)^t.
For |kappa|>1/2 and t=O(log m), this is asymptotic to √(2/m)(2|kappa|)^t. Hence known-site TV stays quadratic until about log(m)/(2 log(2|kappa|)) steps, then switches to linear (up to the integer rounding phase). Below the spectral crossover it stays quadratic uniformly in time; at kappa=±1/2, the exact |q|/b<1, so it does too. At and above this logarithmic threshold the exact ratio, not a fixed-time approximation to eigenvalues, is the stable readout.

## Three archive doors

* [Nine-clock named excursion bias](https://github.com/eliottcassidy2000/math/commit/f03d960be8f102ba4824e4b5216936c41bc34be7): fair parity hides an alternating partner mode. Here opposition erases one Johnson mode, and the exact amplitude formula prices its effect on a known source.
* [Odd-square aliquot 11-adic digit law](https://github.com/eliottcassidy2000/math/commit/5b6c30fefcff88e92db385526ac3c2e535ea54f3): only one marked lane cancels the two terms at their critical scale. The present two-mode crossover also depends on the same physical marked coordinate but is a different, analytic, cancellation test.
* [q-Rédei and score moment-map archive](https://github.com/eliottcassidy2000/math/commit/32e71bba9fac5578ca776688174f98ef5dcd4e8b): score-realization and odd/even statistics were separate readouts. Here retaining the first and second zonal polynomials yields a complete relative TV approximation; the coarse spectral maximum alone does not.
