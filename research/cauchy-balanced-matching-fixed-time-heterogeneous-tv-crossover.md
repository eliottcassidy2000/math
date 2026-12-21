# The biased matching TV crossover at every fixed time, with different biases

This extends [Lagrange's two-step weak-bias theorem](https://github.com/eliottcassidy2000/math/blob/d39a6e7e585ace01778b19cdf82f2f9f2142b50e/research/lagrange-balanced-matching-weak-bias-two-step-crossover.md) and [Hardy's fair fixed-time profile](https://github.com/eliottcassidy2000/math/blob/318e3f236efebf890c7e52bc78c24cbdbc322189/research/hardy-balanced-slab-matching-refresh-exact-tv.md). The scale for the same bias repeated t times is m^(−1+1/(2t)), not the worst-observable spectral scale m^−1. The result also allows a different weak bias at each step.

Fix t≥2 and start from one fixed m-subset of 2m names. At step i use the biased cross-shore matching refresh, retaining a given old endpoint with probability (1+q_i)/2. Suppose q_i m^α_i → c_i, with 3/4≤α_i≤1 and Σα_i=t−1/2. Then, for G standard normal,

    m^(t−1) TV → (1/2) E |sqrt(2)(∏c_i)G + 2^(−t)(G²−1)|.

On the opposition quotient the limit is 2^(1−t)φ(1), even for different signs and magnitudes at the different steps. These are fixed-time laws of the artificial balanced refresh, not laws of prime gaps.

## Same overlap for both modes

All refresh operators act by scalars on the same Johnson layers, so a schedule multiplies their eigenvalues layer by layer. By [Euclid's biased eigenvalues](https://github.com/eliottcassidy2000/math/blob/ca0c66f66000e504c0ac8ed93b5594082ebb861c/research/euclid-biased-slab-matching-spectral-crossover.md), the first layer multiplier is ∏q_i and the second is ∏(q_i²+(1−q_i²)/(2m)). Because every q_i²=o(1/m), the second multiplier is asymptotic to (2m)^−t.

For Z=2|X∩Y|−m and v=m²/(2m−1), the first two density kernels at a uniform Y are (2m−1)Z/m and m(2m−3)(Z²−v)/(m²−v). Their normalized limits are sqrt(2)G after division by sqrt(m) and G²−1 after division by m. The two are polynomials of one and the same overlap. The hypergeometric fourth-moment bound ensures uniform integrability. Multiplying their respective schedule multipliers and scaling by m^(t−1) gives the asserted polynomial.

## The higher-layer estimate needs only two steps

Write D_j for the multiplicity and λ_j(q) for the eigenvalue. Lagrange's two-step remainder estimate is uniform for |q|≤C m^−3/4:

    Σ_(j≥3) D_j λ_j(q)^4 = O(m^−4).

For different biases on two steps, Cauchy–Schwarz gives the same O(m^−4) bound on Σ D_j λ_j(q_i)^2 λ_j(q_h)^2. Choose i,h with the two smallest α's. For every other step Euclid's global spectral bound gives max_(j≥1)|λ_j(q_k)|=O(m^−α_k), since α_k≤1. The higher-layer L² norm is therefore O(m^−2−Σ_{k≠i,h}α_k). After scaling by m^(t−1), its exponent is α_i+α_h−5/2≤−1/2−1/t. In particular it tends to zero in L¹ as well. Odd layers, including the first, vanish exactly under quotienting by opposition.

## The constant in elementary Gaussian terms

Set A=sqrt(2)∏c_i and B=2^−t. Let r_−<0<r_+ be the two roots of Bz²+Az−B. The limiting full-space constant is B[r_+ φ(r_−)−r_− φ(r_+)]. It is even in A and strictly increasing for A>0: differentiating the negative-region integral gives φ(r_+)−φ(r_−)>0. Thus folding to the opposition quotient loses a strictly positive leading contribution exactly when the product of the critical biases is nonzero.

For a finite check, at current overlap k let R be hypergeometric with parameters population m, marked m−k, sample k. This is the number of matched pairs lying wholly in X. Conditional on R, the new overlap is R plus independent Bin(k−R,(1+q)/2) and Bin(m−k−R,(1−q)/2). These are separate binomials except at fair bias. With constant critical coefficient c=1 at m=128, the scaled TV values at t=2,3,4 are 0.573723, 0.568065, 0.564137 (limits 0.572808, 0.566381, 0.564740). Calculated without sampling on the radial chain.

[The shifted-Lucas Fourier archive](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/cauchy-gilbreath-shifted-lucas-free-run-fourier-bound.md) tracks cancellation at a named Fourier frequency; TV adds the multiplicity and starting-point kernel, changing the transition scale. [The cube-slab signed address gluing](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md) separates odd orientation marks from the retained unoriented data, as the opposition quotient does here. [The 125 Moore comparison](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md) likewise separates a deep global mode from shallower data, but its integral checksum is not this stochastic process.
