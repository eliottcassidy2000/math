# A logarithmic average of unmarked triangle counts still tests Dirichlet GRH

Fix q, g=φ(q), and let d(x)=π(x;q,1)−Li₂(x)/g, with Li₂(x)=∫₂ˣdt/log t. For q=1 count all primes. In the [nested unlabelled tournament tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md), the total triangle deficit Δ(x)=|D(x)|(|D(x)|+1)/2, where D(x)=π(x;q,1)−floor(Li₂(x)/g). Only the vertex count and triangle count are read from a board; x is the external prime/reference clock.

**Theorem.** GRH for every primitive character inducing a character modulo q is equivalent to boundedness, as X→∞, of
```
 M_q(X) = (1/log X) ∫_{2}^{X} [ (log t)²/t ] Δ(t) dt/t.
```
In fact under GRH this has a limit. Let r_q count the square roots of 1 in (Z/qZ)×, taking r₁=1. For each signed ordinate γ let m(γ) be the total multiplicity of zeros at 1/2+iγ in all the inducing primitive L-functions, including ζ for the principal character. The limit is
```
 ( (r_q+m(0))² + Σ_(γ≠0) m(γ)²/(1/4+γ²) ) / (2g²).
```
The sum is over distinct signed ordinates. No independence or simplicity of zeros is assumed. In particular, shared ordinates add *before* squaring. This is a criterion, not a proof of the hypothesis.

## Reverse: an averaged square still controls analytic continuation

Put y=log x and F(s)=∫₂^∞ d(x)x^(−s) dx/x, initially for Re s>1. Since |d(x)|≤|D(x)|+1 and D²≤2Δ, bounded M gives ∫_(log 2)^Y |e^(−y/2) d(e^y)|² dy=O(1+Y). For any δ>0 the same square integral with e^(−δy) is finite by partial integration (or summing unit blocks). Cauchy–Schwarz supplies absolute convergence of F and all its derivatives on compact subsets of Re s>1/2. Omitting the (log t)² weight from the assumed bounded mean would also be enough for this direction.

Write θ₁(x)=Σ_(p≤x,p≡1) log p. Partial summation gives the exact relation θ₁(x)−(x−2)/g = (log x)d(x)−∫₂ˣ d(t)dt/t. Its Mellin transform is −F′(s)−F(s)/s. Reinstating prime powers changes the transform by a holomorphic function on Re s>1/2: the terms beyond primes are O(√x log²x). On Re s>1 the transform of the corresponding centered von Mangoldt sum, multiplied by s, is (1/g)Σ_(χ mod q)(−L′/L)(s,χ) minus the transform of the principal linear term and a lower-end correction, analytic away from s=1 in this half-plane. At any zero in 1/2<Re s<1 the logarithmic derivatives have the same-sign residues −mχ; imprimitive Euler factors contribute no pole there. Thus holomorphy rules out every off-line zero to the right; the primitive functional equations supply the other half. A sufficiently bad sparse sequence of discrepancies cannot be hidden by this averaging.

## Forward and limit: finite zero sums first, then square

Use the explicit-formula mean-square truncation from [Rubinstein–Sarnak, §2, Lemma 2.2](https://www.math.uwaterloo.ca/~mrubinst/publications/Chebyshev.pdf). For clarity, their prime-race presentation subtracts the common prime count, so the principal frequency series in the calculation here is not discarded. Before subtracting that count, the same truncation estimate applies to each centered von Mangoldt sum, including ζ with its pole term removed. The proof of the mean-square tail uses the unit-interval zero count O_q(log(|γ|+2)) and the oscillatory integral bound min(Y,2/|γ−γ′|); neither needs a nonprincipal character once the pole term has been taken out. At fixed truncation T the limsup normalized squared tail is O_q(log²(T+2)/T); the finitely many omitted Euler primes contribute only O_q(log x) to each von Mangoldt sum.

Therefore g·e^(−y/2)(ψ₁(e^y)−e^y/g) is represented in logarithmic mean square by −Σ_γ m(γ)e^(iγy)/(1/2+iγ). To pass to θ₁, subtract the square-prime contribution. These primes lie in the r_q roots of 1; the fixed-modulus prime number theorem gives a contribution asymptotic to r_q√x/g, and higher powers are o(√x). Thus the normalized θ₁ series gains constant −r_q. The lower limit 2 in Li₂ changes no frequency.

Partial summation from θ to π keeps the same series for g·y·e^(−y/2)d(e^y). Indeed, if f(y)=g e^(−y/2)(θ₁(e^y)−(e^y−2)/g), then the integral correction to the normalized prime count is
```
 y∫_(log 2)^y e^(−(y−v)/2) f(v)/v² dv.
```
The part v≤y/2 decays exponentially times a polynomial, using the explicit-formula pointwise GRH bound f(v)=O_q((1+v)²). For v≥y/2 it is bounded by 4/y times the exponential convolution of |f|. That convolution has bounded mean square by Cauchy–Schwarz in the kernel and Fubini on each initial interval; multiplying by 1/y makes its mean square tend to zero. This also explains why evaluating just the limiting distribution against an unbounded square would not on its own be a sufficient justification.

For finite zero sums the only surviving cross terms in the mean square have equal frequencies. Even principal/nonprincipal common zeros are thus grouped with multiplicity m(γ). Their squared grouped coefficients are summable by the unit-interval zero count. The mean-square tail then gives the asserted limit. Finally Δ=d²/2+O(|d|+1) because rounding costs less than one. The mean of the normalized rounding term tends to zero by Cauchy–Schwarz against y e^(−y/2). This proves the formula.

## What transfers to the other boards

- The [marked Fourier board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md) reconstructs separate character operators; the [native conductor lattice](https://github.com/eliottcassidy2000/math/blob/25ecafafefa98b3e40c4c8a11a0107a10c26e786/research/hardy-dirichlet-grh-native-conductor-smith-normalization.md) prices integral projection. The present scalar mean neither reconstructs those operators nor identifies which character contributed a zero. A difference cover can compress registered reconstruction without supplying a positivity witness inside the compression; a scalar Mellin certificate uses a different property, noncancellation in the split class.
- The October [Gaussian gap candidate series](https://github.com/eliottcassidy2000/math/blob/2b96df316ec324bb8785c45d672f5562f5f2abfa/05-knowledge/results/session58_hourglass_complement_geometry_20261025/gap-dirichlet/RESULT.md) isolates primes 1 mod 4 with exact Euler factors and checks which analytic singular terms survive a sum of several series. There the object counted is a valuation-filtered candidate, not an actual signed gap relation. Here all character residues at a shared zero have the same sign; that is why the split-class average can be used, not a general rule for Euler products or progressions.
- The [ordered near-dyadic Gilbreath board](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) needs the order of prime sites. For a synthetic binary tape and even P, compare the concatenation 0^P 1^P with two copies of 0^(P/2) 1^(P/2). Both have the same final histogram, but the lag-P XOR word is all ones in the first and all zeros in the second. This tests only loss under histogram compression, not an assertion about realizable prime tapes. An exact final deficit, a difference cover of ordered sites, and a conjectural estimate on actual lagged primes are three different things.
