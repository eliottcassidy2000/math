# Erdős #25: the sharp laminar guard factor does not tensorize

**Scope:** a divisor-guard lower bound, not a counterexample to logarithmic density. Take the [sharp laminar factor-two construction](https://github.com/eliottcassidy2000/math/blob/f9350265c108a1549d0dfa939134aef0e95e0a89/research/erdos25-laminar-divisor-guard-sharp-factor-two.md) into independent prime-bank product charts, as in the [product Ferrers bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md). Crossing already breaks the constant two with two banks. With d banks, this example forces a ratio growing exponentially in d even though its conditional weight tensor has rank one.

## The witness budget is exactly one

For coordinate j choose its own prime P_j and a finite P_j-adic tree. At every nonleaf keep P_j−1 children. Put a_j(C)=1/P_j at nonleaves and a_j(C)=1 at leaves. Define λ_j(C)=a_j(C)μ_j(C). For every used cylinder A the sum of charges at or below A is exactly μ_j(A), by induction; for an arbitrary coordinate cylinder the corresponding sum is at most its mass.

For each product of used nodes R=C_1×...×C_d give R a finite list of fresh private primes with sum of reciprocals at least a(R)=∏a_j(C_j), arbitrarily close to a(R), and with all summands arbitrarily small. A row has one of those private primes times the core period of R. The private primes are distinct globally and avoid all P_j. Charge the rows at R in total λ(R)=∏λ_j(C_j), splitting this in proportion to their reciprocal moduli. Each row's charge is no more than its reciprocal modulus, and the global charge is one.

A divisor guard containing a private prime can cover at most the row that owns it, so its cost bounds the charge it covers. A guard without a private prime is a product of coordinate cylinders; the total charge of all product rows below it factors into the coordinate descendant sums and is again at most its cost. This proves a lower bound of one for any whole-row divisor bank, including guards outside the product tree. The period-one guard attains one.

## Haar mass falls, even with two crossing coordinates

Take private primes sufficiently large after fixing finite trees. Conditional avoidance approaches exp(−∏Z_j), where Z_j(x)=Σ_{C containing x}a_j(C). This follows from the product over distinct private primes, since reciprocal sums converge to the designated weights with the largest summand tending to zero. All Z_j are independent under core Haar. In the infinite-depth limit Z_j has the law aG, for a=1/P_j and G geometric on {1,2,...} with success probability a: each visited nonleaf adds a, and taking the missing child stops the accumulation. Contributions from the finite terminal level vanish in probability as depth tends to infinity. Sending the distinct P_j to infinity gives independent mean-one exponentials E_j. Therefore finite prime-bank examples approach Haar mass
```
u_d = E[1−exp(−∏_{j=1}^d E_j)].
```
For d=2, condition on E_1 to obtain u_2=1−E[1/(1+E_1)]<1/2 by strict convexity. So cost/Haar mass can exceed two even with only two core primes. For arbitrary d,
```
u_d <= E[(∏ E_j)^(1/2)] = (sqrt(pi)/2)^d .
```
Each approximation can be made arbitrarily close at fixed d using finite trees and finitely many distinct moduli. No dimension-free constant bounds guard cost by Haar mass for this scheme.

## Exponential rate of the construction

Let s∈(0,1) be the unique minimizer of M(s)=Γ(1+s), which exists by strict log-convexity and Γ(1)=Γ(2)=1. Let σ² be the variance of log E under the Gamma(1+s,1) law. Then
```
u_d ~ Γ(1+s)^d Γ(1−s) / (s σ sqrt(2πd)).
```
Write S=Σ log E_j and tilt its summands by exp(s log E)/M(s). The new summands have mean zero, variance σ² and smooth density proportional to exp((1+s)t−e^t). The tilt gives u_d=M(s)^d E_s[g(S)] for g(t)=e^(−st)(1−exp(−e^t)). Under the tilt the density of S, multiplied by sqrt(d), converges at each fixed point to 1/(σ sqrt(2π)) and is uniformly bounded after that multiplication: the summand characteristic function is integrable by two integrations by parts, has magnitude strictly below one off zero, and near zero has expansion 1−σ²t²/2+o(t²) and magnitude bounded by exp(−c t²). Fourier inversion, scaling by sqrt(d), and splitting a small neighborhood of zero from its complement prove the two assertions. The test g is integrable, so dominated convergence applies. Substitution x=e^t and integration by parts give ∫g=Γ(1−s)/s.

This prices a particular certificate. It is not a lower bound on activated integer mass or a failure of Erdős #25; every witness board here is finite. Tensoring the guard dual is sound, but tensoring its calibration to Haar union mass is not. This is a distinct obstruction from choosing a good partition of the actual integer exposure.
