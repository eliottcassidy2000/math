# The escaped Artin count has a gamma-normalized generating function

Start with [Euler's marked delay law](https://github.com/eliottcassidy2000/abstract-structures/commit/d86208cc6b50cb54caa59a1f6c262ce2f3b80c8e). Keep its same hypotheses on Artin primes and the same limit order: first k→∞ at a fixed polynomial exponent θ, then θ→∞. Let J count Artin factors above the wheel cutoff in that limiting model, and let B_s(θ)/B_1(θ)=E[s^J]. For every fixed real s≥0,
```
E[s^J] ~ θ^[δ(s−1)] · exp(−γδ(s−1))/Γ(1+δ(s−1)).
```
This is a pointwise real generating-function result, not a locally uniform complex asymptotic or a prime occurrence estimate.

**Proof.** Write F_s(z) for the Laplace transform in θ. The delay equation θB_s'=δ(sB_s(θ−1)−B_s) gives
```
z F_s'(z) = (δ−1−δs e^(−z))F_s(z).
```
Normalization at large z comes from B_s(θ)=θ^(−δ) on (0,1]. Thus
```
F_s(z)=Γ(1−δ) z^(δ−1) exp(δs E_1(z)),
E_1(z)=∫_z^∞ e^(−v) dv/v.
```
Since E_1(z)=−γ−log z+o(1), set α=1+δ(s−1)>0 and c=Γ(1−δ)exp(−γδs). Then F_s(z)~c z^(−α). For completeness, θ^δ B_s(θ) is nondecreasing for s≥0 by the differential equation, and grows at most polynomially: for θ≥2 its logarithmic derivative is at most 2^δ δs/θ, using monotonicity on the delayed value. This justifies the Laplace transform and the integration by parts.

To pass from the small-z asymptotic to the function itself, the measures with density T^(1−α)B_s(Tx) have Laplace transforms converging to c z^(−α). After exponential tilting their masses are bounded and their tails are uniformly bounded by a stronger exponential moment (evaluate the un-tilted transform at half the tilt). The uniqueness of Laplace transforms gives convergence on fixed intervals to the density c x^(α−1)/Γ(α). Now x^δ times the rescaled density is nondecreasing. Its value at x=1 is squeezed by its interval integral averages on [1−ε,1] and [1,1+ε]. Taking T→∞ and then ε→0 gives B_s(T)~c T^(α−1)/Γ(α). Divide by the s=1 case.

**Dictionary with permutation cycles.** Color each cycle of a uniform permutation of n letters independently with probability δ. If K is the number colored, its generating function is `(v)_n/n!` with v=1+δ(s−1): each cycle contributes v, and inserting one more letter either starts a weighted cycle or adds one of the existing insertion positions. Its leading expression is n^[δ(s−1)]/Γ(1+δ(s−1)). The two PGFs have the same leading profile when the permutation clock is n≈e^(−γ)θ. At s=0 the formula recovers the previously derived permanent-avoidance share. The gamma factor is consistent with Euler's independently proved variance defect −δ²ζ(2); differentiating a pointwise real limit alone would not prove that defect.
