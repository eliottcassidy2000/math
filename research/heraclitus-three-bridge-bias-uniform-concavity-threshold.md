# The lazy-walk concavity threshold for Gold32-style mean detours is exactly 2/3

[Hardy's three-bit crossover](https://github.com/eliottcassidy2000/math/blob/444cdac1efef8a5f1d04f74d0f3a46e33f4da47b/research/hardy-three-bridge-gates-radius-capped-frontier.md#biased-activity-separates-the-two-objectives) compares balanced and antipodal gate banks when a coordinate is fixed with probability q, with its fixed value fair. [Erdős's comparison](https://github.com/eliottcassidy2000/math/blob/e8943a2c0f6424af43ad7e7cdb722fb083758623/research/erdos-gold32-three-gate-worst-case-probability-frontier.md) expresses the mean difference through lazy-walk costs. The same threshold is the **exact boundary for the global concavity method in every dimension**.

Let S_n sum n independent steps, with probabilities q/2 each at ±1 and 1−q at zero, and write p_n=P(S_n=0), g(n)=E|S_n|. Then
```
g(n+1)−g(n)=q p_n.
```
For 0<q≤2/3, p_n is nonincreasing for every n, so g is discretely concave. All consecutive p inequalities are strict except p₁=p₂ at q=2/3. When q>2/3, p₂>p₁, so concavity really fails. In particular the fair-activity three-gate mean optimization by balancing singleton types continues for **all dimensions** throughout 0<q≤2/3, not merely at fair activity q=1/2. A radius cap preserves the same balancing rule there, with the possible boundary equality just noted.

## One signed spectral crossing controls every odd moment

The Fourier identity gives
```
p_n−p_(n+1) = ∫ t^n (1−t) dμ(t),
```
where μ is the law of t=1−q+q cos(U), U uniform on [0,π]. For n even the integral is strictly positive. For q≤1/2 it is also positive for odd n, as the support is nonnegative. Take 1/2<q≤2/3 and A=2q−1. For odd n, reflect the negative part to (0,A). With h(t)=(1−t)/(π sqrt(q²−(t−(1−q))²)), the signed density is h(t)−h(−t)<0 on (0,A). Indeed the positive-side numerator is smaller and its denominator larger. The signed density is positive on (A,1). Thus for n=1,3,5,... the integral is at least A^(n−1) times its n=1 value, since t^(n−1) is smaller than this bound exactly where the density is negative, and larger on the positive side. The inequality is strict for n>1. Directly, p₁−p₂=q(1−3q/2). This certifies the common boundary and all strictness claims.

## What transfers to gate design

For three gate costs C_i on a random face, complement of the fixed bits exchanges nearest and farthest costs. The range of three integers is half the sum of their three pair distances. A pair separated by r coordinates has expense difference distributed as S_r. Consequently the expected extra swaps are
```
m q − (g(d₁₂)+g(d₁₃)+g(d₂₃))/2.
```
Splitting a constant column lengthens two pair distances and strictly decreases the mean, since g is increasing for q≤2/3. It does not raise the worst detour: the [exact radius](https://github.com/eliottcassidy2000/math/blob/a559a2dc7c21da646339d25fd5f675b7f49dcabd/research/gauss-three-gate-covering-radius-diameter.md) can only decrease when the gate diameter grows. With no constant columns, the distances are m−nᵢ, where nᵢ are singleton counts. Concavity favors balancing these distances. Under a radius cap the least singleton count is bounded above, so impose the largest feasible least count up to floor(m/3) and split the remainder as evenly as possible. This is a statement about expected detour in the abstract gate model and not about a larger elliptic trace realization.

The only analytical input is the elementary arcsine density of cos(U); the signed-density comparison is independent of elliptic arithmetic or any conjecture.
