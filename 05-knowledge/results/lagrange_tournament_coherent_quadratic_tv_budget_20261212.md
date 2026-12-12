# The best coherent tournament approximation to the interior-zero law

**Proved.** Let μ have density f(x)=3(1−2x)² on [0,1]. In the single uniform transitive-tournament model with L named auxiliary vertices and a deterministic rule that commutes pointwise with deleting active vertices, the least total-variation error in the shared-thinning law is Θ(L^(−3/2)). Equivalently, the auxiliary budget for uniform error ε over *all* finite active charts is Θ(ε^(−2/3)). Three auxiliaries give the law exactly if the deletion constraint is removed, and no finite bank gives it exactly under coherence. This quantifies the distinction in [Nemenyi’s signed-beta dictionary](https://github.com/eliottcassidy2000/math/commit/75b0e7ab1ae856790c089fff71bd412ff78f470a) and complements [the exponential exact budget for strictly positive perturbations](https://github.com/eliottcassidy2000/math/commit/82c25d387c3196ab0bdc3222704b97a31781f528).

## Upper bound: clip only the missing middle coefficients

By deletion coherence, the interior density is a nonnegative combination of the normalized Bernstein basis with n=L−1 and densities (n+1) B_(j,n); endpoint atoms are allowed. Mix weights must be integer multiples of 1/L!, since they count permutations of the auxiliary names. Conversely any such probability mixture is realized by assigning auxiliary permutations to gap counts, then retaining those gaps consistently at every size.

For n≥2 the signed Bernstein coefficients of f in the ordinary B_(j,n) basis are
$$
b_j=\frac{3[(2j-n)^2-n]}{n(n-1)} .
$$
Orthogonality is not needed: this follows from the degree-two binomial factorial moments. Negative coefficients occur only for |2j−n|<√n, with size O(1/n), and each basis term integrates to 1/(n+1). Their total absolute mass
$$
M_n=\frac{1}{n+1}\sum_j(-b_j)_+
$$
is asymptotic to 2 n^(−3/2), by the Riemann sum for (1−u²) on [−1,1] with grid step 2/√n. Clip the negative coefficients, then renormalize the positive mass 1+M_n to 1. The resulting probability differs in TV by at most M_n (the changed positive mass and the removed negative mass are each M_n). Round the normalized mixture weights to multiples of 1/L!: round each down, then distribute the remaining numerator units among distinct indices. The additional TV is at most L/L!, negligible. This gives an algorithm for a deterministic coherent bank and limsup L^(3/2) error at most 2.

## Lower bound: a local log-convexity test in the correct coordinate

For any coherent law with interior density q, change variables to logit y=log(x/(1−x)) and write x=x(y). With nonnegative coefficients,
$$
q(x(y))x'(y)\,(2\cosh(y/2))^{n+2}
$$
is a sum of nonnegative multiples of e^((j−n/2)y). Such a sum is log-convex by Cauchy–Schwarz (allow the identically zero case). Rescale y=s/√L and discard the constant factor 2^(n+2). For a density q define the normalized local observable
$$
Q_L(s)=L q(x(s/\sqrt L))x'(s/\sqrt L)\cosh(s/(2\sqrt L))^{L+1}.
$$
It remains a nonnegative exponential sum in s. Averaging Q_L over fixed-width intervals centered at s preserves this property, simply multiplying each exponential coefficient by a positive constant.

On bounded s-intervals the target observable F_L formed from f converges uniformly to
$$
F_\infty(s)=\tfrac{3}{16}s^2 e^{s^2/8},
$$
by the Taylor expansions of the logit inverse and log cosh at zero. At the equally spaced centers a,2a,3a with a=1/4, the ratio F_∞(2a)²/[F_∞(a)F_∞(3a)] is (16/9)e^(−a²/4)>1. Choose one fixed small half-width h so the same strict inequality holds for the three window averages of F_∞. Then for large L the averages of F_L keep a fixed positive distance from the closed cone of nonnegative triples satisfying middle²≤left·right. The averages of Q_L belong to that cone.

On the compact window union cosh(s/(2√L))^(L+1) is bounded uniformly in L. After changing variables back, each difference of averages is bounded in absolute value by C_h L^(3/2) ∫₀¹ |f−q|dx. That integral is at most twice the total-variation distance even if the competitor has endpoint atoms. The fixed positive separation thus gives TV≥c L^(−3/2). It is an obstruction for all nonnegative beta mixtures, even with real weights, so the factorial grid cannot evade it.

## Why mixing-law TV really is the uniform finite-chart error

At each active size, drawing the shared parameter then the Bernoulli family is a common Markov kernel, so output TV is at most mixing-law TV. Conversely the survivor proportion at size N converges to the sampled parameter in probability conditionally on that parameter, and therefore weakly to its mixing law. Test those proportions with any continuous [0,1]-valued function. The differences converge to the corresponding mixing-law difference; the supremum over such continuous tests is TV by regularity on [0,1]. Hence the supremum finite-size error is exactly mixing-law TV. This does not claim the same budget for matching only a fixed finite list of sizes.
