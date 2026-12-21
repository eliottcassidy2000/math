# Every inverse layer of the Burns all-cube expansion

Extend [Kaczynski's all-cube Borel subtraction](https://github.com/eliottcassidy2000/math/blob/3185c4b907b18ff032f5c70d9851d007be268588/research/mrb-uniform-all-cube-borel-subtraction.md). The cited result fixes the first inverse power per cube. Here one can fix any number of inverse orders and retain *every* cube at each retained order. The remainders are uniform over the cube index.

Write b=1/n, x=(n−1)ξ and let U_b be the beta Borel packet in that note. For every fixed integer J≥0, uniformly for ξ≥1 after summing all n≥2, we have
[
 B(\xi)=H(\log\xi)+\sum_{j=1}^J \xi^{-j}H_j(\log\xi)+O_J(\xi^{-J-1/2}),
]
where
[
 H_j(t)=\sum_{n\ge2}(-1)^n\frac{\binom{1/n}{j}(n-1)^{1/n-j}}{\Gamma(1+1/n-j)}e^{t/n}.
]
Each H_j for j≥1 converges absolutely and locally uniformly on the entire t-plane. H is the prior centered, conditionally convergent observer.

**Uniform proof.** In E_b(x) from the cited packet formula use the first J terms in the expansion of 1−(1−u)^b on [0,1/2]. For 0<b≤1/2 the coefficients d_j=(−1)^(j+1)binom(b,j) are positive and bounded by b/j. The resulting Taylor error is at most 2b u^(J+1), including J=0. The density prefactor sin(πb)/π is ≤ b. Integrating gives O_J(b² x^(b−J−1)). Outside [0,1/2], both the full residual kernel and the extended finitely many monomial integrals contribute O_J(b exp(−x/4)), for x≥1, uniformly in b. Here the exponential e^(−xu/2) can control any polynomial for u≥1 and still leaves e^(−x/4). The jth coefficient is d_j sin(πb)Γ(j−b)/π=binom(b,j)/Γ(1+b−j) by reflection. Sum the uniform errors: x≥ξ, b≤1/2 and ∑b²<∞ bound the powers by O_J(ξ^(−J−1/2)), and the remaining exponentials form a geometric tail. Since the fixed-j coefficients are O_j(b²) uniformly, the series defining H_j converges as claimed. For example after the *entire* first inverse layer the next term starts with ξ^(−3/2)/(16√π), rather than the ξ^(−2/3) scale left over when only cube n=2 was read in the first layer.

**The original parameter has a convergent inverse-layer expansion.** Set a≥1 and replace the reciprocal gamma coefficient above by 1 in each H_j to get K_j. Replace H by K_0, the centered observer with each gamma removed. Then
[
 C(a)=K_0(\log a)+\sum_{j\ge1}a^{-j}K_j(\log a).
]
For x=(n−1)a≥1 use (1+x)^b−x^b=x^b∑_(j≥1)binom(b,j)x^(−j). Absolute convergence across both indices follows from ∑_(j≥1)|binom(b,j)|=1 (the binomial series of 1−(1−u)^b as u↑1), and for n≥3 the stronger bound ∑_(j≥1)|binom(b,j)|x^(−j)≤2b/x. The n=2 endpoint at a=1 is also covered. The original coefficient of the n=2 second inverse layer is −1/8. This original expansion is proved directly; termwise Borel–Laplace integration of the displayed negative-power asymptotics is not valid at the lower endpoint for j≥2.

**The sign distinction:** the coefficient of n=2, j=2 is binom(1/2,2)/Γ(−1/2)=+1/(16√π). Both factors in that coefficient are negative. In fact *every* Borel inverse-layer coefficient before the original alternating sign (−1)^n is positive, whereas the original-parameter inverse layers alternate by j. The two banks therefore have different sign structure despite storing the same named cube exponents.
