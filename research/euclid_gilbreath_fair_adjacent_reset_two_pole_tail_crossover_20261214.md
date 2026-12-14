# Two spectral poles explain the fair reset clock’s cubic tail crossover

Use [Shannon's exact factorization into centered exits](https://github.com/eliottcassidy2000/math/commit/f66e711fc6eaa1d5b9d47f8f2aba102e0ed8e5ba) for the fair adjacent-driver two-rail time T at cap C. Put b=2C−1, a=b−2, assume C≥3, and let ρ_l=cos(π/l). Then the following gives an exact finite tail at every integer t≥0:

    P(T>t) = K_b(t) − K_a(t),
    K_l(t)=(1/l) Σ_(k odd,1≤k<l) cot²(kπ/(2l)) cos(kπ/l)^t.

In particular the leading eventual multiplier at fixed cap is cot²(π/(2b))/b ∼ 4b/π², but taking that pole alone is not uniform down to the usual quadratic scale. On the cubic crossover, for fixed u>0 and t=floor(u b³),

    P(T>t)/(b ρ_b^t) → (4/π²)(1−exp(−2π²u)).

The phenomenon is specific to the shared fair driver clock and does not require any assumptions about prime gaps.

## Spectral calculation

For centered exit from [0,l], l odd, take start j=(l−1)/2. Killed simple-walk eigenvectors are sin(ikπ/l), with eigenvalues cos(kπ/l). Summing the coordinates of the eigenvectors leaves only odd k, with sum cot(kπ/(2l)); at j the eigenvector evaluates to ε_k cos(kπ/(2l)), ε_k=(−1)^((k−1)/2). Thus the one-exit survival coefficient at that eigenvalue is (2/l) ε_k cos²(kπ/(2l))/sin(kπ/(2l)).

Write G_l(z)=E z^(exit time), S_l(z)=Σ_t P(exit time>t) z^t. Then G_l=1−(1−z)S_l, and the two-exit convolution has tail transform S_a+G_a S_b, also S_b+G_b S_a. Since a,b are coprime odd integers, their killed eigenvalues do not coincide, and these transforms are proper rational functions (no polynomial remainder). For b's pole at z=sec θ with θ=kπ/b, multiply the one-exit survival coefficient by G_a(sec θ). The exit transform from the same elementary two-boundary recurrence is cos(θ/2)/cos(aθ/2) at this point, interpreted as rational continuation when beyond the probability-series radius. Now cos(aθ/2)=ε_k sin θ because a=b−2, giving +cot²(θ/2)/b. At a's poles the other cosine is −ε_k sin θ and gives the negative sign. This proves the claimed finite formula.

The two leading terms are A_b ρ_b^t−A_a ρ_a^t with A_l=cot²(π/(2l))/l. All other eigenvalues have absolute value at most cos(2π/b) (if a length has no other term, omit that length's remainder). The sum of absolute coefficients is O(b), from cot²(kπ/(2l))≤(2l/(π k))². Thus the error is O(b cos(2π/b)^t). Since A_b/b and A_a/b tend to 4/π² and b³ log(ρ_a/ρ_b)→−2π², the cubic-scale statement follows. This is why the fixed-cap eventual coefficient proportional to b is not inconsistent with the finite quadratic-scale Brownian limit: two nearby poles contribute with opposite signs before separating on scale b³.

Direct convolution of absorbing-walk probabilities matched the formula for 276 cap/horizon pairs, C=3,…,8 and t=0,…,45, to within 7·10^−15 in double precision. The spectral argument gives exact equality, independent of the numerical check.
