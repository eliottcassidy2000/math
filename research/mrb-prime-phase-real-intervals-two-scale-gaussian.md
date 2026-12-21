# MRB prime phase limits have real intervals and a two-scale Gaussian tail

Extend [the all-prime nonlinear phase-bank theorem](https://github.com/eliottcassidy2000/math/blob/4de7a25883c64a76f678e6117d096eac98f5b77d/research/mrb-all-prime-phase-bank-nonlinear-gaussian-tail.md) and [Shannon's coherent Galois-bank and vertical support theorem](https://github.com/eliottcassidy2000/math/blob/b4adc4c9242def8b1f58862dabe0aaab942461f0/research/shannon-mrb-coherent-galois-phase-vertical-support.md). The attached Long Gaussian homogenization paper is relevant because phase labels can retain a nonzero correlation after separate Gaussian marginal limits. Here the correlation is exact in the limit and calculated from the real arithmetic prime weights.

Use θ_2=0 and θ_p=±T, T>0 fixed (T=4π gives the coherent Kummer sign masks of Shannon). Define complex twisted difference D via the convergent prime linear sum plus the uniformly continuous residual R on the full compact sign bank. Its real part F=Re R exists for *every* sign mask, even those with no convergent imaginary part. The linear imaginary divergence is irrelevant to F.

## 1. The real flip law at each large prime

Fix all marks except a large odd prime p, and compare θ_p=+T against −T. The real change is exactly

    Δ_p F = −2 sum_(m>=1)(−1)^m g_(pm)
         sin(A_m/(pm)) sin(T(1+v_p(m))/(pm)),
    A_m=sum_(q!=p) θ_q v_q(m).

As p→infty, uniformly over all other marks,

    p² Δ_p F = 2T η(2) S + o(1),
    S=sum_(q odd,q!=p) θ_q/(q²−1).

For proof, after multiplying by p² the summands are dominated by O_T((log(m+1))²/m²), uniformly in p and the marks; on any finite m range with p larger than it, v_p(m)=0, and Taylor expansion is uniform. The limit of the truncated sum is −2T sum (-1)^m A_m/m². Expanding valuations gives sum_(m>=1)(−1)^m v_q(m)/m²=−η(2)/(q²−1) for odd q; exchanging absolutely convergent sums is legitimate. The same argument works uniformly for marks in [−T,T] including zero.

The global weighted mark S has a sharp separation for every full ±T bank. The contribution of q=3 has magnitude T/8; the sum over all odd integers n>=5 of 1/(n²−1) is exactly 1/8, by telescoping. The prime sum omits n=9, so the remaining contribution has magnitude at most T(1/8−1/80). Even if the coordinate p is omitted, for p>3 we have |S|>=T/80 and its sign is that of θ_3. Thus, for every sufficiently large p, the real flip has the same sign as θ_3 and magnitude between c_T/p² and C_T/p² uniformly over the entire sign bank.

## 2. The real support is a finite union of nondegenerate compact intervals

Choose a large finite prime prefix after which the preceding uniform monotone flip bound holds. With the prefix fixed, reverse the order of the signs if needed so subsequent flips increase F. The minimum and maximum on any cylinder are obtained by all lower and all upper tail signs, by continuity and monotonicity.

The two child cylinders obtained by choosing the next prime sign have overlapping range hulls once the prime is sufficiently large. The change due to that one sign is at most C_T/p², whereas moving all later signs from lower to upper changes the value by at least c_T sum_(q>p, q prime) q^-2. The latter is asymptotic to c_T/(p log p) by the prime number theorem and eventually exceeds C_T/p². Enlarge the prefix uniformly to ensure this at all later nodes. Then any point between the cylinder's minimum and maximum lies in a child range hull. Choose such a child recursively; the nested compact cylinders have a unique sign mask in their intersection, and continuity forces its value to be the chosen point.

Thus each of the finitely many prefix cylinders maps to a closed interval, with strictly positive length because tail flips are nonzero. Their union is exactly the compact real image K in Shannon's theorem (translate by C if using the full conjugate-sequence limit rather than D). Consequently K is a finite union of nondegenerate intervals, not an arbitrary compact fractal. Together with Shannon's vertical steering result, the support of the convergent coherent phase limits is a finite union of closed vertical strips. The endpoints or the number of merged strips are not determined here.

## 3. Two distinct Gaussian scales and their exact correlation

Now condition on all signs up to P and take the remaining signs independently fair. Set

    S_P=sum_(3<=q<=P, q prime) θ_q/(q²−1),
    σ_1²=sum_(p>P) p^-2 ~ 1/(P log P),
    σ_2²=sum_(p>P) p^-4 ~ 1/(3P³ log P).

The same dominance bound gives |S_P|>=T/80 for every prefix containing 3. Let Δ be the random complex tail difference between the full sign bank and the prefix bank with zero tail marks. Center each of Re Δ, Im Δ conditionally on this prefix.

The nonlinear mixed effect among distinct tail primes has deterministic sup norm O_T((sum_(p>P) p^-2)²)=O_T(1/(P² log² P)), by integrating the mixed second derivative bound from the previous all-prime theorem. For detail, telescope the addition of tail phases and replace each addition by its effect with every preceding tail phase zero; the error is bounded by the sum of all pairwise integrated mixed derivatives, then pass to the infinite bank. This uniform bound is o(σ_2). The imaginary linear terms converge in L² and their centered sum is unaffected by this telescoping.

For a single tail p, its real centered contribution equals ε_p times half the flip coefficient with zero other tail phases, hence

    real coefficient = T η(2) S_P / p² + o(p^-2),

uniformly in prefixes. Its imaginary centered coefficient is

    imaginary coefficient = −T log2/(p−1) + O_T(log p/p²),

by the exact prime linear drift and the first derivative residual bound. All single-prime even contributions are absorbed in the conditional mean; this is essential because that mean can exceed the smaller real fluctuation scale.

Define the two normalized centered components

    X_P = (Im Δ−E[Im Δ | prefix])/(-T log2 σ_1),
    Y_P = (Re Δ−E[Re Δ | prefix])/(T η(2) S_P σ_2).

Uniformly over prefixes, these differ in L² by o(1) from the same-sign weighted sums Σ ε_p/(p σ_1) and Σ ε_p/(p² σ_2). The replacement of p−1 by p has negligible normalized variance, as does the logarithmic residual in the imaginary coefficient; the uniform small relative real coefficient error has negligible normalized variance. The maximum normalized individual weights are O(sqrt(log P/P)), so the independent triangular-array central limit theorem applies to every linear combination. Their cross covariance is

    sum_(p>P) p^-3 / (σ_1 σ_2) -> sqrt(3)/2,

because the numerator is asymptotic to 1/(2P² log P). Hence

    (X_P,Y_P) -> N(0, [[1,sqrt(3)/2],[sqrt(3)/2,1]]).

This matrix has determinant 1/4. In particular a normalized second leg splits into a shared sqrt(3)/2 component and an independent residual of standard deviation 1/2: a literal Gaussian Pythagorean geometry with no arbitrary choice of ratio. The result concerns conditional weak convergence (uniform over all marked prefixes), not total variation or a Gaussian theorem about the untwisted MRB number. It gives both scales and their correlation that an average of separately normalized prime channels would miss.

## Scope

The coherent automorphism construction and support of conjugate-sequence limits do not imply the automorphisms extend continuously to the real MRB limit. Such continuity would indeed be incompatible with a rational C and nontrivial transport, but it is not established here. We sharpen the structure of those limits and the necessary arithmetic bridge, not the rationality result itself.
