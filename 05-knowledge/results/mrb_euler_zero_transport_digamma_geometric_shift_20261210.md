# Two scales of zero transport in the MRB Euler transform

Use the [two-saddle and differentiated error estimates](https://github.com/eliottcassidy2000/math/blob/35efa0b7caa44f66c042ebafa67d1d9a9c221f41/05-knowledge/results/mrb_euler_complex_saddle_sign_changes_20261210.md). The zeros here are of those specified real interpolations, not a new interpolation or an assertion about equality to zero at integer indices. Two effects have different scales:

* For fixed starting shifts b,c>0, match consecutive large zeros in the same cosine phase window. If K_{b,n},K_{c,n} are the Newton difference zeros, then K_{c,n}/K_{b,n} tends to exp(ψ(c)−ψ(b)), where ψ=Γ'/Γ. The same ratio holds for Euler-tail zeros. In particular b=1,c=2 give ratio e.
* For fixed b, if K_{b,n}^E is the Euler-tail zero paired with the Newton zero K_{b,n}, then K_{b,n}^E=K_{b,n}−2+o(1). The constant is the mean of the positive-index geometric averaging kernel, with the indexing of the linked Euler tail.

Neither statement implies irrationality of the MRB constant.

## Pair the integrals before estimating their difference

Write T=log K, use the same saddle s_T=x_T+i y_T, and put
\[
 C(T)=e^{\Psi_T(s_T)}/\sqrt{\Psi_T''(s_T)},\quad
 B_b(T)=e^{bT}a_b(e^T)/\Gamma(b),\quad G_b(s)=\Gamma(b-s)/\Gamma(b).
\]
The two leading formulas of the earlier note apply with C_b=G_b(s_T)C. For Δ=ψ(c)−ψ(b), expansion at s=0 gives G_c(s)−G_b(s)=−Δs+O_{b,c}(|s|²). Subtract the two *normalized Rice integrals on the same line before estimating*. On the saddle windows the gamma-ratio replacement makes the resulting amplitude precisely this difference, up to O_{b,c}(e^{-T}). In particular it is O(y_T), and its variation across the upper window is O(h), with the conjugate statement below. The common phase error and the Gaussian loss from the earlier proof therefore cost O(ε_T y_T |C|); the additional relative amplitude variation is O((h/y_T)√log T)=O(ε_T). The off-window integrals from either shift remain exponentially small relative even to y_T|C|. Consequently
\[
 B_c(T)-B_b(T)=-\Delta\sqrt{2/\pi}\Re(s_T C(T))
                    +O_{b,c}((\epsilon_T+y_T)y_T|C(T)|).
\]
This paired error is essential: the separate O(ε_T|C|) bounds would be too large to locate a shift of constant size in T.

The earlier derivative formula implies B_c'(T)=√(2/π) Re(s_TC(T))+o(y_T|C(T)|). On bounded T-intervals the leading derivative changes by o(y_T|C|), since s_T'=O(y_T/T) and C'/C=s_T+O(1/T). Thus
\[
 B_c(T+\Delta)-B_b(T)=o(y_T|C(T)|).
\]
At a large zero of B_b, the common phase is within o(1) of a cosine zero and the derivative has magnitude asymptotic to √(2/π)y_T|C| throughout any fixed-length window about that point. The unique zero of B_c in the matched phase window is therefore shifted in T by Δ+o(1). The shift b=1 to c=2 uses [Γ(z+1)=zΓ(z)](https://dlmf.nist.gov/5.5), so Δ=1.

## The Euler tail moves the root by two in the original index

Now fix b and use the unnormalized A_b(T)=e^{bT}a_b(e^T). Let K_0 be a large Newton zero and T_0=log K_0. The normalized Euler-tail interpolation in the earlier note is
\[
 W_b(\log K)=\sum_{j\ge1}2^{-j}(K/(K+j))^b A_b(\log(K+j)).
\]
For each bounded real d and 1≤j≤T_0² the earlier derivative estimate, applied at arguments within O(T_0²/K_0) of T_0, gives
\[
 A_b(\log(K_0+d+j))=\frac{A_b'(T_0)}{K_0}(d+j)
         +o\!\left(\frac{|A_b'(T_0)|}{K_0}(|d|+j)\right)
\]
uniformly. Indeed A_b'(T_0) has magnitude asymptotic to √(2/π)y_{T_0}|C_b(T_0)| and the derivative changes by relative o(1) uniformly on that shrinking interval. The prefactor (K/(K+j))^b is 1+o(1) uniformly there. The remaining j-tail is negligible even on the scale |A_b'|/K_0: the earlier fixed-line bounds give polynomial growth in K+j, and 2^{−T_0²} dominates every power of K_0. Summing and using Σ2^{−j}=1 and Σ j2^{−j}=2 gives
\[
 W_b(\log(K_0+d))=\frac{A_b'(T_0)}{K_0}(d+2+o(1)).
\]
Test d=−2±η for each fixed η>0. Opposite signs and the unique crossing in the phase window give K_{b,n}^E=K_{b,n}−2+o(1). In particular converting from Newton zeros to Euler-tail zeros does not disturb the shift-ratio law across b and c.
