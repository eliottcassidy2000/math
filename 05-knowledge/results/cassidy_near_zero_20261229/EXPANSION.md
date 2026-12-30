# An unconditional cancellation estimate for the fourteen counts

**PROVED using the earlier sixth moment and band estimates.** For this result take every independent square-class tuple and impose no additional pair-distance cutoff. Average the common scale $c$ of [the fourteen tents](FOURTEEN.md) against any fixed smooth probability density supported in $(1/8,\lambda/8)$. This adds less than $0.05\%$ to the scale range. The entire test now uses
$$
                1/8<R|\Delta|<\lambda^{16}/8 .
$$
The equivalence in [the fourteen-count proof](FOURTEEN.md) persists. The averaged physical kernel $\Psi$ is still positive and bounded below on $[1/\lambda,2]$, and the same dilation inverse works. At $R=M$ the individual normalized counts have order $M^{39}$ and the signed combination is $O_\epsilon(M^\epsilon)$. The estimate below also reaches into the open interval, with a larger error there.

## The thirteen terms

Write $h$ for the averaged tent, $J_i$ for the corresponding count, and let
$$
   \mu_{2j}=\int x^{2j} h(x)\,dx,\qquad
   A_j(M)=\frac{(-1)^j(2\pi)^{2j}\mu_{2j}}{(2j)!}\,
       M^{j-79/2}\int t^{2j}\chi(t)B_M(t)\,dt .
$$
These coefficients are common to the fourteen counts. They retain the actual square-class deletion. Uniformly for $R\ge M$, $0\le i\le13$,
$$
 \boxed{\displaystyle
 \sqrt M J_i(R,M)=\frac{M^{40}}R\sum_{j=0}^{12}
       \frac{A_j(M)\lambda^{(2j+1)i}}{(R\sqrt M)^{2j}}
             +O_\epsilon\!\left(R^\epsilon (R/M)^{77}\right).}       \tag{1}
$$
For each $0\le j\le12$,
$$
 A_j(M)=\frac{(-1)^j(2\pi)^{2j}\mu_{2j}}{(2j)!}
                 \int v^{2j}|I(v)|^{160}\,dv
                 +O_\epsilon(M^{-1/2+\epsilon}),                   \tag{2}
$$
where $I$ is the continuum transform in (3) of [the preceding proof](FOURTEEN.md). The integral is strictly positive. The approximation in (2) is only for determining sizes. Substitution for $A_j(M)$ in (1) would generally exceed the error there.

For $P$ and $b_i$ defined in that proof, $P(\lambda^{2j+1})=0$ for every displayed term. We obtain
$$
          \sqrt M\left|\sum_{i=0}^{13}(-1)^i b_i J_i(R,M)\right|
                    \ll_\epsilon R^\epsilon (R/M)^{77}.              \tag{3}
$$
Thus at $R=M^{41/40}$, the scale of the [earlier artificial peak](../cassidy_concentration_20261229/FOURIER.md), one passes from individual terms of order $M^{1559/40}$ to a signed sum of size at most $O_\epsilon(M^{77/40+\epsilon})$. Even the thirteenth term of (1) has order $M^{95/40}$ there. The desired single-band allowance at that scale is only $M^{(41/40)\beta}$. Controlling the error remains necessary.

## Proof

Averaging the tent over $c$ gives a compactly supported smooth function away from zero. In logarithmic coordinates on the positive axis this is convolution with a smooth compactly supported function. Its Fourier transform is therefore Schwartz. With $h_i(u)=h(\lambda^{-i}u)$, Fourier inversion gives
$$
        \sqrt M J_i=\frac{\sqrt M}R\int \widehat h_i(t/R) B_M(t)\,dt .
$$
Evenness removes the Fourier sign. Split the integral with $\chi$ as in [the one-interval test](TENT.md).

On the part with $\chi$, expand the cosine through degree 24, using the integral of the absolute degree-26 term as a remainder bound. The remainder is $O(1)$ by exactly the origin estimate with $M^{27}/R^{27}$ in the fourteen-count argument. Since $\int x^{2j}h_i(x)\,dx=\lambda^{(2j+1)i}\mu_{2j}$, the first thirteen terms are those of (1).

To obtain (2), use [the spectral deletion estimate without extra forbidden pairs](../cassidy_same_shells_20261229/SQUARES.md#overlaps-of-the-restrictions). For each $1\le l\le159$, a term $M^{-l/4+\epsilon}|S_M(t)|^{160-l}$ in the pointwise error costs $O_\epsilon(M^{-l/2+\epsilon})$ after integration against $M^{j-79/2}|t|^{2j}\chi(t)$. Indeed substitute (3) of the preceding proof and rescale $v=t\sqrt M$. The $l=160$ term is $O_\epsilon(M^{j-159/2+\epsilon})$ after integration. Rapid decay of $I$ permits removal of $\chi(v/\sqrt M)$ in the main integral. This proves (2).

On the part with $1-\chi$, use (4) and (5) of the one-interval test through $|t|\le M$. This costs $O_\epsilon(R^\epsilon)$ with the normalization. For $T\le|t|\le2T$, $T\ge M$, the [sixth moment and physical band bound](../cassidy_same_shells_20261229/BANDS.md#more-of-the-160th-moment-is-controlled) give
$$
       \sqrt M\int_{T\le |t|\le2T}|S_M(t)|^{160}dt
               \ll_\epsilon T^{1+\epsilon}(T/M)^{77}.
$$
Here the other 154 powers use $|S_M(t)|\ll_\epsilon T^\epsilon(T/M)^{1/2}$. The same estimate holds with $|B_M(t)|$ by the pointwise comparison. Now sum over dyadic $T$ with factor $R^{-1}(1+T/R)^{-100}$ from the Schwartz transform. This gives the error in (1).

The estimate uses the actual arithmetic of $r_2$ in the physical band bound. The fourteen-term cancellation by itself is algebraic and cannot control that bound for arbitrary coefficients. The factor $(R/M)^{77}$ in (3) is inherited from the earlier pointwise estimate. This calculation locates the required improvement in the size of the remainder.
