# Round the marked phase product: deeper logarithmic Gilbreath collars

The [logarithmic sign collar](https://github.com/eliottcassidy2000/math/blob/a9ebfc34dfb01a7faf58a0c796744e0570efe537/research/gilbreath-fixed-depth-sign-collars-sharp-leading-height.md) preserves the first $\lfloor c\log_2 m\rfloor$ strict comparison layers of two integer rows with the rank-one Pascal perturbation, at height $(1+o(1))2^{m+2}$, for $c<1/10$. Rounding the entire phase product rather than the common multiplier improves this to **every $c<1/8$**. The cost of maintaining slow variation and the cost of dominating the Pascal gradient no longer pay the same phase-amplitude factor.

Use the phase word $v_i$ from the linked proof, with adjacent comparisons nonzero through depth $r-1$, also at the marked left boundary. It has positive integer entries bounded by $V=O(r^2 2^r)$, even positions higher than odd positions, and comparison margins at least one. Let $a_i=\binom{m+1}{i}$ as there. Define
$$
D_i=1+\sum_j e^{-|i-j|/H}|a_{j+1}-a_j|
       +\sum_{j=0}^{r+2}e^{-|i-j|/H}a_j,
\qquad
H=2^{r+10}V(r+2),
\qquad
\lambda=2^{r+10}(r+2),
$$
with both sums restricted to available indices. Instead of rounding $\lambda D_i$ and multiplying by $v_i$, use the **single rounded product** $P_i=2\lceil\lambda D_i v_i/2\rceil$. The gaps of the two rows after the common initial gap 1 are $2a_i+P_i$ and $2a_i+2(-1)^i a_i+P_i$. They are positive and even, with the prescribed perturbation; its sum is zero.

Freeze a window at an index $k$ of that window, using the phase pulse $\lambda D_k v_i$. Its comparison margin is at least $\lambda D_k$. The omitted rounding costs less than 2 in the sup norm of the inputs, *independent of $V$*. Envelope variation costs at most $2Vr\lambda D_k/H$ since $|i-k|\le r+1$ (or use $r+2$ in this bound). Pascal variation costs at most $8(r+2)D_k$: telescope adjacent coefficients, each controlled by the local envelope and $e^{(r+2)/H}<2$. The same bound covers windows at the pinned gap 1, using the zero boundary phase and the boundary term in $D_k$. Multiplying these errors by the comparison's Lipschitz constant at most $2^r$ keeps their total below half the unit margin $\lambda D_k$. The frozen interior comparison identity is unchanged: the two first difference rows differ by the constant $4a_k$. So all selected comparison signs agree.

Finally sum the rounded products. Geometric summation of the envelope costs $O(H)$, and rounding contributes $O(m)$:
$$
\sum P_i=O\!\left(\lambda V H\left[M+\sum_{j\le r+2}a_j\right]+\lambda V m+m\right),
\qquad M=\binom{m+1}{\lfloor(m+1)/2\rfloor}.
$$
Here $\lambda V H$ is a polynomial in $r$ times $16^r$, compared with $32^r$ in the original envelope. With $r=\lfloor c\log_2 m\rfloor$, $16^r M=o(2^m)$ when $c<1/8$; the boundary term grows only as $\exp(O((\log m)^2))$ including the prefactor. This proves the claim with the same leading lower bound from the first layer. No apex condition or primality is imposed.
