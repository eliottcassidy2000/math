# A version of the middle-band test using only angular returns

**PROVED reduction.** Combine the [mixed estimate](MIXED.md) with the concurrent [adaptive returns](../../../research/torus-hardy-exceptions.md) and [coefficient recovery](../../../research/torus-hardy-recovery.md), commits `ce576191ed` and `1f170351fb`. The arithmetic coefficients are needed only in a quadratic weight. All higher powers can be put on local averages of sampled disk errors.

Use the notation $F,S_M,\Phi,R,q,\delta_0$ of the mixed estimate. Take the union of the adaptive return sets on the consecutive dyadic index blocks intersecting $R/4\le t_j\le4R$, where $t_j=(\delta j)^{2/3}$. Each selected root passes both angular tests for every depth required by its block. Use sites within this interval, with gaps $R^{-1/2+o(1)}$ or less including endpoints. Indeed the adaptive rule guarantees a hit in each window of $R^{o(1)}$ successive indices, and the change in radius per index is $O(R^{-1/2})$. A partial window at either end only changes the constant.

Put $F_0$ equal on $[R/4,4R]$ to the nearest selected value of $F$, with ties settled toward the left, and zero elsewhere. For each $M$ in the middle range (2) of the mixed test form a maximal subset $\mathcal T_M$ of the retained sites in $[R/2,3R]$ separated by at least
$$
                        \lambda=(\sqrt M\log R)^{-1}.
$$
This has size $O(R\sqrt M\log R)$. Define
$$
       D_M^0(t)=2\pi e(3/8)\int_{\mathbb R}\sqrt M\,
                     \Phi(\sqrt M(t-u))F_0(u)\,du .
$$
The integral is just a linear combination of the retained values with weights given by integrals over intervals. For each fixed $q$ and $M$ in (2), the full adaptive mesh is $o(\lambda)$, because $\sqrt M<R^{1/2-\delta_0/(q-1)}$.

**Criterion.** Hardy is equivalent to
$$
 \boxed{\displaystyle
  \sum_{t\in\mathcal T_M}|S_M(t)|^2 |D_M^0(t)|^{2q-2}\ll_q R^{1+2\delta}} \tag{1}
$$
on the middle range for an unbounded subsequence of angular orders. Any such maximal subsets work. To obtain $S_M$ from return data if desired, apply [the recovery formula](../../../research/torus-hardy-recovery.md#one-coefficient-at-a-time) at a single larger dyadic index block of radius comparable to $R^4$. Its range through $(R^4)^{1/3-\epsilon}$ for $\epsilon<1/12$ eventually includes all $m\le2R$. The recovery uses the signed four-dilation reading there. The nearby $F_0$ uses the raw centered disk reading at the selected radii. The criterion with the actual coefficients needs only the nearby data.

**Necessity.** The sampled second moment of $S_M$ is $O_\epsilon(R^{1+\epsilon})$. Apply the interval inequality in [the integer construction](INTEGER.md#1-scales-and-sample-selection) on disjoint intervals of length $\lambda$, with the multiplier $\lambda^{-1}$ on the integral of $|S_M|^2+\lambda^2|S'_M|^2$. Equation (4) of the mixed proof applies with a slightly wider weight and also to the scaled derivative since its coefficients grow by a bounded factor. The resulting logarithm is harmless. Under Hardy, $F_0$ and then $D_M^0$ are bounded by $O_\epsilon(R^\epsilon)$. Take $\epsilon$ sufficiently small for each $q$.

**Sufficiency.** On the comparable interval, two radii within $R^{-1/2+o(1)}$ have squared radii differing by $O(R^{1/2+o(1)})$. Each integer squared radius costs $O(R^{o(1)})$ points by the divisor bound. The area term and the change of normalization also fit, using $P(t^2)=O(t)$. Thus $F-F_0=O(R^{o(1)})$ on $[R/4,4R]$. By rapid decay and (3) of the mixed proof,
$$
                 D_M^0(t)=S_M(t)+O(R^{o(1)})\qquad (R/2\le t\le3R).
$$
At any net site where $|S_M|$ exceeds twice this error, a single term of (1) bounds $|S_M|^{2q}$ up to a fixed factor. At the others it is already subpower. Hence on the net $|S_M|\ll_q R^{(1+2\delta)/(2q)}$.

To pass to all $R\le t\le2R$, the reproducing kernel used in the mixed proof has derivative of $L^1$ norm $O(\sqrt M)$ and rapidly decreasing tails beyond $\sqrt R$ in physical distance. Put $I_j=[R-j\,2\sqrt R,2R+j\,2\sqrt R]$, $0\le j\le\lceil\log R\rceil$. These intervals stay inside $[R/2,3R]$ for large $R$. Every point in $I_j$ is within $2\lambda$ of a net site. The derivative bound on that segment using $I_{j+1}$ and the trivial global $O_\epsilon(R^{1/4+\epsilon})$ supremum on the tail gives
$$
 \sup_{I_j}|S_M|\le\max_{\mathcal T_M}|S_M|
              +\frac{C'}{\log R}\sup_{I_{j+1}}|S_M|+O(R^{-2}).
$$
Iterating through $\lceil\log R\rceil$ steps absorbs the terminal bound. The other bands are covered by (5) and the sampling argument of the mixed proof. Sum the bands and let the fixed order increase, as there. This proves the criterion.

The open step is controlling the high powers on the left of (1) when the quadratic weight from the distant block and the local physical readings are both large. The recovery formula itself is an identity for the coefficients, not an upper bound for this overlap.
