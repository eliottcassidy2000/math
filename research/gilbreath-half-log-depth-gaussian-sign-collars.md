# Gaussian envelope: almost half-logarithmic Gilbreath sign depth

The [period-six phase collar](https://github.com/eliottcassidy2000/math/blob/ec4abec6169d1d1ddb4803b7b4716622df98e5ae/research/gilbreath-period-six-euclidean-clock-quarter-log-depth.md) reaches $c\log_2 m$ matching strict sign layers for $c<1/4$ at height $(1+o(1))2^{m+2}$. A smooth envelope of the binomial gradient, rather than a convolution that spreads every gradient's full mass, gives the **same height for every $c<1/2$**. This is the rank-one Pascal-packet model over integers; no apex or primality claim is made.

Set $N=m+1$, $M=\max_i\binom Ni$, and $a_i=\binom Ni$, for $0\le i\le N$. With $x=i-N/2$, absolute constants $C,b>0$ give
$$
|a_{i+1}-a_i|\le \frac{CM}{\sqrt N}\exp(-b x^2/N).
$$
For a direct derivation, neighboring binomial ratios, multiplied from the peak out, give $a_i\le C_0 M\exp(-b_0 x^2/N)$ (use $\log(1-u)\le-u$ and reflect). Pascal writes $a_{i+1}-a_i=L_i+L_{i+1}$ with $L_j=(1-2j/N)a_j$, as in the [exact phase split](https://github.com/eliottcassidy2000/math/blob/7bc73c46e22d34e83715cda25c3f6c8c51654877/research/gilbreath-first-comparison-exponential-alternating-remainder.md). Absorb $(|x|+1)/\sqrt N$ into a slightly wider Gaussian. This also bounds a gradient at its other endpoint after decreasing $b$ and increasing $C$.

Use $g(u)=u^2/N$ for $0\le u\le\sqrt N$ and $g(u)=2u/\sqrt N-1$ thereafter. It is Lipschitz with constant $2/\sqrt N$, and $g(u)\le u^2/N$. The envelope
$$
E_i=CM N^{-1/2}\exp[-b g(|i-N/2|)]
$$
dominates the adjacent gradients, is log-Lipschitz with constant $2b/\sqrt N$, and has $\sum_iE_i=O(M)$ by summing its exponential tails. All of these bounds hold simultaneously, including in the far tails.

For $r=\lfloor c\log_2 m\rfloor$ reuse the explicit period-six word $v_i$ of the linked proof, with $V=\max v_i=O(r+1)$ and unit strict-sign margins through the requested depth, also at the marked left boundary $v_{-1}=0$. Define
$$
H=\sqrt N,\quad
A=1+\sum_{j=0}^{\min(N,r+2)}a_j,\quad
D_i=1+E_i+A\exp(-i/H),\quad
\lambda=2^{r+12}(r+2).
$$
The last term is for windows containing the common initial gap $1$. The sum of positive log-Lipschitz functions obeys the largest of their log-Lipschitz constants, so $D_i$ too varies by at most $\exp(O(|i-k|/\sqrt N))$ between sites. Its total cost is $O(N+M+A\sqrt N)$. In particular we have slow variation on the natural binomial scale without multiplying the central gradient mass by the smoothing length.

As in the earlier construction use $P_i=2+2\lceil\lambda D_i v_i/2\rceil$ and gaps $2a_i+P_i$, $2a_i+2(-1)^i a_i+P_i$. Freeze each comparison window at any one of its ordinary gap indices $k$. In an interior window the two frozen first absolute-difference rows differ by the constant $4a_k$; first signs agree and all later frozen signs have margin at least $\lambda D_k$. For windows meeting the pinned gap 1 instead use the frozen scaled word $\lambda D_k v$ with left entry zero: $A\exp(-k/H)$ bounds the discarded boundary Pascal values within a factor $2$ for large $m$. These are exactly the two freezing checks in the period-six proof.

The sup-norm perturbations relative to that freeze are: less than $4$ from rounding and positivity, $O((r+2)D_k)$ from Pascal variation (with a constant at most 8 for large $m$ by the envelope bound), and $O(\lambda D_k V(r+2)/\sqrt N)$ from envelope drift. A comparison of the required depth amplifies these by at most $2^r$. The first two are within a small fixed fraction of $\lambda D_k$ by the chosen constant, and the last is $o(\lambda D_k)$ because $2^r V(r+2)/\sqrt N\to0$ for $c<1/2$. Both triangles retain the same strict comparison signs.

Finally,
$$
\sum_i P_i = O(N+\lambda V[N+M+A\sqrt N]).
$$
Here $A=\exp(O((\log m)^2))$, while $\lambda V M=o(2^m)$ for $c<1/2$. The unperturbed gap sum is $2\sum_i a_i=2^{m+2}$. The earlier first-layer lower bound supplies the matching leading constant. The proof uses one common geometric phase but budgets boundary and central Pascal mass separately. It does not yet control the full comparison depth.
