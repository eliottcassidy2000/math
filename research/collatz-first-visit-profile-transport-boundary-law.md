# A single phase test, transport distance, and the thin boundary of first-visit profiles

Use the [pinned profile theorem and mean criterion](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L1080-L1228) as premises for the dynamics. The estimates below are independent measure identities. Write $\lambda=\log 2$, $J=P\lambda$ for the fixed positive clock period $P$, and use unnormalized Lebesgue norms over one period. If $U$ is the normalized visitor mark, put $T=-\log_2 U\ge0$, $\nu=\mathcal L(T\bmod P)$, and
$$f(z)=\frac{J}{2^P-1}\,2^{[z]_P},\qquad \Omega=f*\nu.$$
This concerns the physical first-visit law, not the stationary distribution of a fair random forward affine word.

## One clock and one coefficient

As distributions on the circle, $(\lambda-\partial_z)f=J\delta_0$. Thus $\nu$ is recovered from $\Omega$, but the full unwrapped mark need not be. For any two phase probabilities and their corresponding profiles,
$$\frac{J}{1+\lambda P/4}W_1(\nu,\nu')\le\|\Omega-\Omega'\|_1\le2J W_1(\nu,\nu'),$$
where $W_1$ uses shortest circular distance. Indeed pair the distribution identity with any 1-Lipschitz test, shifted by its midrange so its absolute value is at most $P/4$, and use transport duality (smooth by convolution if needed). Conversely the total variation of $f$ as a function is $2J$, so translate and average over a coupling. The upper constant is sharp by two nearby point masses: the jump contributes $J$ per unit displacement and smooth variation contributes another $J$.

For **any one fixed nonzero integer** $l$, with $\omega=2\pi l/P$ and Fourier averages divided by $P$,
$$\frac{\widehat\Omega(l)}{\widehat f(l)}=\mathbb E e^{-i\omega T},\qquad \widehat f(l)=\frac{\lambda}{\lambda-i\omega}.$$
On the source's subsequential limit and non-atomicity premises, absence of escape is equivalent to the modulus of this one ratio tending to 1 as targets tend to infinity. Necessity is immediate by weak convergence. Conversely along an escaping ray the limit mark is nonatomic. The phase character cannot be constant almost surely, since a fiber is countable in the unwrapped variable, hence its expectation has modulus strictly below 1. Without those premises this test fails: two point masses spaced one period apart have identical profiles. This does not exclude extra cycles.

## Exact boundary asymptotics

Suppose $0\le T\le\epsilon<P$ a.s., $\epsilon\to0$, with nonzero mean. This is exactly the shrinking-support case in the source. Then
$$\|\Omega-f\|_1\sim 2P(1-\mathbb E U)\sim 2J\,\mathbb ET.$$
Indeed on $[\epsilon,P)$, $\Omega=f\,\mathbb EU$. Equal profile integrals force the full norm to be at least twice this exterior deficit, $(2P-O_P(\epsilon))(1-\mathbb EU)$, while the transport bound supplies the matching upper estimate. The complex coefficient recovers the same first-order scale:
$$-\operatorname{Im}\frac{\widehat\Omega(l)}{\widehat f(l)}=\omega\,\mathbb ET\,(1+O_{P,l}(\epsilon^2)).$$
The modulus alone need not estimate this rate.

For every fixed $1<p<\infty$ one obtains the different law
$$\|\Omega-f\|_p^p\sim J^p\int_0^\epsilon\Pr(T>z)^p\,dz.$$
For integer $p$ the last integral is the expected **minimum** of $p$ independent copies of $T$. These copies are a product integration device, not independent branches in one orbit.

Indeed on $0\le z<P$ one has the literal formula
$$\Omega(z)-f(z)=f(z)(\mathbb EU-1)+J\,\mathbb E[2^{z-T}\mathbf1_{T>z}].$$
The second term differs from $J\Pr(T>z)$ by relative $O_P(\epsilon)$, while the first has norm $O_P(\mathbb ET)$. Hölder gives $\|\Pr(T>\cdot)\|_p\ge\epsilon^{1/p-1}\mathbb ET$. The neglected term is therefore relatively negligible uniformly even for a very sparse tail. At $p=1$ it is **not** negligible, accounting for the factor two above. If there is no atom at zero, the sup norm tends to $J$ as in the source.

## Why keeping the tail matters

For deterministic $T=\epsilon/2$ the integral for every $p$ equals $\epsilon/2$. For equal mass at 0 and $\epsilon$ the same mean gives $\epsilon/2^p$. The atoms can be replaced by short intervals inside $(0,\epsilon)$ of width $o(\epsilon)$ without changing the leading terms. A common mean does not determine a high-order profile. No argument here forces shrinking supports for actual unbounded targets.
