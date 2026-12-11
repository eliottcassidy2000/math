# The inverse Haar clock mixes both Snaky transports inside six phases

The incoming geometric inverse clock starts with a Haar $3$-adic ordinate. It stops when this ordinate is zero modulo 3. Otherwise it runs the inverse branch $y\mapsto(2^ky-1)/3$ with exponent $k=B+2J$, $B=1,2$, $J$ independent geometric of ratio $0\le x<1$. Its literal duration is $k+1$. The two branch residues each have Haar mass $1/3$. Conditional on choosing a residue and $J$, the next $3$-adic ordinate is again Haar, since the affine branch takes that residue cylinder bijectively onto $\mathbb Z_3$. A finite exponent word therefore has weight $\frac13\prod p_k$, where $p_k=(1-x)x^{\lfloor(k-1)/2\rfloor}/3$ for $k\ge1$ (at $x=0$ just $k=1,2$). [Incoming Haar clock and its real drift transition](../collatz_haar_geometric_inverse_clock_drift_transition_20261211.md)

Mark the Snaky and inverse Collatz transports in the norm-19 quotient. An exponent $k$ gives the forward-order parity word $1\,0^{k-1}$ and the group element $h_k=g_1g_0^{k-1}$ of
$$
 G=(\mathbb F_{19}\rtimes C_6)\times\operatorname{AGL}(1,19),
 \qquad |G|=38\,988 .
$$
The arithmetic component of $h_k$ is exactly $(2^k y-1)/3$. Compose the blocks in forward parity-word order, the reverse of chronological inverse iteration. Reversal of the list of iid defective blocks preserves the joint law of total time and product as compared to taking the product in sampled order. Write $8^a,2^b$ for its geometric and arithmetic multipliers. [Marked placement coordinates and group proof](SNAKY.md)

**PROVED.** For total literal time $T=t$ the endpoint $g$ satisfies
$$
 f(g)=-2a+3b\equiv t\pmod6 .
$$
Every one of the 6,498 elements of this phase occurs at every sufficiently large $t$, and conditional on $T=t$ their joint law approaches uniform exponentially fast for fixed $x$. In particular the two translation coordinates become independent and uniform at fixed large time. This concerns the group-valued product from the identity, with collision multiplicities, and does not randomize the starting geometric frame.

More precisely let $z>1$ solve $\sum p_k z^{k+1}=1$ and set $\mu=\sum(k+1)p_kz^{k+1}$. There is $R_x>z$ such that
$$
 \Pr(T=t,\ g=g_*)=
 \frac{6}{3|G|\mu}\,z^{-t}\,\mathbf1_{\{f(g_*)=t\bmod6\}}+O_x(R_x^{-t}).
$$
To see the phase, the group logarithms of $g_0,g_1$ are $(1,1),(-1,6)$, and appending them costs 1 and 2 respectively in a literal inverse block. Hence $f(h_k)=k+1$. This replaces the equal-letter-time phase $2b-a$ by a different homomorphism.

For the law, let $R_g$ denote a regular translation operator and take the matrix generating function
$$
 \tfrac13\left(I-\sum_{k\ge1}p_k s^{k+1}R_{h_k}\right)^{-1}.
$$
Its coefficient applied to the point mass at the identity is the required endpoint law. The tilted step series is analytic past $|s|=z$, since $xz^2<1$; at $x=0$ it is a polynomial. On $s=ze^{i\theta}$ convexity of the squared Hilbert norm gives the equality case: an eigenvector of the step sum with eigenvalue 1 must obey $R_{h_k}v=e^{-i(k+1)\theta}v$ for every supported $k$. In particular $h_1=g_1$ and $h_2=g_1g_0$ force eigenphases $e^{-2i\theta}$ and $e^{-i\theta}$ for $g_1$ and $g_0$. They generate $G$ and have orders 6 and 18, respectively. Therefore $12\theta$ and $18\theta$ both vanish modulo $2\pi$, so $6\theta=0\bmod2\pi$. Conversely $f$ provides each of the six regular character lines. On each line a common eigenfunction is fixed up to its value at the identity, and its orthogonal complement is invariant. Thus these six points give simple poles with the scalar renewal residue $1/\mu$ in normalized coefficient coordinates. Character orthogonality gives the displayed indicator and factor $6/|G|$. The original norm bound excludes poles strictly inside $|s|=z$; compactness and analyticity give an outer circle before any further pole. This proves exponential convergence.

Conditioning on $T\ge t$ keeps a measurable overshoot bias. The six limiting weights of the phases labeled $t+j\bmod6$, $j=0,\ldots,5$, are $(1-z^{-1})z^{-j}/(1-z^{-6})$, each uniform within its phase. This follows by summing the exact-time estimate over residue classes. The six phases and their uniform conditional laws hold on both sides of the incoming clock's real-multiplier drift transition.

**FINITE-EXACT.** With $x=0$, the last incomplete phase occurs at $t=124$, with 6,495 of 6,498 elements. The persistent saturation time is 125. For every $0<x<1$ all exponents are available, the last incomplete time is 46 with 6,485 elements, and the threshold is 47. Enumerate exact-time products with base layer the group identity; append $h_k$ to the layer at $t-k-1$. Two consecutive full phases imply fullness forever by the cost-two block $h_1$, which bijects the phases two ticks apart. Run `python3 renewal.py` in this directory. This is a change in *support* precisely at $x=0$, alongside a continuously variable probability law for positive $x$.

## Fixing the number of odd steps as well as the clock

**PROVED.** Fix the number $n$ of inverse blocks and the exact literal duration $t$. The two multipliers are then forced:
$$
 a=t-3n\bmod6,\qquad b=t-14n\bmod18.
$$
Each pair of translations in $\mathbb F_{19}^2$ has conditional probability $1/361+O(\lambda^n)$ for some $\lambda<1$, uniformly when $t/n$ lies in a fixed compact subinterval of $(2,3)$ for $x=0$, or of $(2,\infty)$ for fixed $x>0$. At boundary $t=2n$ the word is deterministic; at $x=0$ the same is true at $t=3n$. At a fixed compatible $t$ each multiplier pair corresponds to exactly one value of $n\bmod18$.

Indeed a block has geometric logarithm $k-2$ and arithmetic logarithm $k-13\bmod18$, since $2^{13}=3\bmod19$. For the inverse direction, the geometric congruence determines $n\bmod2$ and the arithmetic congruence determines $n\bmod9$ since 7 is a unit there. For the distribution, tilt the block probabilities to $w_k=p_k s^{k+1}/\sum_jp_js^{j+1}$ with mean duration exactly $t/n$. The tilt cancels on conditioning on the summed duration. The derivative of the mean with respect to $\log s$ is the strictly positive variance. This parametrizes the indicated open mean ranges, with a compact set of tilted laws for each compact interval.

For real frequency $v$, let $M(v)=\sum_kw_ke^{iv(k+1)}R_{h_k}$. Restrict to the orthogonal complement of the functions constant on the 361-element translation fibres. This is a common invariant subspace. Its spectral radius is strictly below one: an eigenvector attaining the unit circle would, by equality for the convex combination of unitary translates, span a simultaneous character line for $h_1,h_2$ and hence for all of $G$. Every character of $G$ kills the translations, since conjugation by a nonidentity multiplier puts each translation subgroup in the commutator. This contradicts the choice of subspace. Compactness in $v$ and in the tilt yields $\|M(v)^n\|\le C\lambda_0^n$ uniformly there, by the resolvent formula on a slightly larger circle inside the unit disk. Fourier inversion in $v$ now gives an $O(\lambda_0^n)$ *absolute* error from replacing the two translations by uniform at fixed $t,n$. For that replacement, the projection onto the fibre-constant subspace just averages each fibre and preserves the exactly forced multipliers.

Finally the probability of total duration $t$ under this tilt is $\asymp n^{-1/2}$ uniformly. The lattice span is one because the lengths 2 and 3 both have positive weight; the compact family has uniformly bounded third moments and variances bounded away from zero. In the Fourier integral expand the centered characteristic function at zero to second order, bound an intermediate arc by a Gaussian, and use uniform strict contraction away from zero. This gives the usual central local limit at the tilted mean. Dividing the previous error by that probability and absorbing $\sqrt n$ in a slightly larger $\lambda<1$ proves the assertion.
