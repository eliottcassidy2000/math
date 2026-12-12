# Pascal chains: tied bias blocks and the terminal gap of an inverted pair

The [endpoint matrix](https://github.com/eliottcassidy2000/math/commit/81523c5c80abb651e999c606238212a8c4925724) and [Vandermonde reduction](https://github.com/eliottcassidy2000/math/commit/19a519b378f89992131a8fc0249330cf2e94a967) give two complementary extensions of [Lagrange's exponential rate](https://github.com/eliottcassidy2000/math/commit/ec40b5caaea9d34f9697049660653b32f6bf970e). A block of tied biases contributes its own power of the depth. An inverted pair has a different polynomial penalty and ends within a bounded gap, with an explicit limiting law.

## Endpoint identity (notation)

Number rows from $0$ through $r-1$, put $N=d+r-1$, $a=\binom r2$, and let $Y_j$ be independent $\operatorname{Bin}(N,p_j)$. Define $\Delta(y)=\prod_{i<j}(y_j-y_i)$ and $K(p)=\prod_j p_j^{-j}(1-p_j)^{j-r+1}$. The probability of surviving all length-$d$ prefixes is
$$
P_d=\frac{\prod_{j=0}^{r-1}(d+j)!}{(N!)^r}K(p)\,
\mathbb E[\Delta(Y)\mathbf1_{\{Y_0<\cdots<Y_{r-1}\}}].
$$
The finite endpoint determinant is the Vandermonde times $\prod_j(d+j)!/\prod_j[y_j!(N-y_j)!]$. One derivation: multiply its $j$-th column by $y_j!(N-y_j)!/d!$. The resulting row polynomials in $y$ are $y^{\underline i}(N-y)^{\underline{r-1-i}}$, of degree at most $r-1$. Their evaluation determinant is a constant times $\Delta(y)$. Evaluate at $y_j=j$ and use triangularity. The biased endpoint weights then replace each factorial denominator by a binomial density and the displayed factors. The identity agrees with 100 exact integer dynamic-programming comparisons at depths 0–9 and ten quarter-bias lists, including tied and inverted lists.

## Fixed separated blocks of ties

Suppose the biases are nondecreasing and group into contiguous blocks, each with its own common bias $p_b$ and size $r_b$. Put $a_b=\binom{r_b}2$, $\sigma_b=\sqrt{p_b(1-p_b)}$, and let $M_\ell=\mathbb E[\Delta(Z)\mathbf1_{Z_0<\cdots<Z_{\ell-1}}]$ for independent standard normals. Then
$$
P_d\ \sim\
d^{-\frac12\sum_b a_b}
K(p)\prod_{i<j:\ p_i<p_j}(p_j-p_i)
\prod_b \sigma_b^{a_b} M_{r_b}.
$$
Divide cross-block factors by $d$, within-block factors by $\sqrt d$, and use the law of large numbers and the joint CLT. Cross-block ordering fails only with exponentially small probability. All normalized binomial moments of fixed degree are bounded, so the polynomial-weighted expectations converge. The factorial factor is asymptotic to $d^{-a}$. The same proof works for separated macroscopic blocks with a $d^{-1/2}$ drift inside each block, by replacing the standard normal in row $j$ of block $b$ by a normal with mean $\lim\sqrt d(p_{j,d}-p_b)/\sigma_b$ and variance 1.

## A fixed inverted pair

Let the lower row have bias $p_0>p_1$, and define
$$
\eta=\tfrac12(\operatorname{logit}p_0-\operatorname{logit}p_1),\quad
t=\operatorname{logit}^{-1}\!\left(\tfrac12(\operatorname{logit}p_0+\operatorname{logit}p_1)\right),\quad
J=D(t\|p_0)+D(t\|p_1),\quad \rho=e^{-\eta}.
$$
Then
$$
P_d\sim
\frac{e^{-J}}{(1-p_0)p_1\;2\sqrt{\pi t(1-t)}}\,
\frac{\rho}{(1-\rho)^2}\, d^{-3/2}e^{-dJ}.
$$
Write $X_0(d),X_1(d)$ for the original prefix counts. Conditional on surviving, the original terminal gap $k=X_1(d)-X_0(d)$ converges in total variation to
$$
\Pr(k=j)=(j+1)(1-\rho)^2\rho^j,\qquad j\ge0.
$$
In particular the limit is the sum of two independent geometric failure counts, not one. The second copy is exactly the single Vandermonde factor.

**Proof.** Here $N=d+1$, the factorial prefactor is $1/N$, and the Vandermonde factor is the shifted positive gap $g=Y_1-Y_0=k+1$. Change both binomial biases to $t$: the likelihood ratio of the original law to the new law is exactly $e^{-NJ}\rho^g$, by the average-logit choice. Under the common-bias law, the difference is a sum of $N$ iid variables with masses $t(1-t)$ at each of $\pm1$ and $1-2t(1-t)$ at zero. Its Fourier function is $1-4t(1-t)\sin^2(x/2)$, nonnegative and bounded by $e^{-c x^2}$ for $-\pi\le x\le\pi$ with some $c>0$. Fourier inversion gives a uniform $O(N^{-1/2})$ point bound; after scaling by $\sqrt N$, dominated convergence gives $\sqrt N\,\Pr(g=\ell)\to (2\sqrt{\pi t(1-t)})^{-1}$ for every fixed integer $\ell$. Sum the weights $\ell\rho^\ell$ on $\ell\ge1$, using the uniform bound for dominated convergence. This proves the constant and convergence of the entire gap law. For the inversion $(p_0,p_1)=(3/4,1/4)$, this yields $P_d\sim (9/\sqrt\pi)d^{-3/2}(3/4)^d$, with gap parameter $\rho=1/3$.

These are finite Pascal-chain predictions and their asymptotics, not a global gluing or absolute-shtuka construction.
