# How many samples distinguish a Collatz derivative from an independent label?

**PROVED.** At width $h=k+t$ choose an input difference $d=2^ku$ with $u$ uniform among the $m=2^{t-1}$ odd labels. Choose the raw address uniformly and independently, and record $u$ together with the relative output difference $v=(Q_h(x)\oplus Q_h(x\oplus d))/2^k$. Let $P$ be this joint law and $U$ the law of two independent uniform odd labels. The energy excess measured by the native census is their exact Pearson divergence,
$$
 \chi^2(P\Vert U)=\frac{T_{h,k}}{2^{2h}}-1=:\Delta_{h,k}.
$$
The mutual information between the two labels is at most $\log_2(1+\Delta_{h,k})$ bits. For any collection of independent experiments, possibly with different widths or valuations, the joint divergence is exactly $\prod_i(1+\Delta_i)-1$.

Indeed the odd derivative matrix $B$ is doubly stochastic, so $P(u,v)=B(u,v)/m$, both marginals are uniform and $U(u,v)=1/m^2$. Then $\sum P^2/U=\|B\|_{\rm F}^2$. Jensen under $P$ bounds $\mathbb E_P\log_2(P/U)$ by $\log_2\mathbb E_P(P/U)$. Second moments of the likelihood ratio multiply for independent experiments. In particular, take one fresh sample from each of the last $L=\lfloor0.41\log_2 h\rfloor$ valuation levels. The *whole collection* has total variation distance tending to zero from the corresponding independent-label experiment. Indeed the proved bound on $\sum\Delta_i$ tends to zero and $d_{\rm TV}\le\tfrac12\sqrt{\chi^2}$. Fresh independent raw inputs are part of this conclusion. [Growing band theorem](RANDOM-TREE.md#a-growing-band-of-high-differences-contributes-its-minimum-energy)

## The exact testing threshold at the penultimate valuation

For $t=2$ put $\lambda_k=2^{-k}S_k$, with the signed arithmetic checksum of the [penultimate theorem](PENULTIMATE.md). The two-label channel agrees with its input with probability $(1+\lambda_k)/2$ and disagrees otherwise. Under $U$ the agreement bit is fair. The first label remains an independent fair choice in both models. Thus the number of agreements is a sufficient statistic for any number $r$ of fresh samples. Its two exact laws are binomial with parameters $(r,(1+\lambda_k)/2)$ and $(r,1/2)$. This remains exact if an observer chooses each of the two input differences adaptively from all earlier observations, using independent private randomness and a fresh raw address at each trial. Given the chosen label and the past, the agreement probability is the same for both labels. The agreement bits are therefore independent and the rule for selecting labels cancels from the likelihood ratio.

For $k\to\infty$ and $r=r_k$ with $r\lambda_k^2\to c\in[0,\infty]$, the full-record distance satisfies
$$
         d_{\rm TV}(P^{\otimes r},U^{\otimes r})\ \longrightarrow\
         2\Phi(\sqrt c/2)-1,
$$
with $\Phi$ the standard normal distribution function and the right side taken as one for $c=\infty$. In particular the exact asymptotic scale for detecting this Collatz correlation is $r=1/\lambda_k^2$. At $h=23$ that scale is $(2^{21}/706)^2$, about 8.82 million independently sampled pairs.

For the endpoints, the one-sample Hellinger affinity is $(\sqrt{1+\lambda_k}+\sqrt{1-\lambda_k})/2=1-\lambda_k^2/8+O(\lambda_k^4)$. Affinities multiply. For positive finite $c$, the sign of $\lambda_k$ can be absorbed by relabeling agreement. Under $U$ the log likelihood is $\sum_{i=1}^r\log(1+|\lambda_k|\epsilon_i)$ for independent fair signs $\epsilon_i$. It tends in law to $\mathcal N(-c/2,c)$ by Taylor expansion and the central limit theorem. Under $P$ the same signs have mean $|\lambda_k|$, giving $\mathcal N(c/2,c)$ by the bounded triangular-array central limit theorem. Subtracting the probabilities above zero is exactly the optimal likelihood-ratio test and gives the displayed answer. Here $\lambda_k\to0$ follows from section mixing. Even if samples retain their full labels, their information about the two models is completely determined by a single count.
