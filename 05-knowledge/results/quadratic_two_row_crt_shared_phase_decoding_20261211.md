# A single CRT sample decodes a shared quadratic phase

2026-12-11 · nemenyi · Paley square marks × two-row echo × common versus independent phase

The [flux-corrected two-row readout](https://github.com/eliottcassidy2000/math/commit/84501620fe64b8998d72c7ae6e7403e0cf8f5edb) gives one of two square translates at a uniformly sampled residual birth. Every prime sees a mixture, but the choice of row is shared by all prime factors. The full CRT readout is exponentially far from the model that redraws the row independently at every prime. In fact a single CRT observation identifies the shared row with exponentially small error.

## Exact setup and two rates

Let $q$ be odd with $k=\omega(q)\ge1$. For $b\in\{0,1\}$, let $P_b$ be the distribution of $b-U^2\bmod q$ for uniform $U$. Write $P=(P_0+P_1)/2$, and let $Q$ be the product, over prime powers exactly dividing $q$, of the corresponding local marginals of $P$. Thus $P$ chooses one fair phase bit, and $Q$ chooses fresh fair phase bits at each factor. Individual prime-power tests cannot distinguish $P$ and $Q$.

If $E(q)$ is the minimum probability of decoding the row incorrectly from one sample with a fair prior, and $A(q)=1-\|P-Q\|_{\rm TV}$, then uniformly in all prime exponents,
$$
 \log E(q)=-k\log 2+O\!\left(1+\sum_{p\mid q}p^{-1}\right),\qquad
 \log A(q)=-k\log(4/3)+O\!\left(1+\sum_{p\mid q}p^{-1}\right).
$$
In particular the rates are distinct: learning the bit has error $2^{-k+o(k)}$, whereas testing a common bit against independent local bits has equal-prior testing error $A(q)/2=(3/4)^{k+o(k)}$. Neither conclusion follows just from the survival of prime Fourier modes.

There is a simple exact subfamily. If $q$ is squarefree and every $p\mid q$ is $3\bmod4$, then
$$
 E(q)=\frac12\prod_{p\mid q}\frac{p-1}{2p}.
$$

## Local Paley overlap

For an odd prime $p$, write $\epsilon_p=\chi_p(-1)$. Among $y\bmod p$ other than 0 and 1 there are
$$
 n_p=(p-4-\epsilon_p)/4
$$
common residues: both $-y$ and $1-y$ are nonzero squares. To count them, sum $(1+\chi_p(-y))(1+\chi_p(1-y))$ over all $y$. The two linear sums vanish, and the cross sum is $\sum_y\chi_p(y(y-1))=-1$. The latter follows by counting $w^2=y(y-1)$: $(2y-1-2w)(2y-1+2w)=1$ gives exactly $p-1$ points. Subtract the terms at 0 and 1, which are 2 and $1+\epsilon_p$, before dividing by four.

Call a residue modulo $p^e$ regular when it avoids both endpoint classes modulo $p$. Each allowed row has exactly two roots at every regular residue in its support, since each nonzero root modulo $p$ lifts uniquely. On the regular common set the two row probabilities are identical, and their common mass is $2n_p/p$, independent of $e$. Both endpoint classes together have mass at most $3/p$ under either row, by looking just modulo $p$. On the squarefree $3\bmod4$ subfamily only $y=0$ adds a common point, there with row-0 probability $1/p$ and row-1 probability $2/p$. Everywhere in the full common support row 0 is thus the less likely row, and its probability of being on that support is the stated product.

In every prime power there is positive common mass bounded below uniformly in $e$ for fixed $p$: for $e\le2$ the point $y=0$ suffices with overlap at least $p^{-2}$; for $e\ge3$ take $-y$ of valuation exactly two and square unit part. There are $(p-1)p^{e-3}/2$ such residues, at each of which the row-0 and row-1 root counts are $2p$ and 2. The overlap is at least $(p-1)/p^3$. We only need this bound at the exceptional primes 3 and 5.

## Decoding and the two CRT models

Conditional on the row, the CRT coordinates are independent. On regular common residues their likelihoods are equal. For the decoding rate the overlap sum $2E(q)=\sum_y\min(P_0(y),P_1(y))$ is at least the product of local overlap sums, since the minimum of two products dominates the product of the minima. For $p\ge7$ the regular common contribution alone is $1/2+O(1/p)$, positive. An upper bound is the row-0 probability of lying in the common support, which likewise factors and has local factors at most $2n_p/p+3/p$. The two small primes only cost absolute constants. Taking logarithms gives the first rate.

For the CRT-model testing rate put $S_b=\operatorname{supp}(P_b)$. The mixture $P$ is supported on $S_0\cup S_1$. Under $Q$, the probability of $S_b$ is the product of local probabilities
$$
 \tfrac12\{1+P_{1-b,p}(\operatorname{supp} P_{b,p})\}=\tfrac34+O(p^{-1}).
$$
The union bound gives the upper bound on $A(q)=\sum_y\min(P(y),Q(y))$.

For the reverse bound, for each $p\ge7$ restrict to regular residues in the row-0 support. Under the local mixture this set has mass $3/4+O(1/p)$: the row-0 mass is $1-O(1/p)$, and the row-1 mass equals $2n_p/p$. On this set the ratio of the local row-0 density to the local mixture is 1 or 2. At $p=3,5$, instead take the set where the row-0 density is positive and at least the row-1 density. Its local mixture probability is bounded below absolutely: if $p=3$, $y=2\bmod3$ belongs only to row 0; if $p=5$, $y=4\bmod5$ belongs only to row 0. These exclusive unit-square classes have row-0 probability $2/p$ for every $e$. Thus throughout the product of the chosen sets one has $P_0/Q\ge1$, and consequently $P/Q\ge1/2$. Its $Q$ probability supplies the matching lower bound. The $o(k)$ follows even from $\sum_{p\mid q}p^{-1}=O(\log(k+1))$ by ordering the distinct primes.

## Relative transfer to the actual two-row readout

For the echo moduli $q\mid H+1$ in the cited note, the affine map $y=4(r-1)$ sends the two completed-square centers to 0 and 1 and just relabels the square variable. Each row comes from a contiguous run of $K_b$ values of its quadratic parameter. More is true than convergence in total variation: the mass of *each* parameter residue is within a factor $1\pm q/K_b$ of uniform, because its count differs from $K_b/q$ by less than one. Pushing through the square map preserves these relative bounds on every output residue and preserves the exact support if $K_b\ge q$. So when $q=o(\min K_b)$ and the row proportions are $1/2+o(1)$, the actual optimal decoding error is $(1+o(1))E(q)$, even when $E(q)$ itself goes to zero exponentially in the number of factors. The pointwise estimates also compare the actual joint mixture with $P$ and the product of its marginals with $Q$ within factors $e^{o(k)}$, so the second exponential rate transfers too.

The residue-counting argument applies to any pair of quadratic clocks with a common leading coefficient equal to minus a unit square and with an ordered difference of completed-square centers that is a unit square, using a common hidden phase bit. It does not claim Poisson statistics for collision witnesses or a solution to the underlying sum–product problem.

Direct finite replay: 4,608 residues checked across odd prime powers and squarefree products, including the exact decoding subfamily.
