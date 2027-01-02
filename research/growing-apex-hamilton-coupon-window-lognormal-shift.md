# Simultaneously growing apex and spine: the coupon-window shift

The [fixed-core product](https://github.com/eliottcassidy2000/each-problem/commit/cf8389018339a8b43c869f76c9493244107e9d21) and [sequential lognormal limit](https://github.com/eliottcassidy2000/proven-conjectures/commit/1e61d3b166e49ec98f74a5ccfaf08a998107557b) separate the two ends by first sending spine length to infinity. Here is the simultaneous law, including a window in which some middle blocks are still empty with nonvanishing probability.

Let $k\to\infty$, $q=k+1$, and let $m$ transitive vertices be connected to any deterministic tournament on $k$ apices by independent fair arcs. Write $H$ for the Hamilton path count and suppose
$$q e^{-m/q}\to\lambda\in[0,\infty).$$
Then, uniformly in the core,
$$Z=\frac{4^kH}{k!\,q^m}\quad\Longrightarrow\quad
\exp(N(\lambda-1/2,1)),\qquad
\mathbb EZ\to e^\lambda,\qquad\mathbb EZ^2\to e^{2\lambda+1}.$$
In particular the original normalization works for $m/q-\log q\to+\infty$. At $m/q=\log q+c+o(1)$ one needs the factor $\exp(e^{-c})$ in the mean. Relative variance still tends to $e-1$. This is a word model, not a distinct-count or unlabelled-class theorem.

## 1. What empty blocks cost

Independently choose an apex permutation $\pi$ and a uniform $q$-letter tape of length $m$. Each letter assigns the next spine vertex to one of the $q$ ordered gaps, including two end gaps, each necessarily increasing. Each nonempty gap demands its incident port bits at its first/last sites. These are distinct named bits even for a singleton internal gap, as its incident apices differ. Give each test twice its indicator. Let $D$ be their product.

Write $E_i$ for emptiness of gap $i$. Put $c_i=2$ at the end gaps, $c_i=4\mathbf1_{\pi_i\to\pi_{i+1}}$ for internal gaps. Then exactly
$$Z=\mathbb E_{\pi,\mathrm{tape}} WD,\qquad W=\prod_{i=0}^k(1+(c_i-1)\mathbf1_{E_i}).$$
An empty middle gap loses two port tests but imposes the actual core arc. For $N$ empty gaps, $\mathbb E\binom Nr=\binom qr(1-r/q)^m\le(q e^{-m/q})^r/r!$. Thus $W\le4^N$ has uniformly bounded moments of every fixed order.

## 2. The two boundary windows see almost deterministic empty-block weight

Take $R=\lfloor q\log\log q\rfloor$. Condition on $\pi$ and the two disjoint tape ends of length $R$ each. Let $A$ be the unseen gap labels at both ends (absent from their union), $a_i=c_i-1$, $s=m-2R$ and $p=e^{-s/q}$. The exact conditional weight is
$$\bar W=\sum_{r\ge0}(1-r/q)^s e_r((a_i)_{i\in A}),$$
terminating at $|A|$, where $e_r$ is elementary symmetric. We claim $\bar W\to e^\lambda$ in every fixed finite $L^h$.

If $\lambda=0$, already $W\to1$ by the empty-count estimate. Otherwise $s=O(q\log q)$, $p\to0$, $|A|/(q e^{-2R/q})\to1$ in probability (negative covariance of empty indicators), and $p|A|\to\lambda$. The mean of the full $a_i$ list tends to 1 in probability: each adjacent directed pair in a uniform permutation succeeds with probability $1/2$ and disjoint pairs are independent by exchanging endpoints; only $O(q)$ overlapping pairs remain. Conditional on size, $A$ is a uniform subset independent of $\pi$, so its average also tends to 1 by bounded sampling variance. For fixed $r$, $(1-r/q)^s\sim p^r$, and deleting repeated indices changes $(\sum_A a_i)^r$ by $O_r(|A|^{r-1})$. Thus each term tends to $\lambda^r/r!$. Absolute terms are bounded by $(3p|A|)^r/r!$, giving convergence in probability by restricting to bounded $p|A|$ first. Jensen and the higher moment bounds on $W$ give the claim.

## 3. Pay only for coincident boundary tests

Let $D_R$ retain just first tests within the first $R$ positions and last tests within the last $R$. No test is required for a label not yet seen in its window. Write $Z_R=\mathbb E_{\pi,\mathrm{tape}} WD_R$. This is the conditional expectation of $Z$ on the two windows of **port bits**.

Take two independent permutations and tapes, sharing the same random tournament. Port averaging of $DD'$ gives zero for any conflicting bit, otherwise $2^{C_L+C_R}$ where $C_L,C_R$ count same-apex coincidences of first sites and of last sites respectively. Each count has uniformly bounded exponential moments: for any $r$ specified matches, extend the tapes independently to infinity in the direction of reading. Relabel by the apex at that end. At $j$ pending specified labels the next paired success conditional on some exposure has probability $1/(2q-j)$, so
$$\mathbb E\binom{C_L}{r}\le\binom kr\prod_{j=1}^r(2q-j)^{-1}\le1/r!$$
and similarly on the right. Independence between ends is not needed for these bounds.

The full and truncated port averages of the two-copy products agree except if a same-end coincidence falls beyond its window or a first test meets an opposite last test. A union bound puts these probabilities together at most
$$2k\sum_{i>R}q^{-2}(1-1/q)^{2i-2}
+2km q^{-2}(1-1/q)^{m-1}=o(1).$$
The second term is small even throughout the whole supercritical regime because $(m/q)e^{-m/q}\to0$. By Hölder, multiplying this exceptional indicator by $2WW'2^{C_L+C_R}$ still gives vanishing expectation. Therefore $\mathbb E(Z-Z_R)^2=\mathbb EZ^2-\mathbb EZ_R^2=o(1)$. This is why we need not see all labels in each half.

In $Z_R$ replace $W$ by $\bar W$ exactly, then by $e^\lambda$ with $o(1)$ error in $L^2$: expand the squared error over two tapes and use Hölder with $\|\bar W-e^\lambda\|_4=o(1)$ and the same coincidence bounds. For each permutation, relabeling the tape separately at the two ends gives
$$Z=e^\lambda Y_{k,R}^{(1)}Y_{k,R}^{(2)}+o_{L^2}(1),$$
where the independent factors are the mean-one normalized first-hit functionals with pending tests integrated out. The opposite orientation at the right simply complements the fair bits.

Extend each end independently with fresh bits. Repeating just the same-end collision tail estimate shows that replacing $Y_{k,R}$ by the infinite $Y_k$ costs $o_{L^2}(1)$; ordinary coupling by full coupon collection would not suffice. The two products are also close in $L^2$ by independence and bounded second moments. Now the archived sequential theorem gives $Y_k\Rightarrow\exp(N(-1/4,1/2))$, with first two moments tending to $1,\sqrt e$. This proves all claims without identifying a lognormal by its moments.

**Sanity checks.** For all 18 labelled apex cores over $(k,m)=(2,3),(3,3),(3,4)$, direct summation of $W/4^k$ over permutations and assignments agreed with the expected Hamilton count computed by subset DP using transition weights $1/2$ on ports and actual indicators on all other arcs. The comparison uses the ordinary Hamilton path expectation because no path repeats a port. The argument does not treat $q e^{-m/q}\to\infty$: precisely there the fixed-moment bound on the empty-gap weight no longer follows.
