# Erdős #50: a Dickman entropy cap and the transition below order one

**PROVED.** For the scalar log-totient law, the grid Shannon entropy divided by $\log(1/h)$ has lower limit at least $e^{-\gamma}(11/4-2\log2)/4>0.191$ and upper limit at most $1-e^{-\gamma}/2<0.720$. For residue-marked vectors spanning $\mathbb R^d$, every fixed grid Rényi order $0<q<1$ has dimension $d$, but the Shannon upper limit is at most $\mathbb E\min(D,d)$, where $D$ has the ordinary Dickman law. **OPEN:** The exact entropy dimension, and the pointwise finite-positive-derivative question in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Throughout $B_p$ are independent with $\mathbb P(B_p=1)=1/p$, $a_p=\log(p/(p-1))$, $S=\sum_p v_p a_p B_p$, and $S_P$ its truncation. Marks are bounded, and the scalar case means $v_p=1$. Put $Q_h(X)=\lfloor X/h\rfloor$ coordinatewise, with cells half-open. Write $H$ for Shannon entropy in nats and, for $0<q<1$, $H_q(Y)=(1-q)^{-1}\log\sum_z\mathbb P(Y=z)^q$.

## 1. Shannon upper bound: disclose a cheap address or code its cell

The information cost of a finite prefix bit vector $B=(B_p)_{p\le P}$ is
$$
I_P(B)=-\log\mathbb P(B)
=\sum_{p\le P}-\log(1-1/p)+\sum_{p\le P}B_p\log(p-1).
$$
Both $I_P/\log P$ and $(\sum_{p\le P} B_p\log p)/\log P$ converge in law to $D$. For the latter, multiply the Bernoulli Laplace transforms, expand their logarithms, and apply the prime number theorem with $t=\log p/\log P$. The resulting Laplace transform is $\exp(\int_0^1(e^{-st}-1)\,dt/t)$; the quadratic expansion errors vanish by dominated convergence using $\sum_p p^{-2}<\infty$. For the former the differences are $O(\log\log P)$ from Mertens and a random correction bounded in $L^1$ by $\sum_p a_p/p$. This is the usual [prime-product Dickman limit](https://math-faculty.net.technion.ac.il/files/2021/05/Probabilistic-proofs-of-some-generalized-Mertens-formulas-via-generalized-Dickman-distributions-pdf-manuscript.pdf). Its density is $e^{-\gamma}$ on $(0,1)$ and $e^{-\gamma}(1-\log t)$ on $(1,2)$. One way to see the shape is $D\stackrel{\rm law}=U(1+D')$, where $U$ is the uniform top point of the Poisson clock $dt/t$ on $(0,1]$, and $D'$ an independent copy after rescaling the lower clock. The normalizing constant is $e^{-\gamma}$ from the large-$s$ Laplace transform.

At $P=1/h$, declare the prefix cheap iff $I_P\le d\log P$. Disclose this one bit. On the cheap part, coding its full selection costs entropy at most $\mathbb E[I_P\,;\ \mathrm{cheap}]$ after weighting by the probability of the part: the conditional formula differs by $p\log p\le0$. On the other part, code just the cell. The entropy of a $d$-dimensional integer vector with bounded first absolute moment $O(1/h)$ in each coordinate is at most $d\log(1/h)+O(1)$, by the geometric (or two-sided geometric) maximum-entropy bound. The conditional first moments are still $O(1/h)$ because the expensive event has probability tending to $\mathbb P(D>d)>0$. This gives
$$
H(Q_h(S_P))\le \mathbb E[\min(I_P,d\log P)]+O(1).
$$
The tail has $\mathbb E\|S-S_P\|/h=O(1/\log P)$. Its grid entropy is $O(1)$ (the coordinatewise floors have bounded first absolute moment). Grid addition differs from addition of the two rounded vectors by a carry of at most one per coordinate, costing at most $d\log2$. After dividing by $\log P$, bounded convergence in law for the capped information proves $\limsup H(Q_h(S))/\log(1/h)\le\mathbb E\min(D,d)$. In dimension one the cap is $1-\int_0^1(1-t)e^{-\gamma}dt=1-e^{-\gamma}/2$.

## 2. Scalar Shannon lower bound: rational separation of cheap states

Let $P=h^{-1/4}$, and keep precisely the prefix states with squarefree selected product $n=\prod_{p\le P:B_p=1}p\le h^{-1/2}$. Distinct states have distinct rational products $\varphi(n)/n$, by taking the largest prime in their symmetric difference after canceling common factors. Their reduced denominators are at most $h^{-1/2}$, so their differences are at least $h$. Applying $-\log$ on $(0,1]$ cannot shrink these differences. Thus on the retained event the grid cell identifies the full prefix, without a collision.

Condition on the independent tail: the entropy of the shifted prefix grid differs from that of the unshifted grid by at most $\log2$, by the one-bit carry (each shifted cell intersects at most two unshifted cells). Dropping the expensive states can therefore give only a lower bound, namely
$$
H(Q_h(S))\ge \mathbb E[I_P\,;\ n\le h^{-1/2}]-O(1).
$$
Here $\log n/\log P\le2$. The two normalized prefix costs differ by $o(1)$ in $L^1$; truncating at a continuity point of the Dickman law gives the limit of the retained normalized cost. The resulting lower bound is $\tfrac14 e^{-\gamma}\big[\int_0^1 t\,dt+\int_1^2t(1-\log t)\,dt\big]=\tfrac14e^{-\gamma}(11/4-2\log2)$.

## 3. Rényi orders below one: a positive-mass separated submeasure at every scale

Assume the marks are fixed on reduced residue classes of a fixed modulus and span $\mathbb R^d$. Use the nested singleton separation with the following all-scale norm consequence. Fix $k$, $\eta>0$, $b>2(1+\eta)$. Set $P_i=P^{b^i}$ for $i=0,\ldots,k-1$. In each block $(P_i,P_i^{1+\eta}]$ and in each of $d$ chosen independent residue directions require precisely one selected prime. Let $\nu$ be the unconditional sublaw on this event, of mass bounded below independently of $P$; the sum of $1/p$ in each of these fixed-residue exponent bands tends to $\log(1+\eta)/\varphi(M)>0$, by the prime number theorem in progressions and partial summation. Conditioning on exactly one prime in a band gives its mass proportional to $1/(p-1)$, with a uniformly bounded normalization in this case.

Freeze all variables outside the chosen bands. At the first differing block, two tuples differ in a basis coefficient by at least a constant times $P_i^{-2(1+\eta)}$ by prime spacing. Invertibility of the fixed basis preserves a constant times that separation in norm; later blocks have total possible difference $O(1/P_{i+1})$, too small to cancel it. Therefore for $h=cP_{k-1}^{-2(1+\eta)}$ with sufficiently small fixed $c>0$, each grid cell contains at most one tuple, even after arbitrary translation by the frozen variables. Its conditional mass is $O(\prod_{i=0}^{k-1}P_i^{-d})$. Averaging yields the same upper bound on $\max_z\nu(Q_h^{-1}(z))$, and the choice of real $P$ covers every sufficiently small $h$, not only a sparse subsequence.

For $0<q<1$ it follows that
$$
\sum_z\mu(Q_h^{-1}(z))^q
\ge \nu(\mathbb R^d)\left(\max_z\nu(Q_h^{-1}(z))\right)^{q-1}.
$$
This gives a lower dimension at least $d(1+b^{-1}+\cdots+b^{-k+1})/[2(1+\eta)]$, tending to $d$. The reverse inequality follows by grouping cells into unit-width shells, applying the finite-cell concavity bound on each shell, and summing: there are $O(h^{-d}(j+1)^d)$ cells in shell $j$, and its probability is $O(e^{-c'j})$. Exponential moments of the norm follow by bounding it by the scalar positive sum times the uniform mark bound. Thus the sum of the $q$-powers is $O_q(h^{-d(1-q)})$.

For the ordinary scalar law this proves a strict gap between all orders below one and the Shannon upper bound, despite the bounded support after exponentiation. The entropy statements above are for the **log** law; for the scalar bounded product law they transfer unchanged by restricting to fixed compact log ranges (bi-Lipschitz there) for the Rényi lower bound via the separated sublaw and by compact truncation for Shannon, as detailed below.

For scalar Rényi lower bounds, choose a bounded range of the frozen variables with conditional probability bounded below, using their bounded first moment and the fixed positive probability of the band event. All possible selected-band sums are bounded uniformly; exponentiation is bi-Lipschitz on that bounded total log range. For Shannon upper bounds the map $x\mapsto e^{-x}$ is globally 1-Lipschitz on $x\ge0$, costing at most one additional bit per grid cell. For the Shannon lower bound, condition on the independent tail lying in a fixed bounded range and on the retained prefix also lying in a bounded range. The discarded prefix entropy contribution has normalized upper bound $2\mathbb P(S_P>T)+o(1)$ on the retained event, because $I_P\le 2\log P+O(\log\log P)$ there. This tends uniformly to zero as the range grows; the tail event probability tends to one uniformly by bounded expectation. On bounded log ranges cells can merge only a bounded number of separated prefix points under exponentiation, costing a bounded entropy amount. Hence the lower coefficient transfers as well.

**Boundary:** This comparison identifies genuinely different typical versus small-mass information regimes. It does not constrain the two one-sided slopes at a specified candidate $x$; the [finite derivative-scale counts](erdos50_sharp_tail_cutoff_erdos_20261210.md) remain the direct pointwise test.
