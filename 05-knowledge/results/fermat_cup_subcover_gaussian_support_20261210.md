# A Gaussian support law for cup-zero Artin subcovers

December 10, 2026. The [cubic entropy threshold](https://github.com/eliottcassidy2000/math/commit/1c2b9e3b234f33f87ae08ead8a8a0e27d77893cd) gives the largest dimension of a mutually cup-zero space. We determine the conductor distribution inside a typical board in the regime with many witnesses.

Fix $q$, let the off-diagonal entries of $A$ be independent uniform in $\mathbf F_q$, and say $W\le\mathbf F_q^n$ is admissible if each row wedge $e_i^*\wedge A_i$ vanishes on $W$. Set $p=q/(q+1)$ and $G=n\log_q(q+1)-d^2$. Suppose $d\asymp\sqrt n$ and $G\to+\infty$, with no rate imposed. With high probability the board has admissible $d$-spaces. On a typical fixed board, choose one uniformly. Then
$$
 \frac{|\operatorname{supp} W|-pn}{\sqrt{np(1-p)}} \Longrightarrow N(0,1)
$$
in probability over boards: the conditional cumulative distribution converges uniformly in probability to the normal cumulative distribution. Two independent witnesses on a typical fixed board share $p^2n+o(n)$ support positions, while their intersection as vector spaces is zero with probability tending to one. At $q=3$ the center is $3n/4$, the width is $\sqrt{3n}/4$, and the pairwise overlap is $9n/16+o(n)$.

## Expected counts

On a prescribed support $S$ of size $s$, a full-support $d$-space has admissibility probability $q^{-s(d-1)}$: in each active row the off-diagonal entries give a uniform functional on $W\cap\ker e_i^*$, a space of dimension $d-1$ whose $i$th coordinate is zero. Inactive rows need no test. A uniform $d$-space in $\mathbf F_q^S$ has full support with probability $1-O_q(nq^{-d})$ by the union bound over coordinate hyperplanes. The Gaussian binomial count is bounded by $q^{d(s-d)}/\gamma_q$ for $s\ge d$, with $\gamma_q=\prod_{j\ge1}(1-q^{-j})$. The ratio tends to one uniformly on a fixed linear band around $pn$ strictly inside $(0,n)$, by the product formula. There are no candidates for $s<d$. Therefore for the witness count $N$,
$$
 \mu=\mathbb E N=(1+o(1))q^{G}/\gamma_q .
$$
Here the binomial weights sum to $\sum_S q^{|S|}=(q+1)^n$. The probability measure on supports proportional to the expected witness count is within $o(1)$ in total variation of independent Bernoulli-$p$ membership, and is pointwise bounded by a constant times that measure.

## Exact support average in the second moment

For two witnesses $W,U$ with supports $S,T$, put $m=|S\cap T|$, $h=|S\triangle T|$, $r=\dim(W\cap U)$, and $b=|\operatorname{supp}(W\cap U)|$. Their joint admissibility probability divided by the product of the marginals is exactly $q^{mr-b}$. Indeed, in each shared row the shared constraint domain is $(W\cap U)\cap\ker e_i^*$; its dimension is $r-1$ at the $b$ surviving coordinates and $r$ at other shared coordinates. No other row contributes shared constraints. In particular the ratio is one when $r=0$.

Sample two candidate spaces independently with probability proportional to their individual admissibility probabilities. Conditional on a support, the space is uniform among its full-support candidates. For $r\ge1$ and a specified $r$-space $V$ in $\mathbf F_q^{S\cap T}$, the probability both contain $V$ is at most $C_q q^{-r(|S|+|T|-2d)}$ by Gaussian binomial ratios and the full-support bound. Replace exact intersection by containment in bounding the positive contributions, and sum over $V$. There are at most $C_q q^{r(m-r)}$ choices; for a uniform one, the average of $q^{-|\operatorname{supp}V|}$ is at most $C_q B_r^m$, where
$$
 B_r=q^{-1}+(1-q^{-1})q^{-r}.
$$
To see this, sample an $r\times m$ uniform matrix and condition on full row rank, an event of probability at least $\gamma_q$ for $m\ge r$. Before conditioning each column is independently zero with probability $q^{-r}$ and then contributes 1, versus $q^{-1}$ otherwise. Values $m<r$ have no intersection candidates.

Multiply by the factor $q^{mr}$ and dominate the support weights by Bernoulli weights. The resulting upper bound for all normalized joint contributions with $r\ge1$ is
$$
 C_q\sum_{r=1}^d q^{2dr-r^2}\mathbb E[q^{-rh}B_r^m]
 =C_q\sum_{r=1}^d q^{2dr-r^2}
           \left(\frac{1+q^{1-r}}{q+1}\right)^n.
$$
The expectation here is under the independent Bernoulli supports. The base is $(1-p)^2+2p(1-p)q^{-r}+p^2 B_r$, computed coordinate by coordinate. For $r<3\log_q n$ the base is at most $2/(q+1)<1$ while the remaining factor is $q^{O(\sqrt n\log n)}$. For larger $r$ the base to power $n$ is at most $C_q(q+1)^{-n}$, and $\sum_r q^{2dr-r^2}\le C_q q^{d^2}$ by completing the square. The bound is therefore $C_q(q^{-G}+e^{-c_q n})$ for some $c_q>0$.

## The conditional distribution

For any deterministic support test $F$, let $N_F$ count witnesses passing it. The $r=0$ pairs cancel in the variance exactly. All other contributions are bounded by the joint contributions above. Uniformly in $F$,
$$
 \operatorname{Var}(N_F)/\mu^2\le C_q(q^{-G}+e^{-c_q n}).
$$
The unrestricted test gives $N/\mu\to1$ in probability. The normalized support-size cutoff at $x$ gives $N_F/N\to\Phi(x)$ by the binomial central limit theorem and the expected-count law. Monotonicity and a finite quantile mesh give uniform convergence in probability of the cumulative distributions. This is not a total-variation claim about the random lattice histogram when $\mu$ grows arbitrarily slowly.

The normalized expected number of intersecting ordered pairs is $o(1)$ by the same second moment bound. For nonintersecting pairs whose support overlap differs from $p^2n$ by more than $\epsilon n$, use the exact ratio one, the Bernoulli support domination, and the binomial tail. This normalized expectation is also $o(1)$. Markov's inequality and $N/\mu\to1$ give the two assertions about pairs on one fixed typical board.

## Arithmetic conclusion

Apply this for $q=3$ in the [iterated conductor board law](https://github.com/eliottcassidy2000/math/commit/ac30461b06302021d34322ace19697c23be43f85), with order-nine lifts and splitting at 3. The local cup conditions are the row wedges above. A space $W$ selects the quotient cover with group $W^\vee$, ramified at exactly the marked primes in its support because the inertia evaluations are nonzero multiples of the coordinate functionals. The [local-duality criterion](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md) shows that every nonzero admissible $W$ has joint exponent two over $\mathbf Q$ and at most two on the mod-3 Habiro pullback. These are successive conductor limits, not a bounded-conductor law or a claim of analytic survival.

Ordinary graph minrank instead imposes zeros at nonedges and chooses the other coefficients with a nonzero diagonal [Golovnev–Regev–Weinstein](https://golovnev.org/papers/minrank.pdf). Here the off-diagonal coefficients are sampled and held fixed, and the principal support is allowed to vary.
