# The conductor-budget frontier for cup-zero Artin subcovers

December 10, 2026. The [unconstrained rank threshold](https://github.com/eliottcassidy2000/math/commit/1c2b9e3b234f33f87ae08ead8a8a0e27d77893cd) and [typical support law](fermat_cup_subcover_gaussian_support_20261210.md) leave a different question: how much rank survives a fixed ramification budget?

Let off-diagonal entries be independent uniform in $\mathbf F_q$. Admissible spaces are those on which every row wedge $e_i^*\wedge A_i$ vanishes. Partition the $n$ positions into a fixed number $k$ of classes of sizes $n_j$. Prescribe exactly $s_j$ active positions in class $j$. Put $s=\sum_j s_j$, assume $s\ge\epsilon n$ and $d\asymp\sqrt n$, and set
$$
 H=\prod_j \binom{n_j}{s_j},\qquad Z=Hq^s,\qquad
 \lambda=Zq^{-d^2}/\gamma_q,\qquad
 \gamma_q=\prod_{i\ge1}(1-q^{-i}).
$$
If $\lambda\to\infty$, the admissible $d$-space count divided by $\lambda$ converges in probability to one. If $\lambda\to0$, the probability of admitting even one is asymptotic to $\lambda$, not merely bounded above by it.

## Profile-restricted second moment

The mean is $(1+o(1))\lambda$: per mask the full-support Grassmannian has size $(1+o(1))q^{d(s-d)}/\gamma_q$, and each space has probability $q^{-s(d-1)}$ of being admissible. These asymptotics are uniform for $s\ge\epsilon n$.

For two independent uniform masks $S,T$ of the prescribed profile, set $m=|S\cap T|$ and $h=|S\triangle T|$. For spaces $W,U$ on them, the [overlap rule](fermat_cup_subcover_gaussian_support_20261210.md) gives joint witness probability divided by product of marginals equal to $q^{mr-b}$, where $r=\dim(W\cap U)$ and $b=|\operatorname{supp}(W\cap U)|$. As in that proof, containment counts and the weighted basis-column estimate bound the contribution of $r\ge1$, normalized by the squared mean, by
$$
 C_q\sum_{r=1}^d q^{2dr-r^2}\mathbb E[q^{-rh} B_r^m],
 \qquad B_r=q^{-1}+(1-q^{-1})q^{-r}.
$$
Pairs with $r=0$ contribute at most one to the normalized second moment and cancel from the variance.

For $r<3\log_q n$ the contribution is exponentially small. One class contains at least $\epsilon n/k$ members of each mask. Its overlap is at least $\delta n$ except on an exponentially small event for small fixed $\delta>0$. Indeed, if at most $\ell=\lfloor\delta n\rfloor$ members are hit, then a specified subset of $s_j-\ell$ members is avoided, with at most $\binom{s_j}{\ell}$ possible such subsets. The probability is bounded by $\binom{s_j}{\ell}(1-s_j/n_j)^{s_j-\ell}$, exponentially small for small enough $\delta$. Outside that event use $B_r\le(2q-1)/q^2<1$, since $q^{2dr-r^2}=\exp(O(\sqrt n\log n))$ in this range.

For $r\ge3\log_q n$ we have $B_r^m\le C_q q^{-m}$. Given $S$ write $h=2a$ and $m=s-a$. There are at most $n^{2a}$ candidate $T$ even without class restrictions, so the support average is bounded by
$$
 \frac{C_q}{Z}\sum_{a\ge0}(n^2 q^{1-2r})^a .
$$
The nonconstant part is $o(1)$ uniformly in this range. Summing over $r$ gives $C_q q^{d^2}/Z=O_q(1/\lambda)$ and proves concentration for $\lambda\to\infty$.

## The rare-event equivalent

Use [Euler's exact-kernel distinction](https://github.com/eliottcassidy2000/math/commit/e8af90810589f95fee4bc27e7e5616113b30d56e): the diagonal forced by a full-support witness is unique. Call the witness isolated if it is the entire kernel of that completion. Conditional on a witness and its forced diagonal (add an independent uniform diagonal to $A$), the induced map on the quotient by $W$ is a uniform $s$ by $(s-d)$ matrix. A union bound over lines in the quotient gives failure of injectivity at most $q^{-d}/(q-1)$. Thus the isolated count also has mean $(1+o(1))\lambda$.

For distinct isolated pairs on the same mask, $r>0$ and $b=s$ is impossible: the intersection forces the diagonals to agree at every coordinate, and one exact kernel cannot be both spaces. For $r\ge3\log_q n$, distinct masks already cost $o(1)$ extra in the geometric series (use $a\ge1$). On equal masks, restricting to $b<s$ makes the basis-matrix bound for $B_r^s$ gain a factor at most $C_q s q^{-r}/B_r=o(1)$ by choosing one zero column. Thus the normalized contribution of $r>0$ isolated pairs is at most $e^{-cn}+o(1/\lambda)$. With $r=0$ the normalized contribution is at most one. When $\lambda\to0$, the isolated factorial second moment is therefore $o(\lambda)$. The two-term Bonferroni lower bound on the isolated count and the first-moment upper bound on the unrestricted count both give $\Pr(\text{at least one witness})\sim\lambda$.

## The continuum frontier

Suppose $n_j/n\to a_j>0$ and $s_j/n_j\to x_j$. Let $H_q(x)=-x\log_q x-(1-x)\log_q(1-x)$, with its continuous endpoint values. For this exact profile, the largest admissible rank divided by $\sqrt n$ converges in probability to
$$
 \sqrt{\sum_j a_j[H_q(x_j)+x_j]}.
$$
The positive-support case follows by taking ranks below and above the threshold. If every $x_j=0$, the first moment bound shows the normalized rank tends to zero even for sublinear support. The $x_j$ terms account for the diagonal choices; the entropy terms account for the choice of conductors. For the upper bounds on the maximum, note that every full-support space of dimension at least $d$ contains a full-support $d$-space when $d\asymp\sqrt n$: the probability that a uniform $d$-space misses any active coordinate is $O_q(nq^{-d})$ by the union bound.

For deterministic positive prices $c_j$ per position, impose total cost at most $bn$. For $b>0$ the square of the limiting normalized rank is
$$
 F(b)=\max_{\substack{0\le x_j\le1\\\sum_j a_jc_jx_j\le b}}
       \sum_j a_j[H_q(x_j)+x_j].
$$
The upper bound holds uniformly because the number of profiles is polynomial in $n$; use the Gaussian binomial upper bound and $\binom{n_j}{s_j}\le q^{n_jH_q(s_j/n_j)}$. For the lower bound take a profile strictly within the budget and arbitrarily close in value to the maximizer, then round its counts. The price-constrained optimizer has
$$
 x_j=\frac{q^{1-\tau c_j}}{1+q^{1-\tau c_j}},
 \qquad F(b)=\tau b+\sum_j a_j\log_q(1+q^{1-\tau c_j}).
$$
Here $\tau=0$ once the budget covers the unconstrained profile $q/(q+1)$ in each class. Otherwise $\tau>0$ is chosen to spend the full budget. This follows by maximizing the strictly concave objective with a linear constraint. For example, in two equal ternary classes priced 1 and 2, budget $b=1/2$ gives occupancy $1/2$ and $1/4$ respectively, so $F(1/2)=1/2+(1/2)\log_3(8/3)$.

For $q=3$, in the [iterated conductor law](https://github.com/eliottcassidy2000/math/commit/ac30461b06302021d34322ace19697c23be43f85), the masks are the actually ramifying marked primes. Each nonzero witness gives rational joint exponent two and Habiro exponent at most two by [local duality](fermat_absolute_shtuka_joint_carrier_arithmetic_local_duality_20261210.md). The price classes are deterministic marks on positions. This does not identify them with the sizes of the sampled primes, prove an analytic lower bound, or assert simultaneous bounded-conductor sampling.
