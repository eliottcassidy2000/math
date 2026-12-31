# A square-root cancellation test with two disjoint lists and no weights

**PROVED equivalence.** A coloring at each scale converts the estimate for an individual disk peak to an unweighted question. The coloring can be sampled **without inspecting any signs**. With probability one the criterion below works simultaneously for all sufficiently large tables. The cancellation estimate itself is **OPEN**.

## The question in integers

Use the [table and integer sign](INTEGER.md#the-finite-table) with $j^7/16\le h\le2j^{11}$, $X=j^{11}/h$ and
$$
 b(k)=+1\quad\Longleftrightarrow\quad
                 \lfloor\sqrt{16k}\rfloor\equiv0,3\pmod4,
 \qquad b(k)=-1\ \text{otherwise}.
$$
There are $K=\lceil\log_2\lceil\log_2 j\rceil\rceil^2$ lists at each sufficiently large $j$. They stay fixed through **every** row of that table. Each list in $(X,2X]$ has at most $20\sqrt X$ members. Distinct lists have disjoint prime supports. All members are squarefree products of split primes. Write
$$
        D_i(h)=\sum_{m\in\mathcal L_i\cap(X,2X]} b(jhm).
$$
For almost every sequence of choices below, Hardy's circle conjecture is equivalent to
$$
 \boxed{\quad D_1(h)D_2(h)\le C_\epsilon j^\epsilon\sqrt X
        \quad\text{for all tested rows and every }\epsilon>0.\quad}    \tag{1}
$$
This is the number of agreements minus disagreements between two lists, with at most $400X$ comparisons. One can take *any two different lists*, even choosing them after seeing the signs, or use $|D_1(h)|\ll_\epsilon j^\epsilon X^{1/4}$ alone. It suffices to test tables on the Cassidy returns in [the original reduction](INTEGER.md#the-finite-table). One may instead use all $j$. The constants in the estimates may depend on the realized sequence.

Here is a quantitative alternative. If a smooth band at $1\le M\le t$ has height $V\ge t^\kappa$ for fixed $\kappa>0$, then for one $B\in\{M/2,M\}$ and **every** large integer
$$
       |j-J|\le J B^{-1/4}V^{1/2},\qquad J=(t^2B)^{1/12},
$$
there is a **single** row where all $K$ lists have the same sign of imbalance and
$$
                    \min_i |D_i(h)|\ge X^{1/4}V j^{-o(1)}.          \tag{2}
$$
The statement is simultaneous over all peaks, even if their positions are chosen after the lists. The lists are synchronized by the arithmetic, so one cannot multiply independent tail probabilities to preclude (2).

## Sampling rule

Use the parameters $L,l,K,\Lambda,Y$ of [the alignment argument](ALIGNED.md#a-local-envelope-for-the-full-disk) with $F=j$. For each prime $Y<p\le32j^4$, $p\equiv1\bmod4$, independently draw a uniform integer from $1,\ldots,a_p$, $a_p=\lfloor\sqrt p/\Lambda\rfloor$. A draw $i\le K$ assigns the prime to color $i$. For each squarefree $1<m\le32j^4$ all of whose primes have color $i$, independently put it in $\mathcal L_i$ with conditional probability
$$
               \gamma_m=\prod_{p\mid m}\frac{2a_p}{\sqrt p}\le1.
$$
The unconditional probability for a particular eligible $m$ in a particular list is exactly $2^{\omega(m)}/\sqrt m$. The extra draw is made once per label, shared by all rows. No signs, maxima or moment estimates enter the algorithm.

## Why the half power is exact

Write $g=r_2/4$, and $f_Y$ for the squarefree split-prime function on primes above $Y$ with weight $2^{\omega(m)}$, including 1. Put
$$
       T'_a(h)=X^{-1/4}\sum_{X<m\le2X}a(m)m^{-1/2} b(jhm),
       \qquad A=\max_h|T'_{f_Y}(h)|.
$$
The identity $T'_{a*c}(h)=\sum_d c(d)d^{-3/4}T'_a(dh)$ has **exactly the old exponent**, since $1/4+1/2=3/4$. Hence
$$
                    \max_h |T'_g(h)|=j^{o(1)} A
$$
in the sense of two-sided subpower factors by [the Euler comparison](ALIGNED.md#why-the-sparse-integer-test-suffices).

The [first harmonic extraction](INTEGER.md#isolating-the-first-harmonic) applies to $T'_g$ as well. In the unsampled sign sum replace $B^{-3/4}g(m)$ by $B^{-1/4}g(m)m^{-1/2}$. On $1\le u\le\sqrt2$ replace the multiplier by
$2\pi\phi((B/M)u^2)u^{-1/2}$. Since $u=\sqrt{m/B}$ this restores the same smooth band exactly. The weights in absolute value have changed by a factor between $1/\sqrt2$ and 1. Thus the integrated jump error is still $O(1)$ and the endpoint and normalization errors are $O_\epsilon(t^\epsilon(1+\sqrt V))$. Each indicated table has $A\ge Vj^{-o(1)}$. Conversely under Hardy, the [sharp multiplier argument](MOMENT.md#a-variable-sharp-cutoff) uses $u^{1/2}$ in place of $u^{3/2}$ with prefactor $(B/B')^{1/4}/4$ at a sharp interval $(B',2B']$. The smooth sign bounds give $A\ll_\epsilon j^\epsilon$ exactly as before.

## Simultaneous control of sampling and rounding

Condition first on the prime draws. Let $\mu_i(h)$ be the conditional mean of $D_i(h)$, and $n_i(h)$ the conditional mean list size in that row. Except with probability smaller than $j^{-a}$ for every fixed $a>0$ for large $j$, simultaneously
$$
          |X^{-1/4}\mu_i(h)-T'_{f_Y}(h)|\le A/l+2^{1/4},
          \qquad n_i(h)\le16\sqrt X .                               \tag{3}
$$
For the first inequality use the [occupied-slot estimate (4)](ALIGNED.md#the-common-sampling-argument) on $T'_{f_Y}$, with the same $p^{-3/4}$ dilation cost. The additive error accounts for dropping 1. For the second use the identical prime sampling estimate on the nonnegative sum
$$
                 X^{-1/2}\sum_{X<m\le2X} f_Y(m)m^{-1/2}.
$$
Its dilation cost $p^{-1}$ is smaller. Its starting maximum is at most 8 since $f_Y\le g$ and the number of lattice points in the disk is at most $(2\sqrt{2X}+1)^2$ with $X\ge1/2$. The conditional mean after deleting 1 can only decrease. This proves (3).

For the final independent label draws, each of the size and the signed sum, considered separately, differs from its conditional mean by at least $a>0$ with probability at most
$$
                  2\exp\{-\min(a^2/(4n_i(h)),a/2)\}.
$$
Indeed a centered signed Bernoulli of mean parameter $\gamma$ has exponential moment at real $|\lambda|\le1$ at most $\exp(\gamma\lambda^2)$ by $e^u\le1+u+u^2$ for $|u|\le1$. Use both signs and optimize with $\lambda=\min(1,a/(2n_i(h)))$. If $n_i(h)=0$, the size and the sum are both zero.

Take $a=100 X^{1/4}\sqrt{\log j}$. A nonempty row must have $X>Y/2$, so for all large $j$ this is at most $4\sqrt X$. With (3) the failure probabilities are summable even after a union bound over $O(Kj^{11})$ tests per table. The probability of any failure beyond $j_0$ tends to zero by the tail sum. Thus almost surely, eventually the size bound holds and
$$
       \max_{i,h}|X^{-1/4}D_i(h)-T'_{f_Y}(h)|
                     \le A/l+2^{1/4}+100\sqrt{\log j}.               \tag{4}
$$
For a deterministic finite version, take the first outcome in lexicographic order satisfying the size bound and (4) with $100\sqrt L$ in place of $100\sqrt{\log j}$. All comparisons are algebraic and the sample space is finite. Use empty lists if no outcome qualifies. The argument guarantees success for all sufficiently large $j$. The deterministic search can be very expensive.

At a maximizing row the right side of (4) is $o(A)$ whenever $A$ exceeds a fixed positive power of $j$. This proves (2). Under Hardy (4) instead gives the required upper bounds. Failure of Hardy forces polynomially high smooth peaks by disk truncation, and (2) violates even the one-sided test on the bounded-gap return sequence. This proves (1).

**What remains.** The independent draws account for only the last $O(\sqrt{\log j})$ in normalized error. A bias in the conditional mean persists on all the lists. Ruling that bias out uniformly in $h$ requires cancellation in the arithmetic signs.
