# One dyadic difference table for the three Rule 30 problems

Take the [three prize questions](https://rule30prize.org/) on the center of the single black seed. Put
$$
 B_i(t)=c(t)\oplus c(t+2^i),\qquad t,i\ge0.
$$
**PROVED equivalences.** One can ask all three questions of this table.

1. Nonperiodicity is equivalent to **linear independence over $\mathbb F_2$** of its columns, even after deleting any finite initial stretch of rows.
2. Balance is equivalent to vanishing **mean squared bias of sparse XOR samples of the table** on each fixed family of dyadic blocks, with the mask banks specified below. There is a sharp threshold for this test to work for every binary input. At $d$ binary digits, any budget growing faster than $d$ suffices. No $O(d)$ budget suffices, even with arbitrary nonuniform weights. The masks can all have one of **two adjacent** Hamming weights.
3. Computing a requested entry of the table at cost scale $t+2^i$ is equivalent to computing the center at that scale, for each of the three time classes in the [one-tape formulation](RULE30-NIM-QUERIES.md). For this question alone, even just the entries $t<2^i$ suffice.

**OPEN.** None of the three corresponding infinite statements is established here for Rule 30. The optimality assertion in part 2 concerns a specified universal sampling test, not the runtime of a machine computing one cell.

## The physical entries

With $a_t(x)$ the evolving bits, define $U_0(t,x)=a_t(x)a_t(x+1)$ and recursively, with $h=2^i$,
$$
 U_{i+1}(t,x)=U_i(t+h,x)\oplus U_i(t,x-h)\oplus U_i(t,x)\oplus U_i(t,x+h).
$$
In this note the subscript on $U$ is the **logarithm** of the duration. These are coefficients of the block current of [THM-4210](../../../01-canon/theorems/THM-4210-rule30-lossless-dyadic-block-current-cartier-tree.md). Applying the three-term linear part over two equal durations cancels cross terms in pairs. Thus
$$
       B_i(t)=a_t(-2^i)\oplus a_t(2^i)\oplus U_i(t,0).                \tag{1}
$$
The first two terms vanish for $t<2^i$. In particular the time question can be transferred entirely to the current of actual adjacent collisions. Computing that current quickly is still required.

**VERIFIED in Lean 4.30.0.** [Rule30NimCurrent.lean](Rule30NimCurrent.lean) proves the general spacetime identity giving (1) and the mixed second-difference identity used in [the four-read criterion](RULE30-NIM-HESSIAN.md), for every history satisfying the Rule 30 recurrence. Run `lean -o /tmp/Rule30NimCurrent.olean Rule30NimCurrent.lean` here. The two axiom reports list only `propext` and `Quot.sound`. The equivalences below are mathematical proofs, outside that formalization.

## 1. Nonperiodicity as binary rank

If a finite nonempty XOR of columns vanishes for all $t\ge T$, take its largest index $i$. The term $c(t+2^i)$ occurs just once. Thus the next bit is determined by the preceding $2^i$ bits, and the resulting finite-state orbit eventually repeats. Conversely, for a sequence periodic after $T$ with period $p$, all columns belong to a space of dimension at most $T+p$. In fact their tails have at most $p$ distinct types. This proves the equivalence for every binary sequence. The argument works on **any infinite subsequence of distinct lags** in place of the powers of two.

Consequently it suffices for Problem 1 to exhibit unbounded binary ranks of finite submatrices of (1). One may restrict to the region $t<2^i$ to seek witnesses that use only $U_i$. The converse need not survive that restriction. For the parity of the binary digits of time, all such entries equal one, even though the sequence is nonperiodic. Indeed adding $p$ to $2^m-p$ gives $2^m$, while the digit sum of $2^m-p$ equals $m$ minus the digit sum of $p-1$ and changes parity with $m$.

## 2. Balance from sparse Nim samples

Let $d$ vary. Give the $d$-bit masks a probability distribution $\mu_d$ independent of the sequence. For $A\ge0$ put $t=A2^d+x$ with $0\le x<2^d$. To read a mask $u$, start at $t$ and flip the selected time digits one by one. For a flip at position $i$ XOR in $B_i$ at the **smaller** of the two adjacent time addresses in this walk. The result $D_u(t)$ is independent of the order, since intermediate center bits cancel in pairs. In particular $D_u(t)=c(t)\oplus c(t\oplus u)$. Define
$$
 E_{d,A}=2^{-d}\sum_{x<2^d}
          \left(\mathbb E_{u\sim\mu_d}(-1)^{D_u(A2^d+x)}\right)^2 .
$$
Equivalently $E$ is the mean sign of the XOR of two independent sampled answers at the same origin. It is a nonnegative number. The test requires
$$
               E_{d,A}\ \longrightarrow\ 0
                 \quad\text{for each fixed integer }A\ge0.             \tag{2}
$$
The budget counts masks per origin. We still average over **all** origins of the block.

### Exactly which mask banks work?

For a nonzero binary character index $s$ let $\nu(s)$ be the position of its least significant one. Write
$\chi_s(u)=(-1)^{\langle s,u\rangle_2}$ and
$\widehat\mu_d(s)=\mathbb E_{\mu_d}\chi_s$.
The following condition is necessary and sufficient for (2) to be equivalent to balance for **every** binary sequence:
$$
 \lim_{K\to\infty}\limsup_{d\to\infty}
       \max_{s\ne0,\ \nu(s)<d-K} |\widehat\mu_d(s)|=0.                 \tag{3}
$$
A maximum over an empty set is zero. The top $K$ digits are special because balance controls every fixed subdivision of the index interval. Standard [small-bias spaces of Naor and Naor](https://epubs.siam.org/doi/10.1137/0222053) aim for small bias against all nonzero characters. Here some bias at the very top may remain.

**Proof.** Let $f(x)=(-1)^{c(A2^d+x)}$ on the binary cube with normalized counting measure. Walsh orthogonality and the cancellation of the unsampled sign in the square give
$$
       E_{d,A}=\sum_s \widehat f(s)^2\,\widehat\mu_d(s)^2.             \tag{4}
$$
The $s=0$ term is the squared block bias. If (2) holds then every fixed block has vanishing bias. This implies balance on arbitrary prefixes. For $2^k\le N<2^{k+1}$, partition the prefix into blocks of length $2^{k-K}$ plus a remainder of relative size at most $2^{-K}$. First let $k$ tend to infinity with $K$ fixed, then increase $K$.

Conversely balance gives vanishing bias on every fixed block by subtracting two prefix sums. For fixed $K$, the characters depending only on the top $K$ digits are constant on the $2^K$ subblocks. Their total energy in (4) tends to zero. The rest is bounded by the squared maximum in (3), since $\sum_s\widehat f(s)^2=1$. This proves sufficiency.

If (3) fails, choose increasing $d$ and masks $s_d$ with $d-\nu(s_d)\to\infty$ but $|\widehat\mu_d(s_d)|$ bounded away from zero. On those shells $[2^d,2^{d+1})$ use the signs $\chi_{s_d}(x)$. On all other positive-width shells use alternating signs. Each complete shell sums to zero. Within a selected shell each prefix sum has magnitude at most $2^{\nu(s_d)}$, because successive runs in aligned pairs of that length cancel. Hence the whole sequence is balanced. Yet (4) fails (2) at $A=1$. This proves necessity.

### Sharp size and weight

A sequence of positive support budgets $m_d$ allows (3) iff $m_d/d\to\infty$.

**Lower bound.** Condition (3) implies vanishing maximum bias on nonzero characters supported in the lowest $\lfloor d/2\rfloor$ digits. If $m_d\le Cd$ along a subsequence, form $L=2^{\lfloor d/2\rfloor}$ unit vectors
$$
       v_s=(\sqrt{\mu_d(u)}\,\chi_s(u))_{u\in\operatorname{supp}\mu_d}
$$
for these low character indices including zero. Their absolute pairwise inner products are $\le\epsilon_d\to0$. Take $r=\lfloor\alpha d\rfloor$ with a small fixed $\alpha>0$. The Gram matrix of the tensor powers $v_s^{\otimes r}$ has trace $L$ and squared Frobenius norm $\le L+L^2\epsilon_d^{2r}$. Thus by Cauchy its rank is at least $L/(1+L\epsilon_d^{2r})\sim L$. On the other hand the symmetric monomials give rank at most
$$
        \binom{m_d+r-1}{r}\le (e(Cd+r)/r)^r.
$$
For sufficiently small fixed $\alpha$, the latter is $<2^{d/3}$ for large $d$, a contradiction. This proof permits nonuniform weights.

**Upper bound.** There is even a distribution with two adjacent mask weights from which to sample. For an even number $D$ of digits the uniform middle layer has bias $\lambda_w=0$ at odd character weight $w$, and at $w=2l$ it has bias
$$
        \lambda_{2l}=(-1)^l\binom{D/2}{l}/\binom D{2l}.
$$
Sum over characters of weight $w$ at any middle-layer point and take the coefficient of $z^w$ in $(1-z^2)^{D/2}$ to see this. On $0<w<D$ the absolute values are at most $1/(D-1)$, by the successive even-weight ratio $(2l+1)/(D-2l-1)$.

* For odd $d$, project the middle layer in $D=d+1$ onto $d$ digits. This gives weights $(d-1)/2,(d+1)/2$ and all nonzero biases at most $1/d$ in magnitude.
* For even $d$, start in the middle layer of $D=d$ and with probability $1/2$ delete a uniformly chosen one. This gives weights $d/2-1,d/2$. For a character of weight $w>0$ the new bias is $(1-w/d)\lambda_w+(w/d)\lambda_{w-1}$. Indeed given a mask the expected multiplier is one minus the fraction of its ones in the character support. Expand each such digit as $(1-\chi_{e_i})/2$ where $e_i$ has just digit $i$ set. This kills the full-parity exception and bounds all nonzero biases by $1/(d-1)$ for $d\ge2$.

Take $m_d$ independent masks from this law and use their empirical frequencies. For each character the probability of a deviation from its mean by at least $\epsilon$ is at most $2\exp(-m_d\epsilon^2/2)$. Indeed the log moment generating function of a centered sign has value and derivative zero at zero, and second derivative at most one by the variance under exponential tilting. Apply the exponential bound to both tails. A union bound over $2^d$ characters gives a choice with maximum deviation at most $2\sqrt{(d+1)/m_d}$. Thus (3) holds, even uniformly over all nonzero characters. One may choose a deterministic multiset by minimizing maximum nonzero bias among the finite candidates. No efficient search is asserted.

**Finite error, uniform over all input sequences.** For the chosen bank at $d\ge2$ let $b_{d,A}$ be the mean of the center signs on the block. Formula (4) gives
$$
 0\le E_{d,A}-b_{d,A}^2
 \le (1-b_{d,A}^2)
   \left(\frac1{d-1}+2\sqrt{\frac{d+1}{m_d}}\right)^2.
$$
For the full two-layer law drop the square-root term. For example, if $E_{d,A}$ is well above the squared tolerance, that observation alone certifies a real imbalance on the block. This addresses the converse direction that can fail in a cancellation test.

**Two layers are necessary** if the number of layers is to stay as small as possible. Any one layer has full-parity bias of magnitude one, and full parity has $\nu=0$. More generally (3) forces expected mask weight $d/2+o(d)$ by applying it to the individual digits and discarding the bounded high group. This rules out using only a bounded number of flips per mask in this *equivalence*. The [four-read test](RULE30-NIM-HESSIAN.md) gets by with two flips on each axis because it is only sufficient and uses a different observable.

## 3. The same time budget

Use the [kit model and time classes](RULE30-NIM-QUERIES.md). Supply $t,i$ in binary with a delimiter and use $m=t+2^i$ as the size parameter in the time bound. A center machine answers $B_i(t)$ with two calls. In the reverse direction start at $t=0$ with the known bit $c(0)$. Read the set bits of $n$ **from least to most significant**. At each such $i$ XOR in $B_i(t)$, then advance $t$ to $t+2^i$. This uses only $t<2^i$, hence only the center collision entries in (1), and ends at $c(n)$.

Ordering the calls matters. For $n>0$ the sum of their size parameters is at most $\sum_{i\le\lfloor\log_2 n\rfloor}2^{i+1}<4n$. Thus an $O(m+1)$ entry algorithm gives an $O(n+1)$ center algorithm. For $o(m)$ split at a fixed threshold and bound the remaining calls by $\epsilon$ times that sum. For $m^{o(1)}$, even the number of calls is $n^{o(1)}$. Index preparation costs polynomial time in the number of digits, including writing $2^i$. As in [the five-query proof](RULE30-NIM-QUERIES.md), a product alphabet and marked visited interval permit clearing each work track and returning to the origin in linear time in that call's steps plus input length. The same estimates cover the forward direction. This transfers existence of algorithms in each class in both directions, without a unit-cost oracle assumption.

The three tasks demand different information about the same physical table. A rank witness in the collision-only triangle could settle nonperiodicity. A sharp balance test needs genuinely spread-out masks. An evaluator would have to compute the collisions without constructing the whole diagram.

## What the seed actually supplies

**FINITE-EXACT.** All 23 columns $0,\ldots,22$ are independent already on the 24 rows $0\le t\le23$. Restrict to columns $5,\ldots,22$ and rows $0\le t\le18$. The rank is 18, and now **every entry is just a collision current**. Columns $6,\ldots,22$ on $0\le t\le16$ give a nonsingular $17\times17$ binary matrix entirely inside that region. These particular witnesses are finite. They give no lower bound diverging with scale.

Run `python3 -B rule30_nim_table.py /path/to/bits` here, using the byte file from [the prefix instructions](RULE30-NIM-HESSIAN.md#reproduction). The [script](rule30_nim_table.py) finds the first prefix attaining full rank on each indicated column interval by binary elimination. It also checks dyadic collision reconstruction through age 255, both layer constructions through 16 digits, and the squared mask identity (4) for $1\le d\le8$ and $0\le A\le3$ by walking the actual bit flips.
