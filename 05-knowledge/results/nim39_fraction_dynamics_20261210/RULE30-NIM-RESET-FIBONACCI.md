# What Fibonacci growth costs a periodic Rule 30 center

**PROVED with a finite-exact certificate.** For every $p\ge182$, at least
$$
     3260499528476042183397732\,(13/8)^{p-182}
$$
distinct length-$p$ words are impossible periodic tails at any fixed column of any Rule 30 row with a leftmost black cell. Onset is unrestricted. Since $13/8$ exceeds the golden ratio, the growth beats the count of length-$p$ strings without adjacent ones. This comparison of counts does not exclude every such string. The bound improves the [fixed eight-site count](RULE30-NIM-RESETS.md). The single-seed center problem remains **OPEN**.

The same construction gives a **center-only inequality** on every pair of eligible cut widths. A large rank at the neighbor can evade transfer only by using large uncertainty sets in the eastern observer. We retain which dates could still hide that rank.

## A moving observer

Write $c_t=a_t(0)$, $m_t=(1-c_t)a_t(1)$ and $W_t=(c_t,m_t)$. East of the observed site keep a common prefix of $d\le9$ known bits and a nonempty set of possible five-bit continuations. Beyond these sites allow everything. Initially the prefix is empty and all continuations are possible.

At each tick mark a date uncertain if $c_t=0$ and $d=0$. Otherwise $m_t$ is known, even if the adjacent bit itself is masked. For each permitted word $z$ of $d+5$ sites, nearest in the low bit, allow both values of the next bit and apply Rule 30, keeping the first $d+5$ sites. Take the longest common prefix of the outputs, capped at nine. Retain the set of all possible next five bits, appending arbitrary bits when the known window falls short. The observer is deterministic given the center. The represented set always contains the actual right half, by induction. Widening can lose a deduction and can never invalidate a certified read. Compare the [sliding shield](../../../research/rule30-sliding-shield.md) that moves permanently past an alternating pair under a black driver. Here the prefix can grow or shrink, and carries the actual common bit string.

## Two rank inequalities for the actual seed

Use blocks of $w$ consecutive times with any chosen starts. Restart the observer from scratch on each center block. For a distinct block $g$ let $U_g$ be its uncertain dates relative to the start, and $n_g$ its multiplicity. In the paired matrix of blocks of $W$ keep one representative of each $g$ and subtract it from all other rows of that type over $\mathbb F_2$. Each difference lives in the $m$ coordinates on $U_g$ only.

Let $\nu$ be the maximum number of nonattacking rooks on the board with $n_g-1$ copies of support $U_g$ for each $g$. Let $R$ denote binary rank with vector entries flattened. An invertible minor needs a matching in its support. Hence
$$
 R(W)\le \#\{g\}+\nu\le 2^{R(c)}+\nu.                               \tag{1}
$$
All terms on the right are computable from the center alone. For nested supports this is a Ferrers board after column reordering. If its $h$ row lengths increase weakly as $b_1,\ldots,b_h$, the matching size is $\min_{0\le j\le h}(h-j+b_j)$ with $b_0=0$. The first $j$ rows share $b_j$ columns. Conversely skipping the first $\max_j(j-b_j)$ rows leaves a greedy matching. For general supports sorting lengths alone would lose the intersections.

Take starts $w,2w,\ldots,(M+1)w$. Write $R_w,\nu_w$ for this choice and $L=1+\lfloor\log_3(M/2)\rfloor$. By [the neighboring cuts theorem](../../../research/rule30-neighboring-cuts.md) the paired matrix has large rank at one of $w=k,k+s$ whenever $M\ge2$, $s\ge1$, $k\ge s(2M^2+2^{M^2})$. The OR observation there is $c_t\oplus m_t$, an invertible linear coordinate change. Thus
$$
 2^{R_k(c)}+2^{R_{k+s}(c)}+\nu_k+\nu_{k+s}\ \ge\ (L+1)/2 .
$$
For example $k=8^j,\ s=1,\ M=\lfloor\sqrt{j}\rfloor$ work for large $j$. Along any subsequence where $(L+1)/2-\nu_k-\nu_{k+1}$ tends to infinity, the center has unbounded cut rank. A fixed eventual period would bound both ranks by the period. We have no such estimate on the rooks for the actual infinite orbit.

**Shorter shifts give a second test.** Use all $n$ starts $0,\ldots,n-1$ with width $n$. All $n$ paired words are distinct by [left-edge inversion](RULE30-NIM-SEAMS.md#proof-of-gluing). Group $U_g$ into chains by linking successive uncertain dates when they are consecutive or when separated by just one black date. Write $l_1,l_2,\ldots$ for the sizes of the chains, including singletons. Then
$$
 n_g\le B(g)=\prod_j F_{l_j+2},\qquad
 R(c)\ge \log_2 n-\log_2\max_g B(g),                              \tag{2}
$$
where $F_1=F_2=1$. Indeed along a white-white link a one at the neighbor stays one. Along a white-black-white link a one stays one then falls to zero. Thus each link forbids one of $10,11$. With partial counts $(a,b)$ ending in zero and one the next counts are $(a,a+b)$ or $(a+b,a)$. Starting at $(1,1)$, after $l-1$ links the larger and smaller counts are at most $F_{l+1},F_l$ by induction. This proves (2), since $n=\sum_g n_g$. One can use the exact ordered recurrence instead. On an all-white chain the number is only $l+1$, while on all spacing-two links the relaxation gives all independent sets of a path. Actual trajectories have further restrictions, as in the [alternating center calculation](../lagrange_rule30_alternating_center_boundary_capacity_20261211.md).

## Forced walks and the simplex diagonal

Keep only transitions on which the visible bit is known. Forty-seven black ticks from the full initial set reach a state $S$ fixed by one more black tick. The forced graph reachable from $S$ has $1,011,764$ vertices. Let $A$ be the adjacency matrix with label multiplicity, $e_S$ the unit column and $v=A^{135}e_S$. The [integer checker](fibcenter_reset.cpp) verifies
$$
   v>0,\qquad v_S=3260499528476042183397732,\qquad 8Av\ge13v .
$$
Run from this directory with a compiler supporting unsigned 128-bit integers. The explicit bound $2^{120}$ is checked at each step before using the next iterate.

~~~sh
c++ -std=c++17 -O3 fibcenter_reset.cpp -o /tmp/fibcenter
/tmp/fibcenter
~~~

Prepend the 47 black ticks to each length-$(p-47)$ loop at $S$. Each word determines its own walk, and the observed $m$ is determined from the outset on every repetition. A periodic tail would then make both coordinates periodic, impossible by the leftmost moving black cell. Loop counts at length $135+n$ are $(A^n v)_S\ge(13/8)^n v_S$, proving the claimed bound. Removing imprimitive words costs at most $\sum_{d\le p/2}2^d$. Hence this also gives $\Omega((13/8)^p/p)$ forbidden primitive necklaces.

Here is the Fibonacci comparison directly on the graph. The same certificate implies
$$
 A^2v-Av\ \ge\ (5/8)Av\ \ge\ (65/64)v.
$$
Thus, for $n=p-182$, the forbidden count is at least
$$
             v_S\sum_{j=0}^{\lfloor n/2\rfloor}
                    \binom{n-j}{j}(65/64)^j.                         \tag{3}
$$
Indeed this polynomial in the domino weight satisfies the two-step recurrence above with initial values one. Removing the weight gives $F_{n+1}$. The same simplex coefficient counts the $j$ separated domino starts on $n$ cells. If they are $1\le x_1<\cdots<x_j\le n-1$, subtract $2i-1$ from $x_i$ to obtain a nondecreasing sequence in $[0,n-2j]$, a Ferrers shape in a $j$ by $n-2j$ rectangle. Summing ordinary Pascal rows instead gives $2^n$ and drops the separation condition. Formula (3) is a weighted counting inequality. It does not assign a physical domino to a specified black or white tick.
