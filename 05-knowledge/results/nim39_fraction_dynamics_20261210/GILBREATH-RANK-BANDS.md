# Prime signs have growing dyadic rank in every power band if the edge is attained

**CONDITIONAL.** Assume the supremum $\beta$ of the real parts of the nontrivial zeros of $L(z,\chi_4)$ is attained. The input is the [compact interval limit in prime rank, §§1–3](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md), including the estimates it cites. We need no independence of zero ordinates, no hypothesis on zeta, and no assumption on Gilbreath. The [application to disjoint cuts](GILBREATH-CUT-PACKING.md) also has a different proof when $\beta>1/2$, giving an unconditional conclusion there.

Let $p_0=3,p_1=5,\ldots$ be the odd primes and $f_i=(p_i-1)/2\bmod2$. For each fixed $0<a<b<1$ and integer $K\ge2$ there are constants $R>K$, $c>0$ such that for all sufficiently large $N$, **at least $c\log N$ different dyadic widths** $B\in[N^a,N^b]$ have the following property. Among the $R$ words
$$
      (f_{jB},\ldots,f_{jB+B-1}),\qquad j=2,\ldots,R+1,
$$
some $K$ are pairwise at Hamming distance at least
$$
                          c\, B^\beta(\log B)^{\beta-1}.             \tag{1}
$$
Thus the matrix of adjacent row XORs has binary rank at least $\lceil\log_2 K\rceil$. Indeed all rows lie in one affine translate of the span of these XORs. Changing fewer than (1) entries of the rectangle in total still leaves the $K$ rows distinct.

This gives arbitrarily large fixed ranks in **every** such band. The constants depend on the requested rank. There is no claimed explicit rate for the rank as a function of $N$.

## Why vary the exponent of the width?

A compact rank limit at one fixed scale might repeat large parts of itself. To rule out a fixed bound on the number of block shapes we vary the scale continuously *inside a single limiting function*. A rotation on the zero frequencies can have resonances at powers of two. The extra factor $\log B$ in the prime value at rank $B$ supplies the needed continuous variation even in that case.

For $S(j)=\sum_{i<j}(-1)^{f_i}$ and real $X$ large put $M=X/\log X$ and $K_X=X^\beta/\log X$. We use two consequences of the cited compactness proof.

1. Whenever $X^{i\gamma}\to\omega_\gamma$ for all rightmost ordinates, $S(\lfloor Mt\rfloor)/K_X$ converges strongly on compact subintervals of $1<t<\infty$ in $L^2$ to
   $$
       F_\omega(t)=t^\beta\left(-{\bf1}_{\beta=1/2}
                 -\sum_{\Re\rho=\beta}\omega_{\Im\rho}\,t^{i\Im\rho}/\rho\right).
   $$
   The sum uses multiplicities and local $L^2$ convergence. For arbitrary phases the same series defines a locally square-integrable function on $t>0$, by the same square-summable unit-bin bounds in logarithmic coordinates.
2. $F_\omega$ cannot be affine almost everywhere on any entire tail. In fact the filter in §3 of the cited proof forbids this on every sufficiently large fixed-ratio window, uniformly over phases. Multiplying the argument by a constant merely rotates the phases and scales the function.

Suppose the result fails. Fix $a,b,K$ and take $N_\ell\to\infty$ for which the fraction of successful widths goes to zero even with $R_\ell\to\infty$ rows and distance threshold (1) with $c_\ell\to0$. This follows by taking $R_\ell=K+\ell$, $c_\ell=1/\ell$ in the negation. Write $L_\ell=\log_2 N_\ell$. Extract a common subsequence so that
$$
                 (L_\ell\log 2)^{i\gamma}\to\omega_\gamma
$$
at every rightmost ordinate.

Fix **any** $v\in(a,b)$. Among the unsuccessful widths $2^{k_\ell}$ we may arrange
$$
        k_\ell/L_\ell\to v,\qquad 2^{i\gamma k_\ell}\to1
                      \quad\text{for every such }\gamma.            \tag{2}
$$
For a finite frequency list and a fixed tolerance, returns of the simultaneous rotation to a neighborhood of the identity have bounded gaps. Its orbit closure is a compact group covered by finitely many translates of that neighborhood by orbit points. Applying this cover to each power gives a return a bounded distance away. Hence every fixed open band about $v$ contains a positive proportion of returns among all $L_\ell$ exponents for large $\ell$. Excluding $o(L_\ell)$ successful exponents cannot remove them all. Diagonalize over smaller bands and neighborhoods and longer frequency lists. The chosen exponents may depend on $v$, while $\omega$ stays the same.

Solve $X/\log X=B=2^{k_\ell}$ using the large root. Then
$$
       X=(1+o(1))\,2^{k_\ell} k_\ell\log 2,\qquad
       K_X\sim B^\beta(\log B)^{\beta-1}.
$$
By (2) the phases converge to $\omega_\gamma v^{i\gamma}$. The limiting profile on $t>1$ is therefore $v^{-\beta}F_\omega(vt)$.

## Repeats at a continuum of scales force a straight segment

For any $K$ different fixed integers $j\ge2$, some pair $i<j$ among them must satisfy
$$
       F_\omega(v(j+t))-F_\omega(v(i+t))
                    =\text{constant for almost every }0<t<1.        \tag{3}
$$
Indeed a pair of the sampled blocks has distance $o(K_X)$ along a further subsequence, and we can keep the pair fixed. For the two cumulative sums at the same relative position, their difference varies by at most twice that many disagreements over the whole block. Strong $L^2$ convergence passes this to a constant difference. The constant need not be known in advance. This holds for each $v$, with the pair allowed to depend on $v$.

Write $F=F_\omega$. There are arbitrarily large points where $F$ is not affine almost everywhere in any neighborhood. Otherwise overlapping affine neighborhoods make $F$ affine on a tail. Pick $K$ such points bigger than $4$, separated by more than two. Choose $v_0\in(a,b)$ avoiding all grid coincidences for the chosen points. Each is then strictly inside a different interval $(v_0 j,v_0(j+1))$, $j\ge2$. On some open interval about $v_0$ the same indices still enclose the same points strictly.

For each fixed pair, the set of $v$ satisfying (3) is relatively closed there. Dilations and translations vary continuously in local $L^2$ by approximation by smooth functions, and constants are a closed subspace. A finite union of these closed sets covers the interval, so one pair works on an open subinterval. Fix an interior $v_*$ of that subinterval. On a common neighborhood $U$ of the chosen point in block $i$, we have, for every $v$ close to $v_*$,
$$
                  F(x+(j-i)v)-F(x)=C(v) \quad\text{a.e. on }U.
$$
Different exceptional sets for different $v$ cause no problem. Differentiate in $x$ as distributions. The translates of $F'$ all equal $F'$ on $U$. Differentiating the translated distribution in $v$ at $v_*$ gives $(j-i)F''(\cdot+(j-i)v_*)=0$ there. The identity at $v_*$ now gives $F''=0$ on $U$. This contradicts the choice of the point. This proves (1).

## What this forces on an individual path

Let the absolute difference triangle start from half-gaps between these primes. Fix $0<\delta<1$, a target at depth $n$ and column $0\le x\le n^{1-\delta}$. Use $N=n$ and $1-\delta<a<b<1$. All the rectangles above lie inside the interior prime labels of the target for large $n$. For a backward route, consider only dates $j>n^{1-\delta}$. Uniformly over routes the following count tends to infinity, subject to the same spectral hypothesis.

* On straight steps count an odd skipped sibling.
* On turns count an odd **retained** parent.

Indeed the [delayed interpolation](GILBREATH-TURN-RANK.md) has one translated or reflected Lucas mask per counted step. Masks of order at most $n^{1-\delta}$ have period dividing $B$ and vanish on taking adjacent row XORs. The top term vanishes on the interior, and each other term costs rank at most two by splitting its carry. Thus the count is at least $\lceil\log_2 K\rceil/2$. In particular the number of actual odd payments **plus turns at odd active sites beside an even sibling** must diverge in this late segment. For a four-payment winner all but at most four counted steps skip zero. A parity-changing turn with an odd skipped sibling need not be counted.

For the [positive stages on that same winner](GILBREATH-SWITCH-RANK.md), (1) of the linked proof forces unboundedly many switches in stages **ending** after $n^{1-\delta}$. More generally an arbitrary dyadic-periodic background of period at most $n^{1-\delta}$ and any bounded number of translated Lucas masks cannot fit the prime prefix, even with $o(n^{a\beta}(\log n)^{\beta-1})$ substituted bits. These consequences allow a moving interior origin and discard all the earlier orders for free. The unsigned count of payments alone is still open. A turn from an odd parent beside zero can preserve the height exactly.
