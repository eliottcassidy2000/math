# Sparse Sierpiński tests cannot supply enough different block means

**CONDITIONAL on $\beta<1$**, where $\beta$ is the supremum of real parts of nontrivial zeros for $\chi_4$. The new case here is an **unattained** supremum strictly between $1/2$ and 1. The number of masks can be any fixed integer. This argument concerns how many different **digit positions** they inspect. The [three-mask theorem](GILBREATH-SURVIVING-ARC.md) is unconditional and allows dense digit lists.

Fix $0<a<b$ and $k\ge1$. Suppose the actual signs on consecutive odd prime ranks $N^a\le i\le N^b$ can be written
$$
 \chi_4(p_i)=F_{i\bmod d}(A_1(i),\ldots,A_k(i)),\qquad
 A_j(i)=[(i-c_j)\mathbin{\&}M_j=M_j].
$$
Here $d\le N^a$ is dyadic, the $M_j$ are nonnegative integers, the $c_j$ are arbitrary integers and each $F_r$ is an arbitrary sign table. All data may change with $N$. A bit $H$ is indexed by its value $2^h$. At a bit required by more than one $M_j$, call the tests aligned if their shifts agree modulo $H$. The corresponding half-periods are identical or complementary.

For every fixed $a<u<v<b$, if **all shared tests** in $[N^u,N^v]$ are aligned, the number of distinct tested positions there must be $\gg_{k,u,v}\log N$ for all sufficiently large $N$. Disjoint lists are allowed. Thus a bounded number of sparse masks would have to share bits with genuinely different cuts in **every** internal power band. Here sparse means $o(\log N)$ positions. A fixed number of extra run indicators anywhere is harmless by the [boundary deletion argument](GILBREATH-TWO-MASKS.md#from-masks-back-to-payments), taking a smaller fixed band on a subsequence.

This applies to a winner with short odd intervals and boundedly many assigned late exits by the [common-origin formula](GILBREATH-EIGHT-NIM.md#the-high-bits-cost-at-most-three-times-the-exit-weight). It is a constraint on the binary expansions of the common masks associated to the dates. The number of their set bits, the number of one-runs and the number of positive payments are distinct.

## Two input estimates and a finite-dimensional observation

At an attained edge the [rank-band proof](GILBREATH-RANK-BANDS.md) already excludes such a fixed table. Indeed at any much larger dyadic width than $d$, each test on aligned blocks takes one of at most four low words according to which of the two sides of its single borrow cut passes the high test. Thus there are at most $4^k$ different rows. Use an internal power band so the fixed number of tested blocks lies inside the given interval.

Suppose now $1/2<\beta<1$ and the edge is unattained. Write $T=N^t$ for fixed $t>0$. In $[T,2T]$ the largest absolute interval sum of the signs is $T^{\beta+o(1)}$ by [prime-sign oscillation](GILBREATH-AUTOMATIC-PATHS.md#unattained-edge-forbids-a-compact-nonconstant-profile). Moreover for each fixed $\epsilon>0$ an interval of length $\le T^{1-\epsilon}$ has sum $O(T^{\beta-\kappa})$ for some $\kappa>0$. We explain precisely which part of [the short-block estimate](GILBREATH-CUT8.md#the-scale-distinction) is needed.

Choose $1/2<\sigma<\beta$ and $d_0<1$ with the zero count above $\sigma$ bounded by $O(V^{d_0})$ up to height $V$, as in [the local estimate](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line). For small fixed $\epsilon'<\min(\epsilon,1/10)$ the short-interval count there covers our ranks by a prime-value interval of length $Y^{1-\epsilon'}$ at scale $Y\asymp T\log T$. The explicit-formula dyadic tail calculation in the linked short-block proof bounds any subinterval sum by
$$
 O\big(Y^{\sigma+o(1)}+Y^{\beta-(1-d_0)\epsilon'+o(1)}\big).
$$
The summation uses only $d_0<1$. The stronger assumption $d_0<1-\beta$ in that note is needed there to compare sums at a **fixed block length across different prime scales**. Here we ask only for a saving relative to the ambient oscillation.

For a real vector $z_N$ of fixed dimension $D$, at most $D$ distinct real numbers $\lambda_j$ can be realized **simultaneously** as
$$
                     |v_{j,N}\cdot z_N|=N^{\lambda_j+o(1)}
$$
by rational row vectors whose numerators and denominators are $N^{o(1)}$ in absolute value. Indeed, order the exponents increasingly. If a row is in the span of its predecessors, a nonsingular minor and Cramer's rule express it using coefficients of magnitude $N^{o(1)}$ since the dimension is fixed. That contradicts the strictly larger exponent. This is where keeping the size of the rational coefficients matters.

## A decomposition into complete periods

Argue along a sequence of putative representations with $o(\log N)$ tested positions in the band. Increase $d$ to the least dyadic at least $N^u$, absorbing lower digits in the tables. On a smaller fixed internal band all tests above $N^v$ may be taken constant. For each mask these bits have a common translated boundary grid with spacing above $N^v$, so at most one location needs avoiding per mask. Pass to a subsequence choosing a common subband. Freeze the failed high lists to constant zero.

Let $z_N$ list the $2^k$ table means, one for each Boolean pattern, averaged over all $d$ residues. For any subcollection of the remaining test levels, with arbitrary other levels already fixed, the mean over a complete common period is
$$
                          v\cdot z_N .                             \tag{1}
$$
Here $v$ is a probability vector with denominator dividing $2^s$ for $s$ distinct tested levels still active. Indeed fix $i\bmod d$ and expose the higher digits from low to high. Each tested digit is fair after the borrow determined by the lower digits. Aligned tests at the same level request that same fair bit or its complement. This gives the same law at **every** low residue, including when the shift crosses zero. A shared bit with an unrelated phase can introduce a denominator as large as the full period, which would invalidate the small-coefficient argument.

Consider any interval of ranks in the smaller band. Partition it into consecutive pieces as follows. With largest remaining tested bit $H$, take the longest initial segment of length divisible by $2H$. If nonempty it has a mean of form (1). On the remainder, of length less than $2H$, freeze the tests at $H$ by cutting at their boundaries. There are at most $2k+1$ resulting intervals. Repeat without this bit on each of them. With no high bits left remove complete $d$-periods, leaving one interval shorter than $d$. There are in total at most $(2k+3)^{s+1}=N^{o(1)}$ pieces. This bound counts **occurrences**, so even partial periods on opposite sides of a seam are accounted for.

For $2^k+1$ distinct fixed $t$ in the smaller band choose intervals attaining oscillation inside $[T,2T]$. On each, some piece just constructed has absolute sum $T^{\beta+o(1)}$ by the triangle inequality and the common upper bound. Its length is $T^{1+o(1)}$ by the short-subinterval saving. In particular it is a complete-period piece, since $d$ is power smaller. Now (1) gives
$$
                  |v_{t,N}\cdot z_N|=N^{-(1-\beta)t+o(1)}
$$
with small rational coefficients. These exponents are all distinct, contradicting the dimension bound with $D=2^k$. This proves the assertion.

**Boundary.** At $\beta=1$ all these exponents coincide. If many tested levels are present the number of pieces and the determinants can both have power size. At a single shared level $H$ with shifts 0 and 1 the joint probability is $(H-1)/(2H)$, so even one unaligned coincidence can introduce a large denominator. The [whole-arc argument](GILBREATH-SURVIVING-ARC.md) avoids this cost for two exposed tests by retaining the actual signed mass of the arc.
