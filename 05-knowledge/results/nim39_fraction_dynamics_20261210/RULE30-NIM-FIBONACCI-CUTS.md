# Two ways of summing the simplex array force a rank dichotomy

**PROVED for the single seed.** On each sufficiently large binary scale $k$, use two aligned cuts of time. One splits binary digits and the other splits Zeckendorf digits. For either the center with its visible neighbor or the three collision bits, their combined binary rank is at least $\tfrac12\log_2 k-O(1)$. Even the levels $k=1,2,4,8,\ldots$ suffice. The estimate uses the first $O(2^{3k/2})$ dates. The ordinary shift rank of one column and the signed fourth moment of a cut are different questions.

There is a quantitative test for transferring this to the center alone. If the center is eventually periodic, almost all the required rank has to survive **on linear combinations annihilating the center packets**. This last exclusion is **OPEN**. A sparse counterexample below shows why two low ranks by themselves cannot characterize periodicity.

## The two cuts are the two simplex sums

Take $S_r(x)=\binom{x+r-1}{r}$. On $l$ sites the count at weight $r$ is $S_r(l-r+1)$ with no constraint and $S_r(l-2r+2)$ with one blank required between marks. Within the respective legal weight ranges these sum to $2^l$ and $F_{l+2}$. The map subtracting the previous number of marks from each position gives the [Ferrers count](../color_ferrers_ropes_tournament_seams_20261203/README.md). The marked positions tell us how to cut **the same chronological word** in two ways.

Put $m=2^k$, and choose $j$ minimal with $F_{j-1}\ge2m$ and $F_2=1,F_3=2$. The binary blocks have length $m$. The Fibonacci tiles start at
$$
 S(n)=F_{j-1}n+F_{j-2}B(n),\qquad
 B(n)=\lfloor\alpha(n+1)\rfloor,\qquad \alpha=(\sqrt5-1)/2.
$$
Indeed shifting the Zeckendorf marks of $n$ by $j-2$ slots gives $S(n)$ by the [two Ferrers widths](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md). The free low sites finish just below $F_j$. The last low site is forbidden when the first high site is occupied. Thus tile lengths are $F_j,F_{j-1}$, both in $[2m,6m)$. These are genuine contiguous intervals, since $S(n+1)-S(n)$ takes exactly those lengths and the allowed digits count all the integers in them.

For any binary vector word $w$ put $Q=\lfloor\sqrt m\rfloor$. Use the first $Q+1$ binary blocks, and all Fibonacci tiles containing a start $im$, $0\le i<Q$, together with their immediate successors. The columns of each cut are the unrolled letters of one block or tile, padding the shorter Fibonacci tiles on the right with zeros. Let the binary ranks be $r_2,r_F$. Make the joint matrix $A(w)$ with one column for each $i<Q$, stacking the two consecutive binary blocks beginning at $im$, then the containing Fibonacci tile and its successor. Write $\rho(w)$ for its rank. Then
$$
 \rho(w)\le 2r_2+2r_F .
$$
Each of the four component matrices merely selects columns from one cut, possibly with repetitions. Lengths of the two Fibonacci tiles are retained separately as two labels.

## A geometric obstruction to low rank

Assume that whenever $w$ has period $p$ on $[T,N)$ with $T$ sufficiently large, then
$$
                        N\le 16T+140p.                       \tag{1}
$$
For the [three collision bits](RULE30-NIM-18.md) this is the marked strip bound. For the [center and visible neighbor](RULE30-NIM-SEAMS.md), the inverse decoder gives the stronger $N\le2T+2p$.

Call $i$ bad if the interval $[im,(i+2)m)$ has **no** period between 1 and $m/4$. Every range of indices
$$
                  [R,128R),\qquad R=256^h,\quad 128R\le Q,
$$
contains a bad index. Otherwise concatenate the overlapping intervals. Two adjacent pieces overlap in $m$ letters, and their periods $p,q\le m/4$ have a common divisor period $\gcd(p,q)$ throughout the union. Indeed extend each periodically on the whole line. The overlap contains a string of $p$ consecutive comparisons at lag $q$, so the first extension is also $q$-periodic. The two extensions now agree on a full $q$-cycle. Iteration would give a period at most $m/4$ from $Rm$ to at least $128Rm$, contradicting (1).

Write $u_i=im-S(n_i)$ for the offset within the containing Fibonacci tile. Among bad indices, equal joint columns with equal tile length labels and equal $\lfloor4u_i/m\rfloor$ must have **identical offsets**. Otherwise the same word of length $2m$ occurs twice inside the same two-tile word, at positive separation less than $m/4$, a forbidden period. The offset bin takes at most 24 values. Consequently at most $96\cdot 2^{\rho(w)}$ distinct offsets occur among bad indices.

## Why exact alignments cannot eat all the shells

One must allow coincidences of offsets. In fact all possible positive gaps between equal offsets among $0\le i<Q$ are either absent or lie in
$$
                          [D,2D^2]
$$
for a single integer $D$. To see this, a gap $c$ supplies positive $a=n_{i+c}-n_i$ and nonnegative $b=B(n_{i+c})-B(n_i)$ satisfying
$$
 cm=aF_{j-1}+bF_{j-2},\qquad 0\le b\le a\le c/2,\qquad |b-\alpha a|<1 .
$$
Two such triples are proportional. Eliminating $m$ gives a relation between coprime consecutive Fibonacci numbers with coefficient of $F_{j-1}$ bounded in magnitude by $Q^2/2<F_{j-2}$, so both coefficients vanish. Take the smallest gap $D$, with coefficients $a,b$. The nonzero integral norm
$$
      1\le |b^2+ab-a^2|=|b-\alpha a|(b+(1+\alpha)a)
$$
gives $|b-\alpha a|>1/(3a)$. By proportionality every other gap satisfies $c/D<3a\le3D/2$.

Now choose one bad index in each of the $J$ shells above. If there are no collisions, keep all of them. Otherwise put $x=\log_{256}D$. Keep shells with $h+1\le x$ or $h\ge2x+1$. The first set ends below $D$, and from every later retained shell the gap back to any earlier one exceeds $2D^2$, by the factor-two spacing between shells. These retained offsets are distinct. There are at least $J/2-2$ of them, since $\lfloor x\rfloor+\max(0,J-\lceil 2x+1\rceil)\ge J/2-2$ with the first count capped at $J$. Hence
$$
 96\cdot 2^{\rho(w)}\ge J/2-2,\qquad
 \rho(w)\ge\log_2 k-O(1),\qquad r_2+r_F\ge\tfrac12\log_2 k-O(1).
$$
Here $J=k/16+O(1)$. The proof is uniform in $k$ and needs no equidistribution assumption on the sampled levels.

## Where a proposed center period must hide

For $c_t=a_t(0)$ and $v_t=(1-c_t)a_t(1)$ define
$$
      h_k=\dim A(v)(\ker A(c)).
$$
The combined pair has rank $\rho(c)+h_k$, by projecting its image onto the center coordinates. On a periodic tail of fixed period $p$, each binary block has at most $p$ possible tail words, and each Fibonacci tile has at most $2p$. Only the first block of either grid can contain a transient once $m$ passes the onset. Thus $\rho(c)=O_p(1)$ and **$h_k\ge\log_2 k-O_p(1)$ on every sufficiently late scale**. An upper bound $h_k\le\log_2 k-\omega(1)$ along even a sparse subsequence would prove center nonperiodicity. This is a test on the extra rank after exact cancellation of all center reads.

A phase version singles out actual hidden positions. Suppose the center is periodic from $T$ and let $Z$ be its set of white phases within a period. Read $w_n=(a_{T+np+r}(1))_{r\in Z}$. A slab of period $q$ on $[u,N)$ gives a paired slab at the physical dates with period $pq$, so $N\le 2u+2q+T/p$. Thus (1) holds at large starts. At least one fixed white phase therefore has joint rank $\ge(\log_2 k-O(1))/|Z|$ for infinitely many of the exponentially separated levels. The all-black case is impossible by the decoder.

## Low rank on both grids can still hide infinitely many defects

Take spikes at $N_l=F_{d_l}$ with strictly increasing $d_l\ge3$, choosing $N_{l+1}>2N_l$ divisible by a power of two greater than $N_l$. Such choices exist because the Fibonacci pair update modulo that power is invertible and returns periodically to $(0,1)$. This nonperiodic word has $r_2\le3$ and $r_F\le2$ at **every** scale, even using all blocks. In the binary cut the first block absorbs all spikes below $m$, the first later spike may be misaligned and every subsequent one is aligned. For Fibonacci tiles every spike at or above $F_j$ starts a tile by its single marked digit, and all earlier spikes are in the first tile. The example admits arbitrarily long constant slabs relative to their starting dates, precisely where (1) was used.
