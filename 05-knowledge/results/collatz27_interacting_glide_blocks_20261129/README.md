# Bounded Collatz glides: interacting blocks and entropy at arbitrary finite caps

This extends the [narrow-band swap grammar](../collatz27_bounded_glide_entropy_20261129/README.md). We keep the 58-bit Collatz-27 prefix and constrain the coefficient relative to the original start, after that prefix. All finite successful words correspond to positive progressions with the same actual bounds after discarding finitely many small lifts. Infinite coefficient words are 2-adic addresses, not positive-integer divergence claims.

## The two-state transfer

Use the same 58-bit cylinder. Put β=log_3 2, δ=1−β, b=37−58β, and a=log_3(B/3). At depth j let h_j=ceil(βj−b) be the minimum odd count and z_j=b+h_j−βj the slack in [0,1). Its evolution is rotation by δ mod 1. For 3≤B≤9, the odd count can only be h_j+x_j with x_j=0 or 1. The upper state 1 is allowed precisely at z_j<a. At z_j≥a only state 0 remains. The minimum bit e_j=h_j−h_(j−1) is 0 on a wrap of the rotation and 1 otherwise. A path has actual parity bit e_j+x_j−x_(j−1). Thus when e=0 the states can stay or rise, while when e=1 they can stay or fall. The two column-vector transfer matrices are respectively [[1,0],[1,1]] and [[1,1],[0,1]].

Every visit to I=[a,1) forces state 0, so the count factors exactly across consecutive visits. For a complete block start in 0 and end in 0, and take entry (0,0) of the product of its matrices in chronological application order. Start and end remnants are obtained by the same matrices with the prescribed endpoints, including the option to end in either allowed state at the horizon. At each finite horizon every successful coefficient word is realized with actual ratios in [1,B) by sufficiently large positive lifts. The comparison is from step 58 onward and uses the prior affine-offset argument.

## The first interacting phases give weights 3, 8 and 30

The return lengths below count steps between forced-zero sites, not the number of intermediate upper-state sites. A return of length 1 has weight 1. The additional return types are

| Return length | Minimum parity pattern | Number of distinct paths between its two forced zeros |
| --- | --- | --- |
| 2 | 01 | 2 |
| 3 | 011 | 3 |
| 5 | 01011 | 8 |
| 8 | 01011011 | 30 |

The patterns and counts follow from the two matrices. The length-5 weight is also the eight bit assignments to the four interior states satisfying alternating weak inequalities.

For a∈[δ,β], corresponding to B∈[9/2,6], the eligible runs have one or two sites. They rise by δ without wrapping, because their phases lie below β. Two-site runs start in [0,a−δ), so their frequency per suffix step is a−δ. The singleton frequency is 2δ−a by the total eligibility frequency a. Thus the exact 2-adic Hausdorff dimension is
H(B)=(2δ−a)+(a−δ) log₂3.

For a∈[β,2δ], corresponding to B∈[6,27/4], put p=2−3β. Starting z in I, the length-2 return is available at z≥a+2β−1. Otherwise, if z<1−p=3β−1 the return is at length 3. The remaining interval [3β−1,a+2β−1) wraps on step 3 and returns at length 5. These three intervals have lengths 2δ−a, 3β−1−a and a−β, respectively. The dimension is
H(B)=(2δ−a)+(3β−1−a) log₂3+3(a−β).

For a∈[2δ,4−5β], corresponding to B∈[27/4,243/32], let ℓ=1−a and q=5β−3. The shifts after 3 and 5 steps are +p and −q, and ℓ is between q and p+q. The return-3 interval is [a,1−p), and return 5 occurs on [a+q,1). The intermediate interval [1−p,a+q) returns at 8 by the shift p−q. Other earlier shifts cannot return here: shifts 1,2,4,7 miss because of interval length, and a return at 6 by +2p would already return at 3. The interval lengths give
H(B)=(ℓ−p) log₂3+3(ℓ−q)+(p+q−ℓ) log₂30.

At B=6, 27/4 and 243/32 these dimensions are about 0.52225, 0.56674 and 0.60126. Zero-length pieces at the common endpoints make the neighboring formulas agree. Exact integer DP checked all complete blocks through 4800 suffix steps at caps 9/2, 5, 6, 13/2, 27/4, 7 and 243/32. For example the cap 7 gives 584 returns with weight 3, 355 with weight 8, and 159 with weight 30, after omitting the initial incomplete block. The comparisons use only powers and a rational cap.

## A finite rotation algorithm gives the dimension for all caps below 9

When a<1, returns to I have uniformly bounded length by density of the irrational rotation and compactness. Partition I by the points where the first-return time or its bit pattern changes, using the finitely many translates of a and 0 up to that bound. On each piece the block count W is fixed. The exact dimension is the sum of interval lengths times log₂ W. Uniform distribution of the rotation gives the limit of log₂(prefix count)/depth. For a lower bound on the Hausdorff dimension, independently choose a uniform block word on every complete return. Its cylinder masses are the reciprocals of the products of W, up to a bounded factor inside a partial block. The matching upper bound is the prefix cover. This makes the dimension piecewise linear in log_3 B on compact intervals below 9, since the return bound is locally uniform and the piece endpoints are translates of 0 or a. Slater gives the classical related restriction to at most three distinct return times for an interval. [Slater, Gaps and steps for the sequence nθ mod 1](https://doi.org/10.1017/S0305004100042195)

At B=9 the path count is the full two-state matrix product with initial state 0. It still has a limiting entropy H(9)=lim_{B↑9}H(B), and this equals its Hausdorff dimension. To prove the upper limit, each new forced zero cuts the count by at most 7, even if other depths have been forced already. The minimum word has no consecutive zero bits and at most two consecutive one bits, from δ∈(1/3,1/2). At a cut the ratio of incoming counts at state 1 versus state 0 is at most 2, since e=0 adds one to the ratio and e=1 sends r to r/(1+r). Reversing the transfer gives outgoing ratio at most 3. Earlier or later forced zeros reset these ratios. The full count relative to the state-0 count at the cut is therefore at most 1+2·3=7. The fraction of forced depths is 1−a; thus 0≤H(9)−H(B)≤(1−a)log₂7. The dimension at 9 follows from the increasing smaller bands below and the prefix cover above.

## Any finite cap: finite-state blocks with certified entropy error

The return-to-zero construction treats caps below 9 particularly efficiently. For arbitrary finite $B\ge3$, write $\log_3 B=m+a$ with integer $m\ge1$ and $0\le a<1$. At depth $j$ the excess number of odd inputs above the minimum, $x_j$, may occupy levels $0,\ldots,m-1$, and also level $m$ when $z_j<a$. A minimum bit 0 permits staying or raising one level; 1 permits staying or lowering one level. Discard every move outside the allowed levels at the arrival phase. This larger transfer is exact, still with entry state zero at the starting phase.

**Uniform connection lemma.** In any window of length $L=6(m+1)$, every permitted start state connects to every permitted end state. In the first half, descend to 0 using minimum bits 1, staying at other steps. If starting at the optional top level, it stays permitted before the first lowering step: any preceding minimum bits 0 move the phase down, and therefore cannot forbid the top level. In the second half, climb to the prescribed level using bits 0. If the target is the top level, make the last increase at the last minimum bit 0 before the endpoint. Its phase and all subsequent phases are at most the final phase, since the remaining minimum bits 1 increase the phase without a wrap, so the top level is permitted all the way. There are enough bits of both types in each half, since the minimum word has no consecutive zeros and no three consecutive ones, uniformly over the starting phase.

For $M\ge2L$, let $W_M(z)$ count length-$M$ blocks from state zero to state zero, with initial phase $z$. A path with arbitrary allowed ends can be mapped to such a path by replacing its first and last $L$ steps and keeping the middle. For each image there are at most $(m+1)2^{2L}$ original possibilities: choose the original start state and its two endpoint bit strings. Thus the count with arbitrary ends is at most $C W_M(z)$, where $C=(m+1)2^{2L}$ works at every phase. Also $W_M(z)\ge1$.

Let $J_M=\int_0^1\log_2 W_M(z)\,dz$. Partition a long word into consecutive length-$M$ blocks. The product of the zero-to-zero counts is a lower bound, and the product of the arbitrary-end counts is an upper bound, with a bounded remainder factor for an incomplete final block. The starting phases at block starts form a rotation by $M\delta$, hence their averages of the piecewise-constant function $\log_2 W_M$ converge to $J_M$. Consequently the liminf and limsup of full prefix entropy both lie in
$$
 [\,J_M/M,\ (J_M+\log_2 C)/M\,].
$$
As $M$ can be taken arbitrarily large, the entropy limit exists at **every finite cap**. The normalized interval is a finite approximation certificate with explicit width. To compute $J_M$, split the initial phase interval at the finitely many translates of 0 and $a$ visited in $M$ steps (including boundaries where the bit changes), evaluate the integer transfer on each resulting interval, and weight its log-count by interval length.

The 2-adic dimension equals this limit. The full prefix cover gives the upper bound. For each fixed $M$, independent uniform choices of zero-to-zero block paths give cylinder masses with rate $J_M/M$, because the incomplete block factor is bounded for fixed $M$. The resulting product measures give lower bounds tending to the full entropy as $M$ grows. Thus the finite algorithm extends beyond the first-return threshold at 9, without requiring any conjecture about positive trajectories.

Replay: `node replay.js` checks complete return blocks over 4,800 suffix steps at seven caps and verifies the connection lemma on every sliding window of the test prefix at caps through 80. The general claims follow from the proofs rather than extrapolation from the replay.
