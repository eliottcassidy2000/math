# The two holes, common fixed points and a mod-9 test from seven steps

**PROVED**, with a small **FINITE-EXACT** base case. For a positive odd Collatz orbit one can test convergence by a limiting average of a bounded function of **eight consecutive residues modulo 9**. The threshold is 13 in the units below. A complementary construction gives actual tournament counts shadowing the two missing heights through any prescribed finite family of signed steps. The universal Collatz and Chan–Pak statements remain **OPEN**.

## A common fixed point on each signed ray

Write $\operatorname{odd}(z)=z/2^{v_2(z)}$ for a nonzero integer. At a nonzero odd $x$ set $s=\operatorname{sgn}x$. The [real and ghost rays](../moore57_overlap_20261227/FRUIT.md) carry $\operatorname{odd}(3x+s)$ and $\operatorname{odd}(3x-s)$. Each has exactly the same two fixed points $x=\pm1$. Indeed $(2^k-3)x=\pm s$ forces $|x|=1$, with $k=2$ on the real ray and $k=1$ on the ghost.

Compare the [two tournament gaps](../chanpak_21_latin_row_transport_20261209/README.md) and the [Fano marks](../fano_external_euclid_chanpak_20261204/README.md). The affine map sending $-1,1$ in order to $7,21$ is unique.
$$
 H=7(2+x)=2N+5,\qquad N=(9+7x)/2\equiv-x\pmod9 .
$$
Thus $N=1,8$ give the two gaps, while $N=2$ gives the attained height 9 (two cyclic triangles in ordinal sum). The center $x=0$ gives 14. The three Fano marks $7\{0,1,3\}$ use zero as an additional origin. In the positive **unaccelerated** maps, 8 runs to $4,2,1$ under both signs. Then 1 goes around $1,4,2$ on the plus map and $1,2$ on the minus map. Hence 8 is a preimage in that reading. On the heights this common initial segment is $21,13,9,7$. In particular a genuine tournament count 9 steps directly into the missing count 7.

The signed coordinates admit a genuine common contraction. Fix a center $\sigma\in\{-1,1\}$ and let $k=1,2$. Use the prescribed sign $(2^k-3)\sigma$ independently of the current point. The forward and inverse formulas are
$$
 F_{\sigma,k}(x)=\sigma+\frac3{2^k}(x-\sigma),\qquad
 B_{\sigma,k}(y)=\sigma+\frac{2^k}3(y-\sigma).
$$
On the complete space of odd 2-adic integers the inverse maps have contraction ratios $2^{-k}$ and common fixed point $\sigma$. Any sequence of them converges to that point. The forward formulas contract in the 3-adic metric by $1/3$ and so forget the starting residue modulo 9 in two steps. Over the reals a forward word of length $m$ and total $K=\sum k$ has multiplier $3^m/2^K$. A real contraction needs $2^K>3^m$.

**Exact forward guard.** For an odd integer input the prescribed steps really have their indicated valuations if and only if
$$
 v_2(x-\sigma)>K.
$$
Indeed the difference from $\sigma$ after any prefix of cost $L$ is $3^j(x-\sigma)/2^L$ for prefix length $j$. Every endpoint must be an odd integer, which is exactly the strict inequality at the last prefix since the costs increase. This explains the failure of an unconditional forward Banach argument, in keeping with [THM-4471, the fixed-point counterexample](../../../01-canon/theorems/THM-4471-kawasaki-fixed-point-collatz-proof-refuted.md). In particular the ghost map has a genuine positive accelerated two-cycle $5\leftrightarrow7$. Its valuations 1 and 2 give multiplier $9/8$, with the same adjacent powers as $1001_2-1000_2=3^2-2^3=1$.

## Actual tournaments imitate both holes at arbitrary finite depth

**PROVED.** Write $h_\sigma=7(2+\sigma)$. For every $t\ge1$ both counts $H_\sigma=h_\sigma5^t$ occur and $H_+=3H_-$. Indeed a seven-vertex tournament has 35 Hamiltonian paths (mask 179 in the [checker](check_collatz.py)), and a four-vertex one has five. Joining tournaments with all arcs forward between components multiplies path counts, since each path traverses the components in order. Use the 35 board, $t-1$ copies of the five-path board and, on the upper side, one cyclic triangle. In the other coordinate $N_+=3N_-+5$.

For both heights the integer $x_\sigma=H_\sigma/7-2$ satisfies
$$
 v_2(x_\sigma-\sigma)=v_2(5^t-1)=2+v_2(t).
$$
Odd powers give valuation two, and each squaring adds one since every power of 5 is 1 modulo 4. Thus **all** $2^m$ words of length $m\ge1$ at each center simultaneously pass the forward guard precisely when $2^{2m-1}\mid t$. The sign is the prescribed sign of the branch being imitated. In particular the positive source near $-1$ follows the corresponding switched signs. Taking $6\mid t$ also ensures equality with the fixed marks modulo 9 throughout. More generally choose $t$ so $5^t\equiv1\bmod M2^{2m+1}$ for any odd $M$ coprime to 5. The common unaccelerated prefixes of $N=1,8$ through $m$ steps are also reproduced in parity and modulo $M$, since a shortcut or a full step spends at most one binary digit.

Even the restriction on $M$ can be removed at the expense of the explicit power family. Use the repository's [one-apex residue construction](../../../research/chan-pak-one-apex-all-modulus-buffered-bit-compiler.md) to get an actual path count $H_-\equiv7\bmod 7M2^{2m+1}$ and adjoin the triangle for $H_+$. Both pass the same tests. Thus finite congruences combined with finite signed branching can never separate the two holes from all realized counts. An exact inverse still needs an absolute size constraint, as in the [earlier address experiments](../chanpak_collatz_exact_addresses_20261114/README.md).

## A bounded eight-residue criterion for Collatz

Take $x_0>0$ odd, $x_{j+1}=(3x_j+1)/2^{k_j}$, with $k_j=v_2(3x_j+1)$. From just $a=x_j\bmod9$ and $b=x_{j+1}\bmod9$ recover
$$
 r_j\in\{1,\ldots,6\},\qquad 2^{r_j}b=3a+1\bmod9 .
$$
This is unique because $b$ is a unit and 2 has order six. Thus $r_j\le k_j$. The two marks give the small table below. This uses the state itself, whereas the [earlier mod-5 and mod-9 tests](../../../research/collatz-mod-five-nine-joint-seam-clock.md) mark the orders of multiplication tables.

| from / to | 1 | 8 |
|---|---:|---:|
| 1 | 2 | 5 |
| 8 | 4 | 1 |

In each seven-step block place $r_0,\ldots,r_6$ on $\mathbb Z/7$ in chronological order, restarting indices at the block. Use the translates $L$ of $\{0,1,3\}$. They form the Fano lines because their six ordered nonzero differences exhaust the six possible residues once. Write $r(S)=\sum_{i\in S}r_i$, $u_+=\max(u,0)$, and compute
$$
 D=\sum_L \left[(6-r(L))_+ +(7-r(L^c))_+\right].
$$
Replacing every $r_i\ge4$ by 4 leaves $D$ unchanged. The cutoffs are the first binary powers exceeding $(10/3)^3$ and $(10/3)^4$ respectively, in exponent units. In particular $(10/3)^4<125<128$, and the [old decimal identity](../chanpak_collatz_mrb_fibers_20261116/README.md) $2^{10}=10^3+3\cdot2^3$ places $2^{10}/10^3=128/125$ exactly. The [earlier valuation target](../session100_selective_collatz_targets_20261029/drift/DRIFT_TARGET.md) used $10/3$ because $3+1/x\le10/3$ away from 1.

**Criterion.** For successive disjoint blocks $D_j$ of length seven,
$$
 x_j\text{ eventually reaches }1
 \quad\Longleftrightarrow\quad
 \liminf_{B\to\infty}\frac1B\sum_{j=0}^{B-1}D_j\le13.
$$
The same is true for all sliding windows, and also with limsup. On reaching 1 all later readings are 2, giving zero. Conversely, in a block of total true valuation $K$,
$$
 D\ \ge\ 91-7\sum r_i\ \ge\ 91-7K .
$$
Each line and its complement together contain each position once. Thus the displayed liminf implies a limsup true mean valuation at least $78/49$. For sliding windows, first average the bound with the bounded $r_i$ in place of $k_i$. All interior entries occur seven times and the endpoint correction is bounded.

The [finite check](check_collatz.py) sends all 35 odd positive integers below 71 to 1. A nonconvergent orbit therefore stays at least 71, forcing
$$
 \frac{2^{\sum_{j<n}k_j}x_n}{x_0}
 =\prod_{j<n}(3+1/x_j)\le (214/71)^n,\qquad
 214^{49}<2^{78}71^{49}.
$$
This contradicts the lower bound. The same product identity, using just $x_j\ge3$ when 1 is absent, gives the earlier equivalence with $\liminf_n\sum_{j<n}k_j/n>\log_2(10/3)$. When 1 is reached the mean tends to 2. The new criterion needs only the mod-9 states and lowers the sufficient subsequence mean to $78/49$. It uses no assumptions on the frequencies of digits of one integer orbit.

**Where the threshold stops.** Repeat the valuations $(2,2,2,2,1,1,1)$. The seven-step map is $(2187x+9589)/2048$, with negative rational fixed point $-9589/139$. Its mod-9 states are $8,4,1,1,1,2,8$, then back to 8. Every window gives $D=14$. Indeed each line has sum at most 6 and each complement at most 7 because the three consecutive ones are not a Fano line. Every finite repetition has positive integer witnesses with the same residues. Choose a positive integer congruent to the fixed point modulo $9\cdot2^{K+1}$ for total cost $K$. Division through the word preserves the required parity and residue. This example prevents promoting the next integer cutoff by the same valuation estimate. It gives no nonconvergent positive orbit.

**A comparison distribution.** Under independent geometric valuations $\Pr(k=j)=2^{-j}$, a positive mass for each exact finite prefix follows by choosing the unique odd source residue modulo $2^{1+\sum k}$ from the inverse branches. With uncensored valuations the expected score is $7(15/16+19/32)=343/32$. The two terms come from sums of three or four positive geometric inputs, with probabilities $\binom{s-1}{d-1}2^{-s}$ at sum $s$ for $d$ inputs. Decoding modulo 9 replaces each input probability at $1,\ldots,6$ by $2^{-j}/(1-2^{-6})$. The expectation becomes
$$
 7\left[\frac{15}{16}(64/63)^3+\frac{19}{32}(64/63)^4\right]
 =\frac{25444352}{2250423}<13 .
$$
These calculations describe a distribution on prefixes. Proving the required asymptotic inequality for **every positive integer source** is the unresolved step.

## Eight octants with a single zero and infinity mark

An explicit model uses $\mathbb F_9=\mathbb F_3[i]$ with $i^2=-1$ and $u=1+i$. Here $u^2=-i$ and $u^4=-1$, so multiplication by $u$ cycles the eight nonzero elements. Identify the two fixed points $0,\infty$ of this multiplication on the projective line. The quotient has nine marks. Send residues $j=1,2,3,4$ to $u^{j-1}$, $9-j$ to $-u^{j-1}$ and 0 to the joined point. Negation is exactly a half-turn, including $1\leftrightarrow8$. Doubling modulo 9 instead has one six-cycle on the units and one two-cycle on $3,6$. Thus the correspondence preserves the sign involution only. The mod-9 valuation decoder needs the six-cycle information.

## Reproduction

Run **python3 -B check_collatz.py** in this directory. The [recorded output](check_collatz.out) includes the exact finite base case, the two tournament masks, all $4^7$ clipped valuation blocks, the periodic hostile word and the two expected scores.
