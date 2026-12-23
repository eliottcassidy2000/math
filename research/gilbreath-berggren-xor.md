# Berggren child readings and the sharp Sierpiński cost of a Gilbreath comparison

**PROVED.** At depth $T=2^a$, a fixed set of individual comparison sites needs exactly $3^a$ sites to recover the apex modulo four. If the sites can depend on the supplied data, the worst case drops to $2^a$. The data include the entire top row modulo four and the three Pythagorean child bits at **every** mixed-parity gate. Even raising both precisions arbitrarily high, but finitely and in advance, leaves these bounds unchanged for unrestricted positive integer rows. The comparison is local to a half-gap window. **Gilbreath's conjecture remains OPEN.**

The earlier [cap-three interval polynomial](ramanujan_gilbreath_cap_three_exact_nonlinear_degree_20261215.md) finds the last odd row of the XOR evolution, and [the two-fold sign formula](gilbreath-sierpinski-and-hamiltonian-parity.md) isolates a lost comparison. Here the inputs have no cap. The key is to exhibit an entire row of **independently** flippable comparisons with identical child readings, including on all later gates.

## 1. Two child combinations recover two residue coordinates

Write $g(x)=\lceil x/2\rceil$, $J(m,n)=g(m)g(n)$, with the [primitive Pythagorean children](chan-pak-berggren-children-and-five-chords.md)
$$ L=(2m-n,m),\qquad M=(2m+n,m),\qquad R=(m+2n,n). $$
At each mixed edge place the even input first, $m=2A$, and the odd second, $n=2B-1$, independently of order by size or position. At precision $k\ge1$ read the three $J$ values modulo $2^k$. The formulas are valid for the integer arguments even if $m<n$. Equivalently use a primitive pair in the same classes modulo $2^{k+1}$. Keep $n>0$ fixed and choose $m'>n$ congruent to $m$ modulo $2^{k+1}$ and to 1 modulo $n$, possible since $n$ is odd. This recovers the same readings from an actual node of the tree. The virtual ordering does not give the physical comparison.

The two combinations
$$
 S=J(L)+J(M)=A(4A+1),\qquad
 D=J(M)-J(R)=2A^2-2B^2+B
$$
are a bijection on $(A,B)\bmod 2^k$ at every precision. Indeed $J(L)=(2A-B+1)A$, $J(M)=(2A+B)A$ and $J(R)=(A+2B-1)B$. Modulo two the pair is $(A,B)$. For $j\ge1$ adding $2^j(u,v)$ to $(A,B)$ adds exactly $2^j(u,v)$ to $(S,D)$ modulo $2^{j+1}$. Thus each next pair of lift bits is the requested residual pair. The second combination has the additional interpretation $D=V(m)-V(n)$, where $V(x)=xg(x)$ equals the triangular number for odd $x$ and $x^2/2$ for even $x$.

At one bit, $J$ has the parity of the product of triangular numbers. Put $(x,y,z)=(J(L),J(M),J(R))\bmod2$. The three-to-five chord convention assigns $7-x-2z-4y$. Normalization to the even-first sheet retains four masks.

| $m\bmod4$ | $n\bmod4$ | $xyz$ | mask | difference using representatives in $[0,3]$ |
|---:|---:|---|---:|---:|
| 0 | 3 | 000 | 7 | 3 |
| 0 | 1 | 001 | 5 | 1 |
| 2 | 3 | 100 | 6 | 1 |
| 2 | 1 | 010 | 3 | 1 |

Consequently in a cap-three strip mask 7 is exactly a surviving three and mask 3 is exactly an even parent larger than the odd one. Outside this cap even the full table of residues can lose the order.

## 2. Exact cost at every parity tape

Let $x_{s+1,i}=|x_{s,i}-x_{s,i+1}|$, starting with $T+1$ positive integers. For odd primes the intended inputs are consecutive half-gaps $(p_{j+1}-p_j)/2$. Supply the top row modulo $2^{k+1}$ and all mixed child readings of section 1 at precision $k$. A probe gives the comparison of the two parents at one specified gate, ties allowed. The goal is $x_{T,0}\bmod4$. This is an information bound for these individual probes. Pooled XOR queries or arbitrary integer top entries as additional data change the problem.

Let $p_s$ denote row parity, obtained by adjacent XOR from $p_0$. Let $t$ be the last nonzero parity row, taking $t=0$ also for the all-even input. Write $r=T-t$. Then

* At fixed $p_0$, the worst-case minimum with data-dependent probes is zero for $t=0$ and $2^{\operatorname{popcount}(r)}$ otherwise. The upper bound needs only one batch chosen from $p_0$.
* Over all tapes this costs $2^{\lfloor\log_2 T\rfloor}$ for $T\ge1$. A single set of sites chosen **before** the tape is given has sharp size $\sum_{r=0}^{T-1}2^{\operatorname{popcount}(r)}$. These give the two powers at dyadic depth.
* With uniform seed parity, the mean of the fixed-parity worst cases tends to
$$\frac12\sum_{r\ge0}2^{-r}2^{\operatorname{popcount}(r)}
=\frac12\prod_{j\ge0}(1+2^{1-2^j})\simeq1.7007355.$$
Each last nonzero depth $t\ge1$ occurs on exactly $2^t$ seeds since each adjacent XOR integration has two choices and the target row is all ones. There is no assumption of random prime-gap parity.

**Upper bound.** A nonzero last row is all ones, since its next XOR row vanishes or it is a singleton. With $t\ge1$ its parents alternate parity. The mixed readings give all their values modulo four. Each comparison supplies the order needed to take the absolute difference. Thereafter parents have equal parity, so the high bit of a difference is the XOR of the two high bits, unaffected by sign. Only positions $i$ with $i$ a binary submask of $r$ enter the apex, since $(1+X)^r=\prod_{j:r_j=1}(1+X^{2^j})$ over $\mathbf F_2$. With $t=0$ equal-parity propagation starts immediately. The maximum submask count occurs at $r=2^{\lfloor\log_2 T\rfloor}-1$, and the dyadic sum is $(1+2)^a$.

**Sharpness.** Fix any parity tape with $t\ge1$. At row $t-1$ choose $Y_0$ large with the prescribed first parity, the same for every choice below. For $0\le i\le r$ put
$$N_i=2^{k+1}3^i,\qquad
 Y_{i+1}=Y_i+\epsilon_i N_i+1,\qquad \epsilon_i\in\{-1,1\}.$$
Taking $Y_0>\sum N_i$ keeps every value positive. The row has the prescribed alternating parity, and its residues modulo $2^{k+1}$ are independent of the signs. Integrate upwards to the seed by positive prefix sums, always choosing the first entry fixed with its prescribed parity. These earlier rows have the required parities by uniqueness of XOR integration with one endpoint fixed. They have common residues and identical strictly increasing comparisons.

At row $t$ the entries are $N_i+\epsilon_i$. Every later comparison is strictly increasing for all choices. In fact the $j$th forward differences of $N_i$ equal $2^j N_i$, dominating the perturbations of magnitude at most $2^j$. There are no later mixed gates. Thus **all** given readings agree and **all** comparisons outside row $t-1$ agree. In that row every sign is free. Toggling one changes the corresponding row-$t$ entry by two modulo four, changing the goal exactly at a submask position. Even sequential probes must read every such sign on this family. Taking all possible $t$ proves the universal fixed-set lower bound.

At the last mixed row this construction uses no uncontrolled ties or uncertain cancellation. It is the factor three in $N_i$ that keeps the successive forward differences growing as fast as the full binomial perturbation bound.

## 3. Finite wheels and actual consecutive primes

The lower-bound family can also be made of consecutive survivors on one finite wheel extending any prescribed finite set of primes. Multiply every top entry by a common odd product including the requested odd primes and every odd prime through $T+2$. This preserves comparison signs, common residues across the family, and a difference of two modulo four. Regard twice these entries as gaps. The $T+2$ cumulative offsets are admissible since they vanish modulo the small primes and cannot exhaust a larger prime.

For each unwanted interior integer of each pattern allocate a distinct new prime larger than every span. For that pattern prescribe a translation killing the unwanted site modulo its allocated prime. It kills no desired site. At primes allocated to other patterns choose any translation avoiding the desired offsets. Choose similarly at the small primes and apply CRT separately to each pattern, using the same enlarged wheel. This is the finite [admissible shelf construction](gilbreath-admissible-reflected-shelf-consecutive-primes-conditional.md). It gives no unconditional infinite prime realization.

**FINITE-EXACT.** At depth five and $k=1$ an ambiguity already occurs on actual consecutive odd primes.

| Prime window | Half-gaps | Final pair | Apex |
|---|---|---|---:|
| 1637, 1657, 1663, 1667, 1669, 1693, 1697 | 10, 3, 2, 1, 12, 2 | 4, 1 | 3 |
| 18289, 18301, 18307, 18311, 18313, 18329, 18341 | 6, 3, 2, 1, 8, 6 | 4, 5 | 1 |

The top residues agree modulo four, every mixed child reading agrees, and every comparison before the terminal one agrees. Both final masks are 5. This is a local window and does not start at the prime 2. A proof at the actual wall must use information beyond the stated fixed-precision readings or force the relevant comparisons arithmetically.

Run `python3 -B 04-computation/experiments/gilbreath_berggren_xor.py` for the [checker](../04-computation/experiments/gilbreath_berggren_xor.py). It checks all residue pairs at precisions 1 through 8, 14,344 sign realizations covering all seed parities at depths 1 through 8 with $k=1,4$, and both prime windows by trial division.
