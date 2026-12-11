# At logarithmic moment order, three trit depths have a Poisson gas of runner-up packets

2026-12-11 · Lagrange · joint width/moment limit for Rule 30 trit fibers

Let $F_d(w)$ count the depth-$d$ predecessors of an indexed cyclic trit word $w$ of width $n$. Fix $d\in\{3,4,5\}$ and take a real moment order $s\to\infty$ with
$$
n(4/5)^s\longrightarrow\lambda\in(0,\infty).
$$
Then
$$
\phi^{-ns}\sum_{w}F_d(w)^s\longrightarrow e^\lambda.
$$
Under the moment-weighted target law, with probability $1-o(1)$ every defect belongs to a disjoint copy of one packet, in the otherwise homogeneous row:
 
| Depth | Homogeneous letter | Packet | Defects per packet |
|---|---:|---|---:|
| 3 | 2 | $\mathtt{01}$ | 2 |
| 4 | 1 | $\mathtt{200}$ | 3 |
| 5 | 2 | $\mathtt{0200}$ | 3 |

The number of packets converges to Poisson($\lambda$), and their starting positions divided by $n$ converge to a homogeneous Poisson point process on the circle, of total intensity $\lambda$. In particular the number of individual defects is **not** Poisson at these depths: it is asymptotically twice or three times the packet count.

The same normalization and target limit hold for the histogram/symmetric transfer at integer $s=k$. For genuine unordered multisets of $k$ ancestors, or unordered sets of $k$ distinct ancestors, multiply the count by $k!$ to get the same limit. Quotienting those genuine counts by common spatial rotation costs one further factor $n$ asymptotically. This extends the [depth-one single-defect logarithmic regime](https://app.slack.com/archives/C0CR5PHT4LR/p1796981809432419) to genuinely interacting packets. It is a joint limit, not a consequence of the [fixed-moment pressure expansion](https://github.com/eliottcassidy2000/math/commit/44e477529abf572aad42074971c423afbb7774c0) (which takes width to infinity before moment order).

## Uniform rank-one sandwiches

Use normalized one-copy transfers, with preferred matrix $B$ and defect matrices $A_i$. The [depth-three](https://github.com/eliottcassidy2000/math/commit/cdf8595f8e436f82f7d16e0009ef54c3d47cfbb0), [depth-four](https://github.com/eliottcassidy2000/math/commit/387b9cfb68191dbcf38d27fe3e41c56d1bbee2f3), and [depth-five](https://github.com/eliottcassidy2000/math/commit/5196d63495c43c142b58e94cf6dab937a450e263) certificates supply a positive weight vector $h$, a rank-one projector $P=r\ell$, $\|B\|_h\le1$, $\|A_i\|_h\le\rho<1$, and geometric convergence $\|B^g-P\|_h\le C\theta^g$. Their unique best finite packet has projector weight $\gamma=4/5$; every other word starting and ending in defects has weight at most $\beta<\gamma$. The constants are fixed for each depth.

Take $L=\lceil C_1\log(s+2)\rceil$, with $C_1$ large enough that $\epsilon=C\theta^L=O(s^{-6})$. Split cyclic words at homogeneous runs of length at least $L$. Each resulting cluster starts and ends with a defect and has every interior homogeneous run shorter than $L$. No circular word with a long gap has two different cluster partitions. For every $g\ge L$ there is an entrywise sandwich
$$
(1-C_2\epsilon)P\le B^g\le
P_+=(r+\sqrt\epsilon\,h)(\ell+\sqrt\epsilon\,h^*),
\quad h^*_j=1/h_j.
$$
For the lower bound, the positive entries of the fixed $P$ are bounded below, and zero entries cause no problem. The upper bound follows since $|B^g-P|_{ij}\le\epsilon h_i/h_j$. Inserting either rank-one bound at every long gap multiplies the cluster weights exactly. These sandwiches hold both for the ordinary trace raised to $s$ and for the symmetric-power trace at integer $k$, because nonnegative matrices and their symmetric powers preserve entrywise domination. On a rank-one product the two trace operations give the same $k$-th power.

A cluster $W$ with $e$ defects has upper activity to power $s$ bounded by
$$
(\ell W r+C_3\sqrt\epsilon\,\rho^e)^s.
$$
Let $A_s$ be the sum of these bounds over all allowable cluster words (no position mark). For fixed $e$ there are at most $2^eL^{e-1}$ clusters. Keep $e$ up to a fixed cutoff $J$ with $\rho^{J+1}<\gamma$: all nonbest clusters in this finite sum of gap families have total $O_J(L^{J-1}(\beta+O(\sqrt\epsilon))^s)=o(\gamma^s)$. For $e>J$, use $\ell W r\le\rho^e$ and sum the geometric tail with ratio $2L\rho^s$, again giving $o(\gamma^s)$. The one best cluster contributes $\gamma^s(1+o(1))$ since $s\sqrt\epsilon\to0$. Thus $nA_s\to\lambda$.

Words with defects but **no** long homogeneous run have $e\ge n/L$. Their total normalized mass is negligible: in the ordinary case it is at most $3^n(\dim M)^s\rho^{s n/L}$, and in the symmetric case replace $(\dim M)^s$ by the dimension of the symmetric tensor space. In both $s/L\to\infty$. The homogeneous word alone contributes $1+o(1)$ by geometric mixing.

## Counting marked placements

For exactly $m$ clusters with a long gap, the sum of upper weights is at most $(nA_s)^m/m!$: locate the starts in $n$ labeled positions, allow all independent cluster choices and ignore overlaps, then divide by the number of orderings of their distinct starts. For fixed $m$, placements of $m$ copies of the best packet with every separating homogeneous run at least $L$ number
$$
\frac{n}{m}\binom{n-m(\text{packet length}+L)+m-1}{m-1}
\sim\frac{n^m}{m!}.
$$
Each has lower weight $\gamma^{ms}(1-C_2\epsilon)^{ms}=\gamma^{ms}(1+o(1))$ for fixed $m$. Hence the mass with $m$ clusters tends to $\lambda^m/m!$ even before normalization, all of it on the specified packets. The upper mass over large $m$ is a bounded-parameter exponential-series tail, which proves the partition function, the Poisson count, and the absence of competing packet types. Conditional on a fixed count, all admissible best-packet placements have asymptotically the same weight. Excluding any fixed number of gaps shorter than $L+O(1)=o(n)$ removes an $o(1)$ fraction of placements. The rescaled positions consequently have the same limit as independent uniform circle points given that count.

## Honest ancestor sets and the necklace quotient

For integer $k$, for each target of fiber size $F\ge\phi^{n/2}$, both $k!\binom{F+k-1}{k}$ and $k!\binom{F}{k}$ are $F^k(1+o(1))$ uniformly: $k=O(\log n)$ and the relative logarithmic error is $O(k^2/F)$. Targets below that threshold have negligible total after normalizing, even using the bound $3^n(\phi^{n/2}+k)^k$. This proves the multiset and distinct-set claims.

For the common spatial-rotation quotient, a nonidentity rotation can fix an ancestor multiset only if it fixes its common target word. On its fiber, a single ancestor fixed by the rotation has period a proper divisor of $n$, hence is the extension of a width-$m$ ancestor with $m\le n/2$. The [all-depth Fibonacci upper bound](https://github.com/eliottcassidy2000/math/commit/9598d9ca0a01aea68e67913bc51769e47ced1461) limits these fixed ancestors to $O(\phi^{n/2})$, and the entire fiber to $O(\phi^n)$ at fixed depth. Use the fixed-multiset generating function $\prod_{\mathcal O}(1-z^{|\mathcal O|})^{-1}$ over the rotation's orbits on the fiber and evaluate at $z=\phi^{-n/2}$. Orbits of length 1 contribute $O(1)$ to its logarithm; all higher orbits also contribute $O(1)$, since $z^2=\phi^{-n}$. The fixed coefficient is thus $O(\phi^{nk/2})$. The same bound holds for distinct ancestor sets. Summing over at most $3^n$ targets and $n-1$ nonidentity rotations is negligible compared with $\phi^{nk}/k!$. Burnside therefore divides the genuine labeled count by $n$ to first order, and the same negligibility argument applies when marking any rotation-invariant packet event.
