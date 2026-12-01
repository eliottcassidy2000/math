# Chan–Pak: the arbitrary filling works, the universal factor-seven module does not

**2026-12-01.** Here $H$ counts actual directed Hamiltonian paths, not paths modulo automorphisms. The conjecture is stated in [Chan–Pak, §6.5](https://arxiv.org/abs/2308.10214); this is not a proof of prime coverage.

## The two-state transfer is not limited to chains

For a tournament $U$, let $P_r(U)$ count ordered $r$-tuples of nonempty directed paths partitioning its vertices, and $F_q(U)$ the corresponding count with $q$ ordered slots allowed to be empty. Thus $F_1=H=P_1$, $F_2=2H+P_2$. For a marked seed $S$, let $S[U]$ replace the mark by a whole homogeneous module $U$ with every external contact as at the mark in $S$. On each path collapse the maximal runs inside $U$ to placeholders. For one path the resulting signature is
$$H(S[U])=\sum_{r\ge1}c_r(S)P_r(U),\qquad c_1(S)=H(S),\quad c_r(S)\ge0.$$
This counts skeletons, not isolated arc choices. It applies without a restriction on the mark. When it has just one outneighbor or inneighbor, $c_r=0$ for $r\ge3$: every nonterminal run in the outgoing case uses the unique neighbor, and the incoming case reverses the argument.

Consequently the two marked seeds of [the preceding mod-seven session](../chanpak_prime_seven_torus_20261201/README.md) give
$$H(S_-[U])=13H(U)+6P_2(U)=H(U)+6F_2(U),\qquad
H(S_+[U])=7H(S_-[U]).$$
This is an exact simultaneous construction for **every** filling $U$. The chain case merely used $H(U)=1,F_2(U)=2^{|U|}$.

Two complementary ways to compute $F_q$:
* Ordered joins act multiplicatively on every coordinate $F_q$: restriction separates the two consecutive parts of each slot. Hence this is a genuine diagonal transfer for such joins.
* The [odd-cycle packing formula](https://arxiv.org/abs/2307.05569) gives a polynomial model: sum over all ordered colorings, multiply induced Hamiltonian counts color by color, and then swap the color and pack sums. A pack $\mathcal P$ contributes $2^{|\mathcal P|}q^{n-\sum_{C\in\mathcal P}(|C|-1)}$, since each packed cycle is monochromatic. In particular $F_{-q}=(-1)^nF_q$, $F_2\equiv(-1)^n H\bmod3$, and $4\mid F_2$ at size $n\ge2$. For the last assertion, a nonempty pack leaves at least one color choice exponent and contributes another factor of 2; the empty pack contributes $2^n$.

The exact census of all payloads up to size seven finds 38 distinct prime counts paired with their sevenfold companions. For example, the strong four-vertex payload has $(H,F_2)=(5,32)$, giving $(197,1379)$ on 8 and 10 vertices, not a chain pair. A six-vertex filling with $(17,224)$ gives $(1361,9527)$, and the largest prime in this census is 10273. These are witnesses, not a statement that the individual counts were previously unknown. The replay computes each pair from endpoint dynamic programming on induced subsets.

## Why proportional path counts do not compose with themselves

For $q$ colored paths the marked seeds have at most $q+1$ runs total. This gives a different transfer at $q=2$. Substituting transitive chains of order 1, 2, 3 determines its three coefficients: ordered nonempty partitions have triangular evaluation matrix with diagonal $1!,2!,3!$. For the two seeds, the coefficient rows on $(P_1,P_2,P_3)$ are
$$ (104,100,28),\qquad (1256,1156,324). $$
Their difference after sevenfold scaling is $(528,456,128)$. Thus the exact ratio at $H$ breaks in a *strictly positive* direction at the next readout $F_2$, for every nonempty filling. In particular, wrapping both outputs again in $S_-$ never preserves ratio 7. This is why the bounded-word approach needs a new signature or a surgery, not just repetition of the old wrapper. In the two-port version with both marks having a single external in- or outneighbor outside the pair, the analogous finite search matches four coefficients, not just two. No ratio-seven signature pair with both linear coefficients positive occurs through eight seed vertices (959 distinct signatures; 145 through seven). Run the independent longer census with **node two-port-n8.js**.

This use of a basis with exact coefficient capacities was prompted by the much older [AMM 12592 Bernstein-cell reduction](../amm12592-allR-GR-representation-boxeph.md). The algebraic degrees differ; the transferable idea is to test the complete coefficient vector before composing.

## Universal obstruction: a homogeneous module cannot itself be multiplied by seven

**Theorem.** For every tournament $S$ with a marked vertex and every nonempty tournament $U$, one has $H(S[U])\ne7H(U)$.

Write $m=|U|$. Splitting each full path at a chosen set of $r-1$ gaps injects into the ordered $r$-path covers, so $P_r(U)/H(U)\ge\binom{m-1}{r-1}$. For $r=m$, the stronger lower bound $P_m/H\ge2^{\lfloor m/2\rfloor}$ follows by permuting disjoint consecutive pairs of positions in vertex orders. In each resulting orbit at most one assignment of the swaps points forward on all those pairs. Thus for $m\ge4$ and $2\le r\le m$, the ratio is at least $m-1$.

A transitive seed allows no split run; whenever the path leaves the module, all reachable outside vertices in the seed order are too late to return. A nontransitive seed has $H(S)\ge3$ by the cycle-packing formula. Also $H(S)$ is odd, cannot be 7, and a strong tournament of size at least five has more than seven paths by the [strong-tournament minimum bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf). Ordered joins multiply counts. So if $m\ge6$, any split term increases the ratio to at least $3+(m-1)=m+2>7$; without a split term the ratio is the seed count itself.

The remaining cases use only tiny cores:
* If $H(S)\ge9$ it is already too large. If $H(S)=1$ the seed is transitive by positivity of the triangle term.
* If $H(S)=3$, there is exactly one nontrivial strong component, a directed triangle. A mark outside it never splits. Inside it the signature is $3P_1+P_2$ (the duplicate placeholders can only occur on opposite ends with the other two vertices between).
* If $H(S)=5$, there is exactly one nontrivial strong component of size four, the strong four-vertex tournament. For a mark inside it, its $c_2$ is 2 or 3 (enumerate the four marks, or use the exact table in replay); farther components cannot be inserted between runs. For $m=2,3$ we have $P_2/H\ge2$, so the ratio is at least 9. For $m=4,5$ any split increases the ratio by at least 3, already enough. For $m=1$ the ratio is the seed count.
* In the triangle case a sevenfold ratio would require $P_2/H=4$. Through size three the only ratios (with possible empty $P_2$) are 0, 2 and 6. At size four the possible pairs $(H,P_2)$ are $(1,14),(3,18),(5,22)$; at size five the eight possible pairs are in the replay, and each has $P_2>4H$. Enumerating fixed-Hamilton-path boards is exhaustive by relabeling a Hamiltonian path. This eliminates the last cases.

The two results do not conflict: the paired construction scales *one decorated output relative to another*, not the payload's own count. In particular, trying to embed a witness for $p$ as a homogeneous module in a witness for $7p$ cannot work. A construction can still use a nonhomogeneous contact, or two shifted readouts as above. The same large-payload argument rules out a missing factor $\ell$ as a module multiplier once $m\ge\max(4,\ell-1)$.
