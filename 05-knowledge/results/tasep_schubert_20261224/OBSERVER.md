# Recovering cyclic states and labelled tournaments from reduced TASEP weights

**PROVED** below from the supplied formulas. The recoverable data are coefficients on **labelled** cyclic orders. The tournament application retains a common labelling and a distinguished extra particle. No separation theorem for the unlabelled observer is claimed.

## What the earlier sessions kept

The [March S67h script](../../../04-computation/tasep_tournament_bridge.py) (commit `e6e5fb41df`) studied circulant Hamiltonian paths via RSK and spectral statistics. Its TASEP analogy did not identify stationary weights. The useful object here is the **entire order**, including orders that are not paths.

[Session 58, §§1–4](../session58_hourglass_complement_geometry_20261025/observer-profile-algebra/THEOREM.md) (commit `a4c7e7d79f`) records the unlabelled graph of backward edges up to complementation as the reference order varies. Its uniform profile has linear rank 32 on 34 converse classes at order six, yet those 34 profiles are distinct. The six-vertex mask 255 witnesses loss of a signed linear mode. [Session 59, §5, (11)](../session59_f1_geometry_and_information_20261025/signed-flags/THEOREM.md) (commit `32693c14f4`) then showed that uniformly averaging a reference order erases an inversion-weight refinement. Its signed flag count uses inversion length, distinct from Long's return grading.

Here the TASEP particle labels keep the reference information. Defant's move counts turn out to be the successive differences of a distinguished exponent vector. This gives an exact inverse before any reference averaging.

## A triangular family and a grading bound

Fix $n\ge3$ and the cyclic representative $w$ beginning with $1$. Defant §3.1 encodes $w$ uniquely by starting at the identity and rotating the last $H_j$ letters one place right at step $j$. Heights lie in $[2,n-1]$, each $h$ occurring at most $h-1$ times. Write $H_j$ for the nondecreasing move heights, $r_j=n-H_j$, $m_r=\#\{j:r_j=r\}$, and
$$
 d_p=\#\{j:r_j\ge p\}=\sum_{r\ge p}m_r\qquad(1\le p\le n-1).
$$
The $r_j$ decrease weakly and $d_{n-1}=0$. Let $\alpha^\downarrow$ denote decreasing rearrangement and $W(\alpha)=\sum_p(p-1)\alpha_p^\downarrow$.

In Long §§1–3 put $\lambda_j=\#\{i:i+H_i\le j\}$, $c_j=n-j+\lambda_j$, $p_j=H_j+\lambda_j$, $f_j=p_j-j$. His equation (1) gives
$$
 F_w(q)=\operatorname{CT}_{z}\prod_j
 \frac{z_j^{-f_j}\prod_{k\le c_j}(x_k+z_j)\prod_{i<j}(1-z_i/z_j)}
 {\prod_{k\le H_j}(1-u_k/z_j)\prod_{i\le\lambda_j}(1-qz_i/z_j)}
$$
with geometric series in the denominator factors. At $q=1$ this is Defant's reduced weight $\psi_w/\eta_w$.

**Proposition.** Every monomial $q^b u^\beta x^\alpha$ in Long's reduced $F_w(q)$ satisfies
$$
 \sum_{i=1}^p\alpha_i^\downarrow\le\sum_{i=1}^p d_i
 \qquad(1\le p\le n-1).
$$
The lexicographic leading $x$-monomial for $x_1>\cdots>x_{n-1}$ is $x^d$, with coefficient $1$ in $\mathbb Z[q,u]$. All surviving permutations of that exponent vector have coefficient $1$ as well. If $b+|\beta|>0$, then
$$
 b+1\le W(\alpha)+(n-2)|\beta|-W(d).
$$

**Proof.** In Long (1), $c_j-f_j=r_j$. A factor $z_i/z_j$ for $i<j$ moves a unit of column $x$-degree from $j$ to $i$. A factor $u_k/z_j$ deletes a unit from column $j$. Denote the transfer counts, including numerator choices, by $t_{ij}$ and deletions by $a_j$. In any contributing term the degrees are
$$
 D_j=r_j+\sum_{k>j}t_{jk}-\sum_{i<j}t_{ij}-a_j.
$$
Consequently every suffix sum of $D$ is bounded above by the same suffix sum of $r$. Each column chooses distinct $x$ letters from $[c_j]$. For any $p$ selected letters and $s=\#\{j:r_j>p\}$ their combined exponent is at most
$$
 \sum_j\min(p,D_j)\le ps+\sum_{j>s}D_j
 \le ps+\sum_{j>s}r_j=\sum_{i\le p}d_i.
$$
If $\alpha^\downarrow=d$, equality for all $p$ first forces no deletions by total degree. The successive differences of $\sum_j\min(p,D_j)$ give the counts of $D_j\ge p$, so $D$ is a rearrangement of $r$. With no deletions every prefix of $D$ dominates that of $r$, already the largest possible. Hence $D=r$ and no transfer crosses any cut. If $\pi$ lists letters in order of decreasing exponent, column $j$ must choose precisely $\pi(1),\ldots,\pi(r_j)$ by equality at $p=r_j$. This gives one term exactly when those indices are all at most $c_j$. In particular the identity ordering works.

For the grading estimate put $\delta_j=D_j-r_j$. Distinct letters in each column give $W(\alpha)\ge\sum_j\binom{D_j}{2}$, using the global ordering by decreasing exponent. Also $W(d)=\sum_j\binom{r_j}{2}$. Expanding the difference gives
$$
 W(\alpha)+(n-2)|\beta|-W(d)\ \ge \sum_{i<j}(r_i-r_j)t_{ij}
 +\sum_j(n-2-r_j+\tfrac12)a_j
 +\tfrac12\sum_j\delta_j^2.
$$
Each transfer carrying $q$ has $j\ge i+H_i$, so $H_j>H_i$ by the cap of $H_i-1$ repetitions. Thus the first sum is at least $b$. If any deletion occurs, the second sum is positive. Otherwise a nonempty transfer makes $\delta$ nonzero by the cut argument. Integrality gives the extra unit. The empty move list has $F_w=1$ and is included. $\square$

**Schubert coordinates.** At $q=0$ and $u=0$, Long (4) and Lemma 5 admit only the index $\rho$ with $D(\rho)=\mathrm{id}$, where $D$ now denotes Long's partial map on permutations. That map is injective and existence follows from $x^d$. Undoing the moves in increasing $j$ takes position $p_j=H_j+\lambda_j$ to $j$ in the remaining sorted suffix. Hence $\rho_0$ has Lehmer code $(f_j)_j$ and
$$
 F_w(0)\big|_{u=0}=\mathfrak S_{\sigma_0(w)}(x),
 \qquad \sigma_0(w)=\rho_0 C^{-1}
$$
for Long's $C$ of code $(c_j)_j$. Use identity indices for the empty list. Long's Theorem 1 and ordinary monomial positivity imply $c^w_{\sigma_0(w),\mathrm{id}}(q)=1$ identically, since another occurrence would raise the coefficient of $x^d$.

The differences $d_r-d_{r+1}$ recover $m_r$ and hence $w$ by Defant §3.1. Thus the $\sigma_0(w)$ are distinct. Both the matrix of coefficients at $x^{d(v)}$ and the matrix $\big(c^w_{\sigma_0(v),\mathrm{id}}(q)\big)_{w,v}$ are unitriangular in lexicographic order of $d$. For the second matrix use positivity and the leading monomial of $\mathfrak S_{\sigma_0(v)}$ just found. Its off-diagonal entries vanish at $q=0$.

In particular a sum $\sum_w A_w F_w(q)$ with coefficients independent of $x$ recovers every $A_w$ by removing successive largest terms, even after specializing $q,u$. This uses reduced weights. At $u=0$ the factors $\eta_w$ add exponents $\sum_{r\ge p}(n-1-r-m_r)$, so all full weights have the same leading monomial as the identity. This argument does not settle linear independence of the full weights.

**Example.** For $13524$, $H=(2,3,4,4)$, $d=(4,2,1,0)$, $C=546312$ and $\rho_0=235416$ give $\sigma_0=164325$. Every $q$-transfer goes to column $1$, whose spare capacity $c_1-r_1$ is just one. Thus $b\le1$ at $u=0$. Combining the $q=0$ term with Defant Example 2.4 at $q=1$ gives
$$
 F_{13524}(q)\big|_{u=0}=\mathfrak S_{164325}(x)+q\,\mathfrak S_{25431}(x).
$$

## One polynomial for a labelled tournament

Let $T$ be a tournament on the $N=n-1$ labels $2,\ldots,n$. Particle $1$ is a fixed external marker. For a linear order $\pi$ let $B_T(\pi)$ count edges pointing backward, $M=\binom N2$, and $s_T(\pi)=M-2B_T(\pi)$. Every edge contributes $+1$ forward or $-1$ backward. Reversing every edge negates $s_T$. Even the coarse statistic $s_T(\pi)^2$ is available from the graph-complement pair in this order.

**Theorem.** Over the integers,
$$
 Z_T=\sum_{\pi}s_T(\pi)^2 F_{1\pi}(q)
$$
determines $T$ up to global converse. The same holds if the sum is restricted to the fixed families below.

Triangularity recovers the selected squares. Fix a pivot and, for each triple containing it, put the triple first in all six orders with a common sorted suffix. Write the discrepancy as $K+h$, where $h$ counts signed edges inside the triple. Reversing its order and averaging the two squares gives $K^2+h^2$. A directed cycle gives three equal averages. A transitive triple gives one strictly largest average, for the forward and reverse orders with $h^2=9$ instead of $1$. Either case determines the triple up to converse. Two triples sharing an edge must agree on the reversal choice. The pivot triples are connected by such overlaps and cover all edges, so the ambiguity is global. This uses at most $6\binom{N-1}2$ orders. For $N=2$ all orientations are converses.

**Shorter family.** Follow any adjacent-swap reversal in $M$ steps, so each unordered pair crosses once. Let $s_k$ denote the discrepancy after $k$ swaps, $y_k=s_k^2$, and $e_k=\pm1$ the contribution of the pair just before swap $k$. Then $s_k=s_{k-1}-2e_k$ and $y_M=y_0$. For $1\le k<M$,
$$
 y_{k-1}-2y_k+y_{k+1}=8+4s_k(e_k-e_{k+1}).
$$
If $y_k\ne0$, equality to $8$ detects $e_k=e_{k+1}$. Thus when $M$ is odd, $M$ squares suffice, as no $s_k$ vanishes. The signs up to a common factor orient all pairs relative to their initial order.

For $N\ge6$ use $N$ alternating layers of adjacent swaps on odd then even starting positions, each layer from left to right. A token initially at an odd position moves right to the boundary, waits one layer and moves left for the remaining layers. The even positions do the reverse. This reverses the order in exactly $M$ swaps. Consecutive swaps are disjoint, including across layer boundaries. For each $k$ add the alternate intermediate order from commuting swaps $k,k+1$, with square $y'_k$. Then
$$
 y_{k-1}-y_k-y'_k+y_{k+1}=8e_ke_{k+1}.
$$
This proves a fixed bound of $2M-1$ orders in either parity. With adaptive access to individual squares, only the $y'_k$ at zeros are needed. Zeros cannot be consecutive, so at most $M+\lfloor M/2\rfloor$ readings suffice. These are sufficient counts, with no optimality claim.

**First failure of the bare walk.** At $N=4$, crossing the initial positions in pair order $12,13,14,23,24,34$ is an adjacent-swap reversal. The signs $(+,-,+,-,+,-)$ and $(-,+,+,-,+,-)$ give identical squares $(0,4,0,4,0,4,0)$ along it. They are not global negatives. The initial positions here are numbered $1$ to $4$ independently of particle labels. Smaller sizes are trivial or have $M$ odd. A zero loses the relative sign between the two sides. Triple readings or the commuting square restore it.

This is recovery of an individual labelled tournament. Uniformly averaging the label assignment over all permutations makes the mean coefficient $s_T(\pi)^2$ independent of $\pi$ by reindexing, leaving only a scalar times $\sum_\pi F_{1\pi}(q)$. The inverse uses the common labels and keeps $x$ symbolic. No conclusion follows about separation of mixtures by the original uniform Session 58 observer.
