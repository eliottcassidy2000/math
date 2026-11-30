# Which prime edges do the two lists specify?

**PROVED.** The displayed plus indices are exactly the initial indices $k\ge1$ for which $4k+1$ is prime. The minus indices work the same way for $4k-1$.

| $s$ | First $k$ | Input primes $4k+s$ |
|---|---|---|
| $+1$ | $1,3,4,7,9,10$ | $5,13,17,29,37,41$ |
| $-1$ | $1,2,3,5,6,8,11$ | $3,7,11,19,23,31,43$ |

We interpret the prefixes by these elementary prime classes. For odd prime inputs $p$, both unaccelerated outputs $3p\pm1$ are even and exceed 2. Testing primality of those outputs would leave no edges. Requiring both index predicates at the same $k$ asks for twin primes $4k-1,4k+1$. Except for $k=1$, this requires $3\mid k$ by reduction modulo 3. At $k=2$ only the minus test succeeds, at $k=4$ only the plus test succeeds, and at $k=14$ both fail. A fixed finite residue table also loses the primality test. If it admits a prime $p$ at modulus $M$, then $p(1+4M)$ is composite and has the same residue modulo both $M$ and 4.

## The choice that determines whether cycles are possible

For positive odd $x$ define $U_s(x)=(3x+s)/2^{v_2(3x+s)}$ and write $\operatorname{odd}(z)=z/2^{v_2(z)}$ for $z\ne0$. For $x=4k+s\ge3$, $s=\pm1$, the two signed steps are
$$
 U_s(4k+s)=\operatorname{odd}(3k+s),\qquad U_{-s}(4k+s)=6k+s.
$$
Indeed $3(4k+s)+s=4(3k+s)$ while $3(4k+s)-s=2(6k+s)$. The sign printed on each list selects the branch with at least two halvings. Its target is strictly smaller than the positive input. The other branch has exactly one halving and strictly increases it. Restricting to the printed prime inputs with their matching signs therefore gives a directed forest, even after also requesting prime targets. In a hypothetical undirected cycle its largest vertex would have two smaller neighbors while it has at most one outgoing arc. This proves that the prime-cycle product for that reading is 1.

A different graph $G$ has **all odd primes as vertices** and retains either signed arc $p\to U_e(p)$ when the latter is also an odd prime. Here the signs may change along a walk. Every target is nonzero modulo 3. The vertex 3 has no predecessor and its only prime successor is $5=U_+(3)$. On an odd residue table at modulus $M$ the step is $D^a(3x+e)$, $D(x)=x/2\bmod M$ and $a=v_2(3x+e)$. That formula remembers a relation modulo $M$. Imposing the target prime guard requires the integer value. The earlier lifting theorem supplies arbitrary finite **unguarded** residue walks and does not supply prime lifts. The two branches have distinct targets for all odd $x\ge3$ by the strict inequalities just proved. [Weighted odd multiplication table and exact lifting scope](../collatz_odd_table_weighted_inverse_20261130/README.md) · [Signed affine transport](../signed_collatz_fermat_farey_transport_20261129/README.md)

For a precise connection to the weighted table, fix an odd modulus $M$, a reduced class $z$ modulo $M$ and a sign $s$. Sample primes $p$ in that class with $p\equiv s\pmod4$, ordered by size. For $a\ge2$ the event $v_2(3p+s)=a$ is exactly one of the $2^{a-1}$ admissible classes modulo $2^{a+1}$. CRT and the prime number theorem for fixed arithmetic progressions give it limiting relative frequency $2^{1-a}$. Thus if the doubling orbit of $3z+s$ has length $d$ and $a_0\ge2$ is the first exponent reaching a given residue $y$ under division by 2, the relative frequency of that target residue is $2^{1-a_0}/(1-2^{-d})$. The geometric tail is justified by bounding exponents beyond $A$ by one dyadic congruence modulo $2^A$. This is an exact prime-input residue law before imposing target primality. Similarly the two input signs themselves have limiting proportions one half among odd primes, the two values of the quadratic character modulo 4. [Prime number theorem for arithmetic progressions, MIT 18.785](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_pset9.pdf)

## A component with three prime pentagons

**PROVED by the displayed arithmetic.** The following seven primes form a strongly connected component $C$ in the full infinite $G$. All outputs from these vertices and from their only exit are shown, including rejected ones.

| $p$ | $U_-(p)$ | $U_+(p)$ |
|---:|---:|---:|
|5|7|1|
|7|5|11|
|11|1|17|
|13|19|5|
|17|25|13|
|19|7|29|
|29|43|11|
|43|1|65|

All seven mutually reach 11. The exit $29\to43$ cannot return. A closed walk here may use the directed two-cycle $5\to7\to5$. In a cyclically non-backtracking walk, including the seam between last and first edges, an immediate return to the previous vertex is forbidden. Every such closed walk visits 11. Deleting it leaves only the reciprocal $5,7$ cycle and directed paths. Starting at 11, the three possibilities for the next return on a closed non-backtracking walk are
$$
\begin{aligned}
&11,17,13,5,7,11,\\
&11,17,13,19,7,11,\\
&11,17,13,19,29,11.
\end{aligned}
$$
For example, $19\to7\to5$ cannot continue on such a walk. The only outgoing prime edge from 5 would reverse its last step. Any concatenation of the displayed words is cyclically non-backtracking, since it arrives at 11 from 7 or 29 and departs to 17. Cutting at any occurrence of 11 identifies a cyclic walk uniquely with a necklace on these three letters. Periodic repetition is preserved in both directions.

Consequently the prime-cycle zeta, with one factor per primitive directed orbit modulo rotation, is $Z_C(u)=(1-3u^5)^{-1}$. Reversal is not an additional identification. At length $5j$ the primitive count is $j^{-1}\sum_{d\mid j}\mu(d)3^{j/d}$, and it vanishes at other lengths. There are three primitive cycles at length ten, assembled from two different pentagons. Odd cycle, cycle of prime length, and primitive cycle are thus genuinely different predicates. If every directed closed walk is retained, including immediate reversals, the reciprocal zeta is instead $\det(I-uA_C)=1-u^2-3u^5+u^7$. In the determinant expansion there are the three simple pentagons and the simple digon, and just one pair of vertex-disjoint cycles. This records exactly which edge-reversal convention is being used. [Canonical odd-branch cycles for a single sign](../prime_brackets_collatz_2311_20261122/README.md) · [Ihara and directed walk conventions](../prime_cycles_gauss_chanpak_20261129/README.md)

## Two involutions with different zetas

Mark each minus edge by $t$. The three return words have respectively one, two, and one minus signs. Thus
$$
 Z_C(u,t)=\frac1{1-(2t+t^2)u^5}.
$$
In actual signed integer dynamics $U_{-e}(-p)=-U_e(p)$. On the vertices $\{\pm p:p\in C\}$ allowing both maps and restricting to these vertices, negation exchanges the positive and negative copies and exchanges the names of the maps. Forgetting those names gives a split double with zeta $Z_C(u,1)^2$.

There is also a connected two-sheeted graph with the same underlying component. Lift each step $p\to U_e(p)$ to $(p,\eta)\to(U_e(p),\eta e)$ for $\eta=\pm1$. Its deck involution flips $\eta$ and fixes no vertex. Here an orbit with a negative product of signs changes sheet. Its lifted primitive orbit closes after two traversals. Splitting the two permutation states into their sum and difference, or counting returns to 11 on the two sheets, gives
$$
 Z_{\rm cover}(u)=Z_C(u,1)Z_C(u,-1)
                 =\frac1{(1-3u^5)(1+u^5)}.
$$
The two signs on the reciprocal $5,7$ arc are the same, so forbidding immediate vertex reversal agrees upstairs and downstairs. This cover is connected because a negative return switches sheets and $C$ is strongly connected. For $j$ successive five-step returns based at 11 the positive and negative sign counts are $(3^j+(-1)^j)/2$ and $(3^j-(-1)^j)/2$. These are based words, including powers. The limiting half-share follows from one positive and two negative letters. No elliptic-curve root-number or arithmetic-rank distribution is used.

## A global exclusion through period 10,945

**PROVED from the elementary bound and the FINITE-EXACT forward-closure certificate.** Every closed walk in the full infinite prime-to-prime graph $G$ of length at most 10,945 lies in $C$. Thus the preceding non-backtracking primitive counts apply globally through that length. In particular the only two-cycle is the minus-sign $5,7$ cycle, there are no loops, and the fixed-plus prime graph has no periodic orbit in this range. The fixed-minus prime graph has only the $5,7$ cycle and its repetitions in this range. The mixed-sign hypothesis is needed for each of the listed pentagons.

For any directed closed walk $p_0,\ldots,p_\ell=p_0$, let $A$ be the sum of its halving exponents. Multiply the $\ell$ step equations and cancel the product of the input primes to obtain
$$
 2^A=\prod_{i=0}^{\ell-1}(3+e_i/p_i).
$$
Set $M=10^7$. If the least vertex exceeds $M$, then $A/\ell$ lies strictly between $\log_2(3-1/M)$ and $\log_2(3+1/M)$. The larger containing interval
$$
 \frac{1054}{665}<\log_2(3-1/M)<\log_2(3+1/M)<\frac{16295}{10281}
$$
is verified by the integer comparisons $2^{1054}M^{665}<(3M-1)^{665}$ and $(3M+1)^{10281}<2^{16295}M^{10281}$. Its endpoint fractions have cross determinant 1. For any rational between $a/b$ and $c/d$ with $bc-ad=1$, its denominator is at least $b+d$, since $h/k$ gives $k=d(bh-ak)+b(ck-dh)$. Thus $\ell\ge665+10281=10946$. The mediant $17349/10946$ actually falls inside the narrower logarithmic interval, by another integer comparison. It marks the first failure of this bound and gives no orbit.

For minima below $M$, start with **all** 664,578 odd primes up to $M$ and follow both signed branches as long as their targets are prime, including every excursion above $M$. The entire forward closure has 706,315 vertices and largest member 168,588,989. After isolating $C$, all other vertices receive a positive integer rank greater than the ranks of all their successors outside $C$. The maximum rank is 26. Hence no additional directed cycle can meet this closure. The only edge from $C$ to the complement leads to the sink 43. Since $M$ is composite the two cases exhaust all possible minima. For longer periods existence of another component with cycles remains **OPEN here**.

Run **python3 -B prime_edges.py** for the closure, ranks, exact rational bounds, local controls, marked first returns, and literal traces through length 15. With **--independent**, a second forward traversal uses an odd-only sieve through $2^{28}-1$, explicitly rejects an out-of-sieve child, and repeatedly removes sinks outside $C$ to check the rank certificate. The first traversal uses trial division for inputs above its initial sieve and imposes no maximum on the reachable vertices. Both use integer arithmetic. [Reproducible verifier](prime_edges.py)
