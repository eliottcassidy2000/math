# An exact-order tail for the affine Collatz merge time

**PROVED.** Let $Y$ be Haar on $\mathbb Z_2$, let $T(2x)=x$, $T(2x+1)=3x+2$, and start the two orbits at $Y$ and $3^jY+e$, where $j\in\mathbb Z$ and $3^{\max(0,-j)}e\in\mathbb Z$. Exclude the identity $(j,e)=(0,0)$. For each fixed such start the time $\tau$ until the affine relation between the orbits becomes the identity satisfies
$$
           c_{j,e}\,n^{-1/2}\ \le\ \Pr(\tau>n)\ \le\ C_{j,e}\,n^{-1/2}
           \qquad(n\ge1).
$$
Thus $\mathbb E\tau^p<\infty$ for $0<p<1/2$ and $\mathbb E\tau^p=\infty$ for $p\ge1/2$. This removes both logarithms from the earlier sketch. The asymptotic coefficient of $n^{-1/2}$ remains open. The pointwise integer Collatz problem has different quantifiers. [THM-4581, Haar coalescence of affinely related Collatz orbits](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

## Cost until hitting a level

Write $i=|j|$ for the current absolute slope exponent in the affine pair chain of THM-4581. Its embedded successive jumps from positive levels form a simple symmetric random walk. The physical time charged to a visit at $i>0$, including its outgoing jump, has conditional mean at most $4+v_2(i)$ by THM-4581(1d). This bound holds at entry, before the exit direction is known. Stop at the first visit to $0$ or $L$. From $1\le a<L$ the probability of exiting at $L$ is $a/L$. The expected number of visits to $1\le i<L$ is
$$
         G_L(a,i)=2\,\frac{\min(a,i)(L-\max(a,i))}{L}\le 2a.
$$
For example the formula solves the Dirichlet difference equation in $a$ with unit source at $i$ and zero boundary values. By conditioning at each visit's entrance, the expected physical time before exit is at most
$$
  \sum_{i=1}^{L-1}G_L(a,i)(4+v_2(i))\le 10aL.
$$
Here $\sum_{i<L}v_2(i)=\sum_{r\ge1}\lfloor (L-1)/2^r\rfloor<L$. This occupation-weighted estimate is the source of the improvement. It holds for every offset at the starting level.

## Paying for all excursions

At the $r$th return to level zero write $e_r$ for the integer offset. Let $J$ be the number of actual excursions until absorption, counting a departure and the subsequent return as one excursion. Fix $0<\theta<1$ and use $Z(e)=1+|e|^\theta$. THM-4581(2) gives $\mathbb E[Z(e_{r+1})\mid e_r]\le\rho Z(e_r)+B$ with $\rho<1$. THM-4581(3iii) constructs from every zero-level offset a finite itinerary to the identity. These two proved statements imply
$$
                  \mathbb E_{0,e}\sum_{r<J} Z(e_r)\le C Z(e).
$$

Indeed choose a finite set $S=\{Z\le M\}$ large enough that outside $S$ the drift bound is $\eta Z$ for some $\eta<1$. Until first entry into $S$ the expected cumulative $Z$ is at most $Z(e)/(1-\eta)$, by summing the drift on the killed chain. From $S$ the probability of absorption within $D$ excursions is at least $p>0$ by finite access and finiteness of $S$. Extend the return chain constantly at the identity after absorption. Over the next $D$ excursions the unconditional expected sum of $Z$, including its value at $D$, is uniformly bounded by iterating the original drift. After a failed attempt use the killed-chain estimate until the next visit to $S$, multiplied by the indicator of failure before taking expectations. The expected cost of this entire attempt, conditional on its start, is uniformly bounded. The probability that an $r$th additional attempt is needed is at most $(1-p)^r$. Summing these costs proves the estimate, including $\mathbb E J<\infty$.

From $(0,e_r)$ the initial holding time and the departure cost $v_2(e_r)+1$ physical steps. They have finite expected cumulative cost, since $1+v_2(e)\le C_\theta Z(e)$ for $e\ne0$. During each ensuing positive-level excursion keep its elapsed cost only up to its first $0$ or $L$, and continue to index the excursions by the actual return chain. The conditional probability that this excursion hits $L$ is $1/L$. The conditional expected positive-level cost kept is at most $10L$. Consequently
$$
 \Pr(\text{some excursion hits }L)\le\mathbb E J/L,\qquad
 \mathbb E(\text{sum of all truncated costs, with departures})\le C Z(e)(1+L).
$$
On the event of no high excursion this sum equals the actual absorption time. Markov's inequality therefore bounds its tail by $C Z(e)(1/L+(L+1)/n)$. Take $L=\max(2,\lceil\sqrt n\rceil)$.

For an initial level $a=|j|>0$ first wait for its arrival at zero. Its probability of visiting $L>a$ beforehand is $a/L$, and its expected time stopped at either endpoint is at most $10aL$. Its offset at first return has finite $\theta$th moment by THM-4581 proof 3(ii), using $G(a,i)=2\min(a,i)$. The zero-level bound has linear dependence on $Z$, so averaging it over that first offset and including the first passage gives the same upper order. One may choose $L=\max(a+1,\lceil\sqrt n\rceil)$. Finally a first passage from any positive level, or from level 1 after a zero-level departure, survives $n$ embedded jumps with probability $\gg n^{-1/2}$ by simple random walk reflection. At most $n$ jumps occur in $n$ physical steps. This gives the lower bound, including even nonzero zero-level offsets whose departure time is deterministic. At a fixed time an equality of the two states with a nonidentity affine relation can occur only at a single conditional Haar address, so this absorption time also equals the first physical merge time almost surely.

For the ordinary-neighbor start $(0,1)$, $b_k=\Pr(\tau>k)$ controls the total adjacent variation of any bounded observable of a parity section's slope and endpoint. This turns the preceding time bound into a one-step shell mixing rate. [Section equidistribution and dyadic eigenvalues](SECTION-LIMIT.md)
