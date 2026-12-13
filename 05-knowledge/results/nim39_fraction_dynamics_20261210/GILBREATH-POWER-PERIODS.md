# A late orange near the wall must pass through raw eight

**PROVED.** Let $q_0=3,q_1=5,\ldots$ be the odd primes, $g_i=(q_{i+1}-q_i)/2$ and $A(t,x)=(D^tg)_x$ for adjacent absolute differences. For each fixed $0<\delta<1$ and all sufficiently large $n$, simultaneously for $0\le x\le n^{1-\delta}$, the following statements hold.

1. **No period with a fixed power saving.** The word of signs of $q_x,\ldots,q_{x+n}$ modulo four has no period at most $n^{1-\delta}$. This remains true with independent positive savings for the starting index and the period.
2. **A late payment on the actual winning route.** Suppose $A(n-1,x)=h>0$ is even. For every fixed $0<b<1$, some *odd* sibling is paid strictly after depth $\lfloor n^b\rfloor$, on the path of larger parents leading to this cell.
3. **Two compulsory losses for the fours.** For some absolute $c>0$, an orange apex $h\ge2$ has height at least $h+1+\mathbf1_{2\mid h}$ on its own ancestry at **every** depth $0\le d\le c\log\log n$. Thus the earlier height is always at least four in half-gap units, or eight raw. In particular no half-gap at most three can supply a sufficiently late violation here.
4. At every fixed column the count of **each** parity among the first $n$ readings divided by $\log\log n$ tends to infinity. More generally, for fixed $0<b<1$, no dyadic $P\le n^b$ is a temporal period on $[\lfloor n^b\rfloor,n)$ for these starts.

This strengthens the [square-root prime-race bound](GILBREATH-PRIME-RACE.md). In that argument the discrepancy forced by the prime squares is compared to the **length** of one period. Here we compare to the **actual prime discrepancy inside the first copy**. A zero further to the right would enlarge that discrepancy bound, but the very same zero also gives a larger lower bound across the full window. This removes the need to know the rightmost real part.

## Two bounds with the same exponent

Let $\chi=\chi_4$ be the nonprincipal real character modulo four and $\chi_0$ the principal one. Define
$$
 \Theta=\max\left(\tfrac12,\sup_{L(\rho,\chi)=0,\ 0<\Re\rho<1}\Re\rho\right),
 \qquad S(y)=\sum_{2<p\le y}\chi(p).
$$
In particular $1/2\le\Theta\le1$. For every $\eta>0$ we have
$$
 |S(y)|\ll_\eta y^{\Theta+\eta}. \tag{1}
$$
For every fixed $0<a<1$, $0<\eta<\Theta$, all sufficiently large $X$, and every $c_0\in[-1,1]$, we also have
$$
 \max_{X^a\le y\le X}
 \left|\sum_{X^a<p\le y}(\chi(p)-c_0)\right|>X^{\Theta-\eta}. \tag{2}
$$

For (1), the case $\Theta=1$ is immediate. Otherwise take the difference of the explicit formulas modulo four for 1 and 3 at $y$ and $y/2$, truncating at height $y$. The principal terms cancel. The nonprincipal zeros with $|\gamma|\le1$ contribute $O(y^\Theta)$ by integration. Each higher zero contributes $O(y^\Theta/|\gamma|)$, summing to $O(y^\Theta\log^2 y)$ by the unit-height count. The truncation error is $O(\log^2 y)$, and removing prime powers costs $O(\sqrt y\log^2 y)$. Sum over dyadic intervals and use partial summation. These are the [explicit formula and zero count in Thorner–Zaman, pp. 9–10](https://arxiv.org/pdf/2108.10878#page=9).

For (2), suppose it fails along a sequence. Necessarily $c_0=o(1)$ there by the prime number theorem modulo four, using the full interval. Take a **fixed** pole $\rho$ of $F_\chi(s)=\sum_{p>2}\chi(p)\log p\,p^{-s}$ with $\Re\rho>\Theta-\eta/3$ and $\Re\rho\ge1/2$. Such a pole exists. For either $\psi=\chi$ or $\chi_0$, on $\Re s>1/3$,
$$
 F_\psi(s)=-\frac{L'}L(s,\psi)+\frac{L'}L(2s,\chi_0)+E_\psi(s)
$$
where $E_\psi$ is holomorphic by absolute convergence of the omitted odd powers at least three. The prime-square pole at $1/2$ has residue $-1/2$ (the alternating series give nonvanishing of both first factors there). Every zero of $L(s,\chi)$ strictly to its right supplies an uncancelled pole by the Euler product at $2s$. If $\Theta>1/2$ choose such a zero sufficiently far right, with no need for an attained supremum. [Dirichlet functions and Euler products](https://dlmf.nist.gov/25.15)

Pick $a<b<1$ so close to one that $b\Re\rho>\Theta-\eta$. Choose $\sigma>1$ sufficiently large, fixed after choosing $\rho$, and put $K=b\sigma$, $k=\lfloor K\log X\rfloor$, $R=|\sigma-\rho|$. Then $R<\sigma-5/12$ even for a nonreal $\rho$. In that closed disk about $\sigma$ cancel every other pole of both functions with a fixed polynomial $Q$, $Q(\rho)=1$. In particular cancel the conjugate of a nonreal pole, using complex coefficients. In the Taylor series at $s=\sigma-z$ the coefficient of $z^k$ in $Q(s)(F_\chi(s)-c_0 F_{\chi_0}(s))$ has modulus comparable with $R^{-k-1}$. The residue at $\rho$ stays bounded away from zero as $c_0\to0$, and the analytic remainder is $O((\sigma-5/12)^{-k})$ by Cauchy's estimate. Complex phase causes no two-pole cancellation.

Multiply by $k!/(\log X)^k$. Stirling gives magnitude $X^{E+o(1)}$ where $E=K\log(K/R)-K$. For every fixed degree $j$ of $Q(\sigma-z)$ the series expression is a fixed multiple of
$$
 \frac{(k)_j}{(\log X)^k}\sum_{p>2}
 (\chi(p)-c_0)p^{-\sigma}(\log p)^{k-j+1}.
$$
Here $(k)_j$ is a falling factorial. The failure of (2) and partial summation on the middle interval give an upper exponent $\Theta-\eta+K\log b-\sigma b+o(1)$ by unimodality. This is strictly smaller than $E$ since
$$
 K\log(\sigma/R)\ \longrightarrow\ b\Re\rho>\Theta-\eta
 \quad\text{as }\sigma\to\infty.
$$
Bound the two tails absolutely by all integers. Their upper exponent is at most $\max_{u=a,1}(K\log u-(\sigma-1)u)+o(1)$. Indeed the integral comparison under $p=X^u$ gives this concave exponent with its maximum in $(a,1)$, and the exterior integrals are bounded by their endpoint tangents. One may use $(k-j+1)/\log X$ in place of $K$ before integrating to handle $u$ near zero. Both exponents are strictly below $E$ for large fixed $\sigma$ by the strict maximum of $b\log u-u$ at $b$. This proves (2).

## Why the first copy suffices

Suppose there is a period $P\le n^{1-\delta}$, using the smaller of the savings for $x$ and $P$. Choose $1-\delta<\lambda<a<1$. The primes in the **first period** have values at most $n^\lambda$ for large $n$ by the prime number theorem. Let $c_0$ be their sign mean. Every partial sum in that period after subtracting $c_0$ is $O(n^{\lambda(\Theta+\eta)})$ by (1), since the centering term uses at most the magnitude of the whole first sum. Full copies add zero, so the same bound holds on every subinterval of the word, including the odd primes in $(n^a,n]$. Take $\eta>0$ small enough that $\lambda(\Theta+\eta)<\Theta-\eta$. Equation (2) with $X=n$ gives a contradiction. An integral number of copies is unnecessary.

## From periods to two losses

Let $m=\lfloor n^b\rfloor$. If the depth-$m$ row of the window were all even, its parity would also vanish at the least dyadic $P\ge\max(1,m)$ since absolute difference reduces to $\Delta=1+S$ with $S$ the forward shift. But $\Delta^P=1+S^P$, so the half-gap parity has period $P$. The ratios of successive prime signs are $(-1)^{g_i}$, hence the prime signs have period $2P$. This contradicts statement 1, absorbing the constant factor by decreasing the fixed saving.

By [the route gcd identity (2)](GILBREATH-ROUTE-GCD.md), this non-even row forces an odd payment after depth $m$ whenever the apex is even. The height at depth $m$ on that route is then at least $h+1$. For odd $h\ge3$ it is at least $h$. Now set $b=3/4$. The **actual ancestor at depth $m$** has an input interval of $m+1$ gaps inside the first $2n$ gaps. Its start may be far from the wall. Apply [uniform coprimality (1)](GILBREATH-ROUTE-GCD.md) to that interval with, for example, $\epsilon=1/12$. Its terminal height is at least three. Thus there is another positive payment strictly after depth $d$ and **at or before $m$** for every $d\le c\log\log n$. The payments are temporally disjoint. This proves statement 3. When the shallow height is exactly four and the final height two, there must be exactly two unit payments, one on each side of the split. The intermediate ancestor is exactly three.

Finally let $b(t,x)=A(t,x)\bmod2$. The temporal XOR difference takes $b(t,x)$ to $b(t,x+1)$. A temporal dyadic period $P$ from $m$ to $n-1$ would give $b(t,x+P)=0$ for $m\le t<n-P$. Those time samples form the left edge of a triangle with input the row at $m$. They determine that input by a triangular binary Pascal matrix with unit diagonal. Thus the input is all even, impossible by the same argument on the shortened window of length $n-P$ at $x+P$. Both the shift and the deleted length are bounded by fixed sublinear powers. Taking period one gives both symbols in each band $[\lfloor n^b\rfloor,n)$. At a fixed column iterate the band endpoints down to a constant cutoff. This gives at least $(1/|\log b|+o(1))\log\log n$ of each bit for every fixed $b<1$. Let $b$ approach one after taking the lower limit.

**Remaining gap.** The uniform gcd estimate stops at a small multiple of $\log\log n$. It gives only one early payment, and the stronger parity comparison needs the first period near the origin. For $x$ comparable with $n$, a copy may start at primes of full scale, so the two exponents need no longer conflict. Even at $x=0$ an unbounded source can pay twice and stay orange. Neither Gilbreath nor the $x\ge3t$ staircase follows.

## A raw gap of at least ten throughout the proposed wedge

**PROVED.** Fix $C>0$. For all sufficiently large $n$ and *all* starts $0\le x\le Cn$, if the apex on $n$ gaps is orange, its actual winning seed has $g_s\ge5$. This covers the full violation range $x<3(n-1)$. Moreover for $g_s=5$ the first losing neighbor must have height one, leaving four.

Apply (1) of [the gcd theorem](GILBREATH-ROUTE-GCD.md) at depth one with $N=\lceil(C+1)n\rceil$. The winner on that cut must have height at least $h+1\ge3$. Its two top parents are positive, so $g_s\ge4$. If the first winner has height three, the two adjacent gaps are equal modulo three. Two equal **nonzero** steps modulo three would make the corresponding three primes visit all residues. The only exceptional triple starts with 3 and has half-gaps $1,1$. Thus both gaps must be divisible by three, and the larger is at least six. This eliminates $(4,1)$ and $(5,2)$ in either order. It also gives a useful alternative for any seed. A first winner of exactly three must come from a jump of raw size at least twelve.

**Equality throughout the wedge.** If $g_s=5$, the next payment cannot be zero. Such a payment would require the outside gap to repeat its neighbor, either one or five. Neither may repeat by the same modulo-three test. At depth two the height must still be at least three by uniform coprimality. Thus the opening is forced to be $5\to4\to3$, and the only possible finish is two. Write $j$ for the unique subsequent payment, from three to two. There are no other positive payments on this path. For every fixed $\epsilon>0$ sufficiently small, eventually
$$
 \exp(c_C\sqrt{\log n}/\log\log n)<j\le n^{7/12+\epsilon}.
$$
For the upper bound apply the gcd theorem at cut two to the ancestor at depth $\lfloor n^{7/12+\epsilon}\rfloor$, with smaller slack. For the lower bound the lossless two segment forces the entire depth-$j$ row of the final triangle even by (2) of the gcd theorem. This contradicts the [uniform parity bound on intervals of positive relative length](GILBREATH-STAIRCASE-COLLATZ.md) if $j$ is too small. Also the preceding plateau of threes forces all second differences on the ancestor at $j-1$ to be multiples of three. So all its **first** differences are $1\bmod3$, since they include 4 and 1.

**Near the wall the minimum source is at least twelve raw.** If $x\le n^{1-\delta}$ then statement 3 at depth two already rules out $g_s=5$. In fact for **either** $g_s=6$ or $g_s=7$ the winner is exactly four by depth four. Its first height is at most five, since $(7,1)$ fails modulo three. A lossless five from depth one through four would make the five top gaps equal modulo five by (2) of the gcd theorem. Their common residue is one or two. That is five equal nonzero prime steps modulo five, forcing a composite among the six primes. For the small-prime exception the first six odd primes have no such pattern, and neither do the six starting with 5. Statement 3 gives the matching lower bound four.

**The remaining six plateau for seeds six and seven.** For such a near-wall path, after the opening down to four, the only possibilities are
$$
 4\longrightarrow3\quad(h=3),\qquad
 4\longrightarrow3\longrightarrow2\quad(h=2)
$$
with repetitions. Let $j$ be the depth at which the winner first becomes three. Then for every fixed $0<\epsilon<5/12$, eventually
$$
 c\log\log n < j \le n^{7/12+\epsilon}.
$$
If there is a change to two at depth $k$, then $k>n^b$ for every fixed $b<1$ eventually. To prove this split at $m=\lfloor n^{7/12+\epsilon}\rfloor$ in the preceding proof, reducing the slack in (1) of the gcd theorem as necessary. In the even case there is an odd payment after $m$ and a positive one between depths four and $m$, using both remaining units. In the odd case a positive payment between depths four and $m$ uses the one remaining unit. The shallow cut bound keeps the path at four through $c\log\log n$. The late odd payment test for arbitrary $b<1$ proves the assertion for $k$.

There are three simultaneous spatial constraints. Here an ancestor's interval always means its actual interval of top gaps.

* Up to the ancestor at depth $j-1$, all row-four entries in that triangle are multiples of four by (2) of the gcd theorem applied to the lossless four segment. Thus the row-three entries are constant modulo four.
* On the ancestor just before the drop to two, or on the final apex if it is three, **the entire row at depth $j$** of its triangle is divisible by three. Indeed the remaining three segment is lossless. Its preceding row is constant modulo three, necessarily $1\bmod3$ because it contains the paying pair $(4,1)$ in one order or the other. In particular that preceding row has no zero.
* In the even case the entire depth-$k$ row of the final triangle is even by the lossless two segment. These rows and intervals are nested. The first two congruences come from different cuts and cannot be combined entrywise by the Chinese remainder theorem.

For a sharp test of the bottleneck, consider all cuts $r\le n^{7/12+\epsilon}$ inside the first $2n$ gaps. A uniform upper bound $O(n^{1-\eta})$ for the longest run of entries $1\bmod3$ there, with any fixed $\eta>0$ such that $7/12+\epsilon<1-\eta$, would eliminate seeds six and seven for near-wall orange. Indeed the forced run on cut $j-1$ has length at least $\lfloor n^b\rfloor-j+1$ for any $b$ strictly between $1-\eta$ and one. This estimate is **OPEN**.

**FINITE-EXACT search for the forced configuration.** Run `python3 -B gilbreath_six_plateaus.py` with NumPy. On the 664,578 odd primes through $10^7$, including all full rows until the first binary row at depth 134, the longest $1\bmod3$ run containing adjacent 4 and 1 in either order had 20 entries. It occurred at depth one over the prime interval $3813773$ through $3814127$. Marking the larger of that pair by the height of its actual winning seed gives the following maxima over the same universe.

| seed half-height | longest such run | deepest orange from seed | a source prime at that depth |
|---:|---:|---:|---:|
| 5 | 17 | 20 | 9165241 |
| 6 | 13 | 19 | 3342589 |
| 7 | 17 | 21 | 9997583 |

The two maxima in each row need not share an occurrence. The run test checks a necessary condition for the lossless three strand and can include spurious cases. For example on the actual half-gap tape $(14,1,2,3,4,5,1,5,1,5,1,2,15,1,6,6)$ from 21529 to 21673 the winner starts at $21577\to21587$, pays ones at steps 1, 2 and 12, and remains at two through depth 15. This shows why a bound on the two opening steps alone is insufficient.
