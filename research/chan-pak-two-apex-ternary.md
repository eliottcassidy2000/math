# The first two heights of the unrestricted two-apex chart and a 7, 23, 61 lift

**PROVED with FINITE-EXACT lemmas.** Two independently moving apices give four choices per site and three path slots. At the high end of a fixed width the extra choice is lost. The exact largest and second-largest ordinary counts have gaps asymptotic to $6^k/3$ on $2k$ sites and $2\cdot 2^k$ on $2k+1$ sites. The two maximal-height branches encounter 23 simultaneously and separate at $23^2$. A common width parameter permits independent higher digits at 7, 23 and 61. None of these statements rules out smaller heights on longer spines. The exact Chan–Pak target remains **OPEN**.

## 1. The ordinary counts

Fix the directed apex arc $a\to b$ and a totally ordered transitive chain of $m$ other vertices. A column is $2u+v$ where $u,v$ indicate whether $a,b$ beat the site. All $4^m$ words are allowed. Changing the apex orientation can be absorbed by interchanging their names. The [two-apex transfer](lagrange-chan-pak-two-apex-hankel-and-gilbreath-cut.md) partitions paths by the order of $a,b$, then into three slots filled in chain order. The previous [coarse placement](../05-knowledge/results/chanpak_pair_line_census_20261115/TWO_APEX_COARSE_PLACEMENT.md) uses a two-slot cover reader. The observable here is $H$ alone.

Use $h_z(d)$ for the height of the word $3^d\, z\,0^d$ (the powers in this word mean repetition). For $d\ge1$ use the following coefficients in the basis $1,2^d,3^d,4^d,6^d,9^d$.

| central string $z$ | 1 | 2 | 3 | 4 | 6 | 9 |
|---|---:|---:|---:|---:|---:|---:|
| empty | 15 | −22 | 4 | 13 | −8 | 2 |
| 0 or 3 | 15 | −33 | 8 | 26 | −20 | 6 |
| 1 | 17 | −34 | 8 | 27 | −20 | 6 |
| 2 | 19 | −36 | 8 | 27 | −20 | 6 |
| 10 or 31 | 17 | −51 | 16 | 54 | −50 | 18 |
| 20 or 32 | 19 | −54 | 16 | 54 | −50 | 18 |

The finite transfer check determines the formulas for every $d$. Each extreme-letter transfer $T$ satisfies $T(T-I)(T-2I)(T-3I)=0$ by exact matrix multiplication. For $d\ge1$ each side of the central word contributes a linear combination of $1,2^d,3^d$ by polynomial interpolation. The six products are distinct, so checking $d=1,\ldots,6$ in each row suffices.

**Extremal theorem.**

* At $m=2k$, $k\ge4$, the unique maximizing word gives $E(k)=h_{\varnothing}(k)$. The second height $F(k)=h_{10}(k-1)$ is realized by precisely the two words in its row.
* At $m=2k+1$, $k\ge2$, the unique maximum $O(k)=h_1(k)$ and unique runner-up $L(k)=h_2(k)$ differ by exactly $2^{k+1}-2$.

Uniqueness here counts words in this convention. Every extremizer displayed is strong by its head and tail. At even widths 4 and 6 the proposed second-height formula would already fail, as the respective words `3120` and `331200` give 43 and 485, above 41 and 479. Thus the lower threshold for the even theorem matters.

## 2. Why almost all columns become compulsory

Write $r=2/3$ and $D=2-H/3^m$. This is the sum, over the two apex orders, of rejection probabilities for independent uniform ternary assignments. If one apex loses at position $i$ (numbered from one), assigning that site as the first in its following slot rules out the path. The event has probability $r^{i-1}/3$ in either order. Similarly an apex win at site $i$ can fail as the last site of its preceding slot. Hence
$$
 D\ge r^i\ \text{at any zero bit},\qquad
 D\ge r^{m+1-i}\ \text{at any one bit}. \tag{1}
$$
In particular if $D<r^b$ the first $b$ columns are 3 and the last $b$ are 0. To avoid losing the top competitor it suffices to retain $H\ge F(k)$ or $H\ge L(k)$, respectively. The formulas give $D\le(25/3)r^k$ for the even test and $D\le(20/3)r^k$ for the odd test. Thus (1) forces at least $b=k-6$ and $b=k-5$ guard columns at each end, respectively, taking zero if negative.

To sharpen this, add the four bad-contact probabilities per order, ignoring empty slots. For each of the two rows each bit pays $r^i$ if zero and $r^{m+1-i}$ if one, after summing over both orders. The minimum of this sum is $8r^k-8r^m$ in even width and $(20/3)r^k-8r^m$ in odd width, attained with ones on the left and zeros on the right, either choice in the odd center. For each deviation at position $i\le k$ on either side, indexing from the nearer end, add $r^i-r^{m+1-i}$ to the minimum.

Overcounting has a uniform bound. With $b$ guards, a first-contact failure requires its slot missing from the first $b$ places and a last-contact failure requires its slot missing from the last $b$. In each order the four first-last intersections have probabilities at most $r^{2b}$ by disjointness of the guard blocks. The two first failures together and the two last failures together each cost at most $3^{-b}$ since the missing slots are distinct. Subtracting all pair intersections gives a lower bound on $D$, valid even if the empty middle slot also causes rejection. Thus for $m=2k+e$, $e=0,1$, with $b=k-d$, the total deviation cost divided by $r^k$ is at most
$$
 B_e(k,d)=\frac{1-e}3+8r^{k+e}+8r^{k-2d}+4\cdot 3^d2^{-k}.
$$

For all $k\ge13$ apply the following improvements of $d$.

* Even $6\to5\to3\to1$, then $B_0(k,1)<2/3$.
* Odd $5\to3\to0$.

Each arrow $d\to t$ uses $B_e(13,d)<r^{-t}-r^{1+t+e}$ and monotonicity in $k$. A deviation through site $k-t$ is too costly. In even width only the two central columns remain, with at most one deviating bit since each costs $1/3$ after scaling. In odd width only one middle column remains. Comparing the table gives the announced winners. For smaller widths the [checker](../04-computation/experiments/chan_pak_two_apex_ternary.py) uses the initial guards from (1) and exhausts at most twelve free columns by splitting at the middle, including both apex orders. Its counts are bounded by $2\cdot3^{25}$ and all products are nonnegative integers.

## 3. A sparse region much wider than the first gap

Let $X=3^m$. At chain length $m$, for fixed
$$
 \log_3\sqrt6 < \theta <
 \frac{(2\log3-\log(3/2))\log4}{(2\log4-\log(3/2))\log3}
 =0.955146\ldots,
$$
the number of attainable integers in $[2X-X^\theta,2X]$ is $O(X^{\theta-\eta})$ for some $\eta>0$. Indeed (1) imposes $b=(1-\theta)\log X/\log(3/2)+O(1)$ guards on each side, rounding down strictly below the equality boundary. This leaves at most $4^{m-2b}$ possible words. The interval contains the maximum for large $m$, since its deficit in absolute count is of order $X^{\log_3\sqrt6}$. For every smaller fixed exponent than $\log_3\sqrt6$ the corresponding interval is empty for large $m$.

So even the four-letter alphabet cannot fill the top of its own natural ternary scale. Longer chains, including those placing the same target in the interior of a different width, escape this count.


## 4. An exact adjacent-width lift at three primes

For a row $G$ and data $(p,h,j)$ write $q(t)=G(j+ht)/p$. The table gives the complete zero classes modulo $h$ for the indicated rows, and $q(0)$ and $q(1)-q(0)$ modulo $p$ using the exponential formulas, even when the first few widths fall below the extremal threshold.

| $G$ | $p$ | $h$ | $j$ | $q(0)$ | digit multiplier |
|---|---:|---:|---:|---:|---:|
| $E$ | 7 | 6 | 4 | 6 | 4 |
| $O$ | 7 | 6 | 3 | 4 | 0 |
| $L$ | 7 | 6 | 3 | 2 | 3 |
| $E$ | 23 | 11 | 9 | 16 | 2 |
| $O$ | 23 | 11 | 9 | 11 | 14 |
| $E$ | 61 | 60 | 20 | 51 | 56 |

In contrast, $F(k)$ never vanishes modulo seven. For each row $2^h,3^h$ are $1\bmod p$. The binomial theorem applied to each basis term gives
$$
 q(t+u p^a)\equiv q(t)+u p^a(q(1)-q(0))\pmod{p^{a+1}},\qquad a\ge0 .
$$
Every nonzero multiplier therefore gives a permutation at every precision by induction on digits. This is the mechanism of the [earlier $4+6m$ lift](chan-pak-natural-count-actions.md), now for the maxima and runners-up over **all** two-row assignments at their widths.

* Both maximal branches pay a compulsory factor three whenever divisible by seven. From the table of coefficients $E(k)\equiv x^2-x$ and $O(k)\equiv 2-x$ modulo three for $x=2^k$. Thus neither maximal branch can equal $7p$ for a prime $p>3$. The runner-up $L(3+6m)$ escapes that factor. Its quotient and the next even maximum satisfy
$$
 \frac{L(3+6m)}7+\frac{E(4+6m)}7\equiv1\pmod7 .
$$
Their next-digit multipliers are 3 and 4. The remaining maximum $O(3+6m)/7$ is always 4 modulo seven.
* The two maxima meet at $23\mid E(k),O(k)$ exactly for $k=9+11t$. To obtain another factor 23 the two required values of $t\bmod23$ are 15 and 14 respectively. The common valuation is therefore exactly one.
* Set $k=20+660t$. At these widths $E(k)$ is divisible by $23\cdot61$, $O(k)$ by 23, and $O(k+1),L(k+1),E(k+2)$ by seven. For every $a,b,c\ge1$, the map
$$
 t\longmapsto\left(
 E(k)/23\bmod23^a,\quad E(k)/61\bmod61^b,\quad E(k+2)/7\bmod7^c
 \right)
$$
is bijective on the residues modulo $23^a61^b7^c$. The three parameter steps within the rows of the table are $660/11=60$, $660/60=11$ and $660/6=110$, all units at the corresponding primes. The claim follows by the Chinese remainder theorem. Thus all these digits can be prescribed even on the exceptionally sparse upper layer. Prescribing them can still leave the compulsory integer factor that blocks a prime cofactor.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_two_apex_ternary.py` with NumPy. The test checks the matrix annihilators, the six-term coefficients, guard inequalities, the two leading heights and multiplicities through 25 within the stated ranges, and the residue and slope tables. The proof applies at all larger widths.

