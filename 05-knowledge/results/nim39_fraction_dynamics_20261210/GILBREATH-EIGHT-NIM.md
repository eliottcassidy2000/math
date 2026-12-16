# A Nim cost on actual payments even after discarding the heaviest date

**PROVED using the cited prime-sign estimates.** Let $q_i$ be the consecutive odd primes starting at 3. Use their half-gaps, the first nonbinary wall height at $n$, and its selected larger-parent winner. Let $s$ be the last earlier wall one, and write $H_j$ for the integer height at date $j$, $m_j=H_{j-1}-H_j$ for the payment. Let $L$ be the length of the **longest consecutive interval of odd heights** from row 0 through $s$, zero if absent. A payment of two does not interrupt an odd interval.

Fix $0<\alpha<1$. Use $D$ the least power of two at least $n^\alpha$. Write $w(x)$ for the number of runs of ones in the binary expansion of a nonnegative integer, with $w(0)=0$. For any set of discarded dates $E$ put
$$
       K_E=\sum_{\substack{1\le j\le s+1,\ m_j\ {\rm odd}\\ j\notin E}}
                       w(\lfloor j/D\rfloor).
$$

* **Unconditional.** Along any sequence of first-failure candidates on actual prime prefixes with $n\to\infty$ and $L\le n^\alpha$, $K_E$ tends to infinity uniformly for $|E|\le1$. The deletion can remove $s+1$, or the most expensive odd payment.
* **Conditional.** If the supremum $\beta$ of real parts of nontrivial zeros for $\chi_4$ is attained, then for every fixed $e$, uniformly for $|E|\le e$ and $L\le n^\alpha$, we have $K_E\gg_{\alpha,e}\log n$. Even the number of such odd payments above the cutoff tends to infinity, since an arbitrary fixed number can be discarded. A uniform bound $A$ on the cost per remaining date forces $\gg_{\alpha,e}(\log n)/A$ actual odd payments.

The bounds hold for all sufficiently large $n$ subject to the stated hypotheses. In fact they apply on **every actual prime prefix** if we take $s<n$ to be the last odd wall date, follow any path to $X=(D_{\rm abs}^s g)_{n-s}$, use the skipped parent as the payment through $s$ and append a **formal** unit at $s+1$. Indeed the [terminal interpolation argument](GILBREATH-EIGHT-WINDOWS.md) only uses parity: $X\bmod2=1+(W_n\bmod2)$ by Pascal inversion, and $W_{s+1},\ldots,W_{n-1}$ are even. At a first failure the path is the selected winner and this last unit is real. The unconditional bound can discard the formal unit entirely.

Equivalently the conclusion for a first failure with bounded remaining cost is that some odd interval has length $>n^\alpha$ for each fixed $\alpha<1$ once $n$ is large. There is **no direction policy assumption**. The proof separates free turns from payments by counting only the **end of an interval**.

## The high bits cost at most three times the exit weight

Use [equations (1)–(3) of the common-origin bound](GILBREATH-EIGHT-WINDOWS.md). All prime bits $f_i=(q_i-1)/2\bmod2$ for $0\le i\le n$ are a constant plus one polynomial for each maximal odd interval $[a,b]$ and possibly one extra mask $P_{s+1}(i-u)$, where $u=n-s$. The interval polynomial is
$$
                        \sum_{r=a+1}^{b+1}u_rP_r(i-c)
$$
for one common $c$, and $P_r(x)=\binom xr\bmod2$ on the integer line. Assign it to $j=b+1$, a true odd payment. The extra mask only occurs if $H_s$ is even, hence no interval ends at $s$ then. Assign it to the last unit $s+1$. Thus all assignments are to **distinct** odd bills.

For $Q=\lfloor j/D\rfloor$, the high quotients of the orders are contained in $\{Q-1,Q\}$, since $L\le D$. Omit negative orders. Each quotient $q$ contributes
$$
                    A_q(i)P_{qD}(i-c) ,                           \tag{1}
$$
with $A_q$ arbitrary of period $D$, by Lucas. For $Q=0$ the word is already periodic. For positive $Q$, $w(Q-1)\le w(Q)+1$. More usefully the two masks have common factor $P_{(Q\mathbin{\&}(Q-1))D}(i-c)$, which clears the lowest one of $Q$. The two residual tests ask for the lowest one alone, or for the string of all bits below that one down to the scale $D$. The common factor costs at most $w(Q)$ runs and the other two at most one each. Counting the two masks separately costs at most $2w(Q)+1\le3w(Q)$.

Here a run of required bits at positions $l,\ldots,h-1$ is exactly the indicator
$$
                   i\in[c-2^l,c)\pmod{2^h}.                      \tag{2}
$$
Each run therefore has only **two** boundaries per period, irrespective of its length. All Boolean combinations in (1) are over these indicators and periodic low words. This is the step that removes the arbitrary detailed direction word inside the interval.

## Attained edge, any fixed number of exceptions

Choose a fixed power band $n^\gamma\le B\le n^\lambda$ strictly between $n^\alpha$ and $n$. For all large $n$, $D\mid B$ for every dyadic width in the band. Use the [separated rows theorem](GILBREATH-RANK-BANDS.md) with more than $2^{3e}$ distinct rows. At $\gg_{\gamma,\lambda,e}\log n$ of these widths the adjacent row XORs on ranks $[2B,(R+2)B)$ have rank greater than $3e$, for a fixed $R$. On each discarded date the order interval meets at most two quotient blocks at width $B$. By the common-origin bound it costs at most three ranks at arbitrary alignment. Thus at every one of these widths some undiscarded term fails to be $B$-periodic throughout that rectangle.

Each run (2) with period $V=2^h$ can be responsible for only $O_R(1)$ widths. For $V\le B$ it is periodic at width $B$. For $B<V\le(R+2)B$ there are only $O_R(1)$ dyadic choices. For $V>(R+2)B$ all the relevant rectangles lie in the first period $[0,V)$, and the indicator is constant unless a boundary lies in the rectangle. Each of the two boundary locations belongs to at most $O_R(1)$ rectangles by their fixed ratio. Therefore at most $O_R(K_E)$ widths can work. This proves the logarithmic cost. The [Hamming margin in the same theorem](GILBREATH-RANK-BANDS.md) also shows that the argument tolerates $n^{\gamma\beta-\epsilon}$ total errors in the predicted prime bits for each fixed $\epsilon>0$.

## Unattained edge, one exceptional date

Here $\beta>1/2$ by the functional equation. We use the [short-window period exclusion](GILBREATH-ODD-WALL-CLOCK.md#the-prime-sign-obstruction) from the [unconditional local estimate](GILBREATH-LOG-MISMATCH.md). For fixed $\delta>0$ the prime bits cannot be periodic with period at most $Z^{1-\delta}$ on an interval of length $\gg Z$ in $[Z,4Z]$ as $Z\to\infty$.

Suppose $K_E$ stays bounded on a subsequence. Keep one unrestricted mask $P_M(i-c_*)$, the common factor of the exceptional date in (1), or the constant one if absent. Everything else requires only a bounded number of run indicators, **including the two residual tests** for the exceptional date. We can choose a subband $[n^a,n^b]$ of the preceding power band, with $b-a$ bounded below, on which all these indicators have period at most $n^a$ or are constant. Indeed on the logarithmic scale mark each period $V$ and the two boundary representatives in $[0,V)$, ignoring zero. Take a closed interval in a longest remaining gap. For a period above the band there is no boundary inside it. Every smaller dyadic period divides the largest one.

Consequently on this band the word is
$$
                        U(i)+V_0(i)P_M(i-c_*),                    \tag{3}
$$
where $U,V_0$ share a dyadic period at most $n^a$. Choose $\eta>0$ uniformly with $4\eta<b-a$. If $M$ has a bit of value $H\in[n^{a+\eta},n^{b-\eta}]$, its translated bit test vanishes on an interval of length $H$ within $[H,4H]$. On that interval (3) has a power-smaller period, impossible. Otherwise take $Z=n^{(a+b)/2}$. Lower bits have common period at most $2n^{a+\eta}$. All higher bits can change only on a single translated grid with spacing greater than $n^{b-\eta}$. On $[Z,4Z]$ they change at most once, leaving a subinterval of length at least $Z$ with a power-smaller period. This too is impossible. Thus one arbitrarily complicated paid date does not suffice.

## Scope for the eight

In the four surviving profiles, the only odd intervals after the isolated 7 are the stretch at five, the stretch at three if present before $s$, or their union if five pays two directly into three. For any family with bounded remaining paid Nim cost, at least one such interval must occupy $n^{1-o(1)}$ rows. A long odd interval can still realize many free turns. The theorem leaves that escape, as well as multiple high-cost dates when the analytic edge is unattained.

**Finite illustration.** Run **python3 -B gilbreath_eight_masks.py** here. The [checker](gilbreath_eight_masks.py) takes all starting dates 0 through 16 and lengths 1 through 7 with all relevant binary endpoint movements, giving 2,159 stretches. It tests the common-origin order interval, the high-bit factorization with the smallest covering dyadic width, and the one-extra-rank bound at all alignments of widths 2, 4 and 8. It checks the algebra separately from the asymptotic prime estimates.
