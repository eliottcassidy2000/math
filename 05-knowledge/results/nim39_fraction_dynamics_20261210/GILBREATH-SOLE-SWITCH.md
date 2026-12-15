# The exceptional winner can be the only cheap switch

**PROVED for synthetic positive integer tapes.** In the [first failures of weight six](GILBREATH-RETIMED-SIX.md) the selected switch can be made the **only** one on its positive base paying just three times through the switch. All other switches on that base pay at a fourth date, even if the same four has a switch on each side. The subsequent wall comparison adds one more payment to the chosen path. The entire triangle from row three onward stays unchanged. The top entries stay in $[1,48]$.

For typical members there are $\gg n/\log n$ such switches, and $\gg n/\log n$ with disjoint top supports. We keep the growing ranks, the earlier primitive cuts and the unpaid turns from that construction. We also reduce the number of zeros in row two from almost its entire length to exactly $2(Q-1)$. This identifies a limitation of the [sieve test for that row](GILBREATH-RETIMED-WHEEL.md#consecutive-primes-exclude-even-a-sparse-repair-of-these-lifts). Row **three** still has almost all entries zero. The wheel lift and the modification here are separate choices of the inverse rows.

## One edge of one four

Use $S=2^m-1$, $Q$ dyadic of order $m$ as in the [construction](GILBREATH-RETIMED-SIX.md), and write $w=(1,2,1+3z_0,\ldots,1+3z_S)$. Compress the winner at $(S,2)$ on this shorter tape back to row zero. Let $j$ be the index of its four and record which neighboring one it defeats. Assume there are two or more entries one among $w_2,\ldots,w_{j-1}$. This hypothesis holds for a proportion tending to one. Indeed the actual compressed path turns $\gg S$ times with high probability. Each left step accounts for at most two turns, so $j\gg S$, and every sufficiently long logarithmic subinterval of the binary tape has both symbols.

The original second row $b$ has marks $w_i$ at $iQ$, with zero elsewhere. Build a second row $b'$ as follows. Keep $b'_0=1$. Let $C_i$ be the value on the open interval $((i-1)Q,iQ)$ for $i\ge1$. Start $C_1=0$, $C_2=4$. Normally leave the level unchanged at a mark. At the **first and last** preceding ones among $w_2,\ldots,w_{j-1}$ and at the target use the following rules.

| Chosen four defeats | New levels after the two preceding ones | At $j$ | At $j+1$ |
|---|---|---|---|
| left neighbor | $2,0$ | $0\to8$ | no change |
| right neighbor | $6,8$ | $8\to0$ | $0\to2$ |

The last column is used only if present. A level just after the final mark may be virtual. In the first case the last preceding one is precisely $j-1$. In the second case the entry $w_{j+1}$ is one. Hence at every mark $i\ge1$ the two levels agree or differ by $2w_i$. Put
$$
 b'_{iQ}=
  \begin{cases}
     C_i+w_i& C_i=C_{i+1},\\
     (C_i+C_{i+1})/2 & C_i\ne C_{i+1}.
  \end{cases}
$$
The two adjacent absolute differences at a mark are exactly $w_i$ wherever defined, so $Db'=Db$. All levels are even and all mark parities agree with their originals. There are precisely two zero intervals, the initial one and the one on the selected side. Thus $0\le b'\le12$. Integrate twice starting at one, with the same signed rule as in the bounded example using thresholds 12 and 24. This gives a positive input beginning with one, bounded by 48, with row two $b'$. Rows zero, one and two at the wall still start with one. The later wall, including the first failure, is unchanged.

Every compressed comparison of one against four on the suffix occurs at date $Q+2$ on the expanded tape. When traced back it moves straight to the corresponding side of a four in row three. At date three the payment there is the smaller of the mark and the adjacent level. This is zero **only** on the selected side of $j$. A four at any other mark has both neighboring levels positive. Even if the opposite side of $j$ gives a second switch, that side pays four at date three. All positive payments on those sides are at least two. Dates one and two remain positive for everyone. The first two inverse rows are free to change the amounts. The winning path therefore pays exactly at
$$
                 1,\quad 2,\quad Q+2,\quad (S+1)Q+2.
$$
It keeps weight six. Other switches have times $1,2,3,Q+2$ **before** any further route to the wall.

The earlier cut and rank claims follow since row three is unchanged. For primitive cuts at depths zero through two, use a supported primitive row-three cut in each indicated interval. For rank use exactly the same $\Delta^3 f=b'\bmod2=b\bmod2$ comparison on disjoint rows. The interior turns occur long after date three.

**FINITE-EXACT.** Run `python3 -B gilbreath_single_cheap_switch.py` with NumPy. The [checker](gilbreath_single_cheap_switch.py) examines all 530 shorter words from $m=3,4,5$. The hypothesis holds in 495, with 220 left and 275 right victories. It traces every switch in those cases, then checks four larger seeded examples through the actual wall. At $n=16,402$ just **one of 484** switches, at column 8,224, escapes date three. Its top gap is 29 and its payments are $12,13,1,1$.

**Boundary.** A lower bound even for the costs of *every other comparison* can leave the unique winning comparison untouched. The mechanism is the independent choice of the incident baseline on the face through which the winner actually passes. A sufficient prime obstruction would have to constrain this choice, its later analogues, or the entire stage.

Actual consecutive primes still exclude this particular realization. The [fixed-depth tie bound](../../../research/weil_gilbreath_terminal_tie_depth_diverges_in_density.md) at depth three gives $o(n)$ zeros on that row by summing dyadic prime-value intervals. Here row three is unchanged, with at most $2(S+3)$ nonzero entries. Each edited gap affects at most four row-three sites, so reaching the prime prefix would require at least $(1/4-o(1))n$ gap substitutions. In the other direction, the example shows why a screen using only the later rows cannot price the earlier dates. Every later [centered gcd and Pascal screen](../../../research/gilbreath-centered-gcd-shared-run-screen.md) on rows three and beyond is identical for the two tapes.
