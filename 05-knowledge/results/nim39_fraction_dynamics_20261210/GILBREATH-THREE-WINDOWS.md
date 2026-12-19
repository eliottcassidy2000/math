# Erase three whole intervals on any path

**PROVED using [surviving arcs](GILBREATH-SURVIVING-ARC.md) and [prime rank bands](GILBREATH-RANK-BANDS.md).** No hypothesis about odd stretches, earlier safety, heights or the choice of winner is needed. This statement charges a parity read, which can be a free turn. It supplements the [unbounded count of individual reads](GILBREATH-TURN-RANK.md) by locating them in time.

Take the triangle of consecutive odd prime half-gaps from 3. Fix $0<\alpha<1$. At depth $n$ and column $0\le x\le n^\alpha$, take **any** path back to the top. At step $j$ from row $j$ to row $j-1$, let $d_j=1$ for a right-end deletion and $0$ for a left-end deletion, with $d_{n+1}=0$. Write $h_j$ for the parity of the current height, $p_j$ for that of the skipped parent, and
$$
 a_j=p_j\oplus((d_j\oplus d_{j+1})h_j).
$$
Exactly one of an odd skip and an odd-height turn must occur for $a_j=1$. A simultaneous occurrence cancels.

Let $D$ be the least dyadic integer at least $n^\alpha$, and let $w(m)$ count binary runs of ones. Delete any union $E$ of at most three intervals each of at most $D$ consecutive dates. Uniformly in the path, column and deletions,
$$
              \sum_{\substack{1\le j\le n,\ j\notin E\\a_j=1}}
                     w(\lfloor j/D\rfloor)\longrightarrow\infty .
$$
In particular four active dates can be chosen above $n^\alpha$ with successive distances at least $n^\alpha$. Apply the theorem with a slightly larger exponent, then greedily cover from the first late active date to the right by intervals of length $D$.

## Combine a window before splitting its digits

Use [delayed interpolation (1)](GILBREATH-PATH-BLOCKS.md#a-deterministic-rank-bound) translated to the actual support $[x,x+n]$ in prime ranks. If $[l_j,v_j]$ are the absolute gap indices in the path at $j$, its term is
$$
                   a_jP_j(v_j-i)=a_jP_j(i-l_j-1),
$$
by reflection, where $P_j(y)=\binom yj\bmod2$ for all integers. For $b\le j<b+D$ put $c=l_b+1$. Then $0\le l_b-l_j\le j-b$. Vandermonde gives
$$
  P_j(i-l_j-1)=\sum_{z=0}^{l_b-l_j}
        \binom{l_b-l_j}{z}P_{j-z}(i-c).
$$
Every order on the right is **still in the same window**, since $j-z\ge b$. This is the key consequence of a path moving at speed at most one. One may assign any overlap to either window.

In each such sum the high quotients of the orders by $D$ are either a singleton or two consecutive integers. In the latter case $Q-1,Q$ share the mask $Q\mathbin{\&}(Q-1)$. After it is removed each residual bit test requires at most one run. The low coefficients are arbitrary functions of $i\bmod D$, including the translation. Hence a whole window costs only one unrestricted translated mask and two run tests. Every active date outside the deletion costs at most $w(\lfloor j/D\rfloor)$ run tests.

If the sum were bounded, avoid the finite list of run periods and their boundaries on a fixed internal power band above $n^\alpha$ as in [the two-mask proof](GILBREATH-TWO-MASKS.md#from-masks-back-to-payments). This band lies in the support even for the moving column $x$. The signs on it have an arbitrary low periodic table and at most three remaining tests. An unattained spectral edge contradicts the [local three-mask exclusion](GILBREATH-SURVIVING-ARC.md#three-translated-masks-with-an-arbitrary-low-table). At an attained edge each test gives at most four possible low words on aligned rows above the periodic cutoff, so there are at most 64 rows. The separated-row theorem with 65 distinct words on a still smaller power band gives the contradiction.

## A consequence for actual payments

On the actual winner, suppose the dates with a turn at odd height **and an even skipped parent** after $n^\alpha$ are covered by $r\le3$ intervals of length at most $n^\alpha$. Then for all sufficiently large $n$ there are at least $4-r$ odd payments after $n^\alpha$ separated from one another by at least $n^\alpha$ and outside those intervals. Otherwise greedily cover the remaining odd skips by at most $3-r$ additional windows and use the theorem with a slightly larger exponent. A turn counted here can have a positive even cost or zero cost. A straight unpaid path cannot supply an active read.

This tests where the direction changes occur even on a very long odd stretch. The [short-stretch theorem](GILBREATH-FOURTEEN.md) counts more payments when its length assumption holds. **OPEN.** Arbitrarily dispersed turns beside zero remain possible in the path argument.

## What six must do beside zero

**PROVED.** Consider a sufficiently late first failure of half-gap height two from a source half-gap six. Use the last earlier wall one at $s$. Fix $2/3<\alpha<1$. Between $D$ and $s$, even after deleting any two intervals of $D$ dates, the total weight $w(\lfloor j/D\rfloor)$ on **actual changes of direction at height three with zero payment** tends to infinity. In particular three such turns have pairwise time separations at least $D$. When the weight of $\lfloor(s+1)/D\rfloor$ stays bounded, one may delete **three** intervals and force four separated free turns.

Here is why the arithmetic selects the three. The total bill is four, with the last unit at $s+1$ and no payment later. There is a positive opening at date one and another by $\lfloor n^{2/3}\rfloor$ by [primitivity](GILBREATH-ROUTE-GCD.md). With three positive payments these are all the dates. With four positive payments all are units. The first leaves height five, so the second date is bounded by [the delayed payment obstruction](GILBREATH-FOUR-DATES.md#what-a-delayed-second-payment-costs-in-height), since $5$ cannot divide the first unit. Primitivity after that bounded date forces the third payment by $\lfloor n^{2/3}\rfloor$. Thus in either case the height is three throughout $[D-1,s]$ and every step from $D$ to $s$ is free.

At these steps $a_j$ is exactly the turn bit. The one remaining active read above $s$ is the unit at $s+1$, because the terminal height is even. Remove it with one of the three windows, or subtract its bounded weight in the second version. Greedy covering of the late turns gives the stated separations. This addresses the same [three possible arithmetic reconstructions](GILBREATH-THREE-SEEDS.md) without selecting any of them. A spreading of turns alone does not cause the winning three to drop to two before the wall comparison.
