# What survives an unpaid turn at a raw six?

**PROVED.** Filter the prime signs by the three-site XOR $Q=1+S+S^2$. The delayed rank charge now costs at most three per positive payment and three per **run** of unpaid odd turns, however long that run lasts. Every actual winner at $0\le x\le16\,384,\ t\ge268\,599\,296$ must have at least **2,731 positive payments and unpaid runs combined**. For bounded $x$ this combined number tends to infinity. The cost in integers alone remains open.

**FINITE-EXACT.** A strict winner on actual consecutive primes can end at a raw six with **all** its nonzero delayed coefficients coming from unpaid turns. Through $10^9$ the maximum ratio of unpaid turns to integer loss on a six is four. The earliest example beating one starts from $10321\to10331$.

**PROVED, wheel obstruction.** A single explicit positive half-gap tape passes the prime admissibility test at every prime and allows one fixed source to pay twice, then turn for free forever at a raw six. This construction separates residue avoidance from the use of actual consecutive primes.

## Conventions

Start the odd primes at $p_0=3$, set $g_i=(p_{i+1}-p_i)/2$ and $A(t,x)=(D^tg)_x$ for forward absolute difference $D$. Write $h_j$ for the height at depth $j$ of the unique ancestry of a positive apex $h_t=A(t,x)$. Follow the larger parent at every step. In the forward direction, step $j$ enlarges the interval, skips a sibling of height $m_j$ and gives $h_j=h_{j-1}-m_j$. A raw four is height two, a raw six height three.

In the [one-step delayed read](GILBREATH-TURN-RANK.md), $d_j$ is the end deleted when going back from depth $j$, zero for the left and one for the right. Let $d_{t+1}=d_t$, $\tau_j=[d_j\ne d_{j+1}]$. For $j=1,\ldots,t$, write
$$
 a_j=(m_j\bmod2)\oplus\tau_j(h_j\bmod2),\qquad
 Z=\{j:\tau_j=1,\ h_j\text{ odd},\ m_j=0\}.
$$
Set $C=\sum a_j$, $M=\sum m_j=g_s-h_t$ for winning source $s$, $P=\#\{j:m_j>0\}$, and $R$ equal to the number of maximal intervals of consecutive indices in $Z$. Thus $P$ counts positive steps while $M$ counts loss in half-gap units. The [Nim weight](NIM-TURN-MISMATCH.md) is $W=\sum_j a_j w(j)$, with $w(j)$ counting binary one-runs of $j$. Put $W_Z=\sum_{j\in Z}w(j)$.

## A run forces a period-three cut

**PROVED on arbitrary nonnegative integer tapes.** For $[u,v]\subseteq Z$ let $r=v-u+1$ and $h=h_{u-1}$. At depth $u-1$, the $r+1$ cells feeding this segment of the path have residues modulo $2h$ given by a phase of the repeat
$$
 0,\ h,\ h,\ 0,\ h,\ h,\ \ldots .
$$
If all are below $2h$, this is the literal integer reading.

Indeed all $r$ siblings are zero, so the [route gcd](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes) of the cut is $h$. Divide by $h$ and reduce modulo two. The first extension has a 1 at the seed and zero at the new site. At each new extension the skipped sibling is a Pascal XOR with coefficient one on the new endpoint. This forces a unique bit there. The indicated phase, with the zero at the first new endpoint, realizes those bits. On the repeating binary word 011 the forward difference shifts the zero by one position modulo three, and the winner starting next to it sees a zero on the opposite side at each subsequent step. This proves the assertion for either initial orientation. The residues alone do not force zero integer payments.

For example, on the actual row of depth two starting at $x=1\,705\,157$ the ten entries
$$
 3,\ 3,\ 0,\ 3,\ 3,\ 0,\ 3,\ 3,\ 6,\ 3
$$
feed a nine-turn run before the last payment reduces the raw six to a four. The 6 in the cut prevents promotion of the residue pattern to an integer period.

## Three-site filtering charges the ends of each run

**PROVED.** For a binary sign word $f$ of length $t+2$, use $\Delta=1+S$ and the delayed coefficients $a_j=\Delta^j f_{l_j+d_{j+1}}$, where $l_j$ is the left endpoint at depth $j$. On $Qf$ truncate the path by dropping its two steps nearest the source, keeping the same initial orientation. The new coefficients satisfy
$$
 a'_{j-2}=a_j\oplus a_{j-2}\oplus(1-\tau_j)a_{j-1},\qquad 3\le j\le t.
 \tag{1}
$$
In fact $Q=\Delta^2+S$ and the extra site in $\Delta^{j-2}Qf$ has index $l_j+d_{j+1}+1$. The read for $a_{j-2}$ has index $l_j+2-d_j$ since $l_{j-1}=l_j+1-d_j$. These coincide on a turn. On a straight step the two sites differ by one and their XOR is $\Delta^{j-1}f_{l_j+1}=a_{j-1}$.

For the actual path, let $C'=\sum_{j=3}^t a'_{j-2}$. Then
$$
 \boxed{C'\le3(P+R).}
$$
Split $a$ into the indicator of $Z$ and at most $P$ isolated contributions from positive payments. Each isolated contribution affects at most three outputs. An interval $[u,v]$ of $Z$ contributes only at $u,u+1,v+1,v+2$ since all interior turns erase the middle term in (1). A singleton already has at most three outputs. For a longer interval the possible fourth output at $v+1$ appears only if $\tau_{v+1}=1$. But then the retained parent at that step has odd height $h_v$, so $a_{v+1}=1$. As $v+1\notin Z$, this is a positive-payment contribution. Its leading term cancels that fourth output exactly. Distinct runs use distinct cancellations. Terms outside $3,\ldots,t$ can only lower the bound.

In particular, on three adjacent zero payments (1) reads the common height parity times $\tau_{j-2}\oplus(\tau_j\lor\tau_{j-1})$. Thus the price of an uninterrupted alternation is confined to its ends. The same is true of a straight sequence.

### Permanent prime consequences

The [certified prime panel](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction) at dyadic width $B$ has differenced rank $B$. Restrict the filtered rectangle to the first $B-2$ columns of each row. Taking consecutive row differences commutes with this filter, whose $B$ by $B-2$ column matrix has full column rank by its leading ones. Thus the filtered rank is $B-2$. The whole panel fits the shortened sign interior because the last two positions used by the original panel have simply become the right guard for the filter. The translated submask rank bound remains two per selected coefficient, even on these truncated rows, since the physical stride between rows is still $B$. Editing $E$ original signs lowers the rank by at most $E$ before multiplying by the filter. Hence
$$
 6(P+R)\ge 2C'\ge B-2-E .
$$
For edited data the first inequality concerns a winner on an integer tape with that edited gap parity. At $B=16\,384$ this proves the stated cutoff with $E=0$. In particular the number of separate unpaid runs must be at least $2731-(g_s-h_t)$ throughout that range.

For bounded $x$, the [bounded-pulse elimination](GILBREATH-TURN-RANK.md#an-unconditional-recursive-rate-including-edits) applies to $Qf$ as well. Its base contradiction needs both constant sign colors on strings of length $D+1$ to defeat a $D$-periodic background. For $Qf$ ask for $D+3$ consecutive prime signs of either color, since $Q$ preserves each constant color. The inherited estimate applies with this fixed increase, enlarging the thresholds, and the remaining bit-mask induction is unchanged. For any fixed pulse bound all choices of masks are still excluded sufficiently far out. Thus $C'$ and $P+R$ both tend to infinity. These statements concern actual primes. They leave open whether the number of runs can consume most of the bill near a putative breach of $x\ge3t$.

## Actual chronological and extremal witnesses

**FINITE-EXACT.** Use **all** $50\,847\,533$ odd primes through $10^9$, ending at $999\,999\,937$. Include every complete cone of depth $t\ge1$ with $h_t\ge2$. Ties between witnesses are broken by earliest rightmost prime, then least depth. The number of cones here counts all cells, including those sharing an ancestry.

| Final height | Cells | Greatest depth | Max $\#Z$ | Longest run | Max $\#Z/M$ | Max $R/M$ | Max $C'/M$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 145,575,888 | 246 | 11 | 9 | 3 | $5/3$ | $10/3$ |
| 3 | 88,803,764 | 243 | 12 | 9 | 4 | 2 | 4 |
| $\ge4$ | 330,987,378 | 239 | 9 | 7 | 3 | 1 | $7/2$ |

The earliest strict violations of $\#Z\le M$ in the first two rows share the same winning gap $10321\to10331$.

| Event | $(x,t,h_t)$ | $M$ | $\#Z$ | $R$ | $C$ | $C'$ | $W_Z/W$ |
|---|---|---:|---:|---:|---:|---:|---|
| First six with $\#Z>M$ | $(1261,6,3)$ | 2 | 3 | 1 | 5 | 0 | $4/6$ |
| First four with $\#Z>M$ | $(1260,9,2)$ | 3 | 5 | 1 | 8 | 0 | $6/10$ |
| Max ratio on a six | $(10183598,14,3)$ | 2 | 8 | 2 | 9 | 6 | $11/12$ |
| Max ratio on a four | $(10183597,15,2)$ | 3 | 9 | 2 | 11 | 7 | $12/14$ |
| Most on a six | $(7382633,19,3)$ | 11 | 12 | 4 | 12 | 5 | $18/18$ |
| Most on a four | $(7979133,21,2)$ | 17 | 11 | 5 | 16 | 6 | $18/26$ |
| Longest run on a four | $(1705156,12,2)$ | 4 | 9 | 1 | 11 | 2 | $13/15$ |
| Longest run on a six | $(36895108,16,3)$ | 21 | 9 | 1 | 12 | 2 | $13/17$ |

The paired ratio records come from the seed $182924089\to182924099$ on the half-gaps
$$
 (3,6,5,1,20,4,11,4,5,1,5,1,2,3,22,15).
$$
Dropping the initial 3 gives the raw six. The last left extension pays one and reveals one more unpaid turn because the former apex now has a following direction. The cone with $W_Z=W$ at depth 19 starts from $130083931\to130083959$. Its forward payments are $4,4,3$ followed by sixteen zeros. The twelve selected terms all arise on that final plateau. On the other hand the two deepest survivors both start from $436273009\to436273291$ and have no unpaid turns. Short extreme examples refute pointwise inequalities but leave room for a depth-dependent bound.

## Even an all-prime wheel admits a permanent raw six

**PROVED, with finite-exact small-prime input.** Here a wheel-admissible positive half-gap tape means that for every prime the successive cumulative offsets of twice the entries miss a residue. This property allows a starting translation avoiding divisibility by any **finite** list of primes. It does not give a prime realization or impose consecutiveness.

Take the symmetric bi-infinite tape $g_{-j}=g_j$ with
$$
 (g_{3r},g_{3r+1},g_{3r+2})=(190,249,311)+180r(1,1,1),\qquad r\ge0.
$$
Its first row repeats $59,62,59$ and its second repeats $3,3,0$ on all integer indices, including across the center. Start at $g_2=311$ and extend twice to the left, paying $249$ then $59$. The next extension is left again, against a zero. Thereafter alternate right and left. This is a strict winner forever by the period-three rule. For every $t\ge4$ its loss is $308$, $P=2,\ R=1,\ \#Z=t-2$. Thus no argument using only wheel admissibility can force loss or the number of separate runs to diverge for all hot winners. The tape has increasing exterior gaps. No assertion of Cramér-scale control or fixed prime density is part of this obstruction.

To prove admissibility put $s_0=0,\ s_{j+1}-s_j=g_j$. Then $s_{1-j}=190-s_j$ and, for $r\ge0$,
$$
 (s_{3r},s_{3r+1},s_{3r+2})=
 270r^2+480r+(0,190+180r,439+360r).
$$
This uses the common-center mechanism of the [period-two quadratic wheel](../../../research/hardy_gilbreath_period_two_quadratic_wheel_proper_positive_runs_20261214.md) and [marked-center sieve](../../../research/gilbreath_many_quadratic_packets_marked_centers_and_uniform_launch_sieve_20261214.md). The actual offsets are $2s_j$, so 2 is automatic and at odd primes we can work with $s_j$. For the 94 odd primes through 500 the checker exhausts $r\bmod p$ on both sides and finds a missing residue at each prime.

For $p>500$ multiply by three and complete the squares. The first two progressions share center $-640$, and the third has center $-643$. Their common square multiplier is $810$. The reflected pair has centers $1210,1213$ and multiplier $-810$. The four centers are distinct modulo $p$, since their positive differences are among $3,1850,1853,1856$ with prime factors at most 109. For each center $c$ with multiplier $u_c$ ask for the quadratic character $\chi(u_c(y-c))=-1$. The count of simultaneous solutions is at least
$$
 \frac{p-17\sqrt p}{16}-4>0.
$$
Indeed expand $\prod_c(1-\chi(u_c(y-c)))/16$. By the [Weil bound for complete character sums](https://link.springer.com/article/10.1007/s11139-024-00888-5), a nonempty product using $k$ distinct centers costs at most $(k-1)\sqrt p$, summing to $17\sqrt p$ before normalization. Remove the four possible centers. This proves the all-prime claim.

## Replay

Run in this directory with assertions enabled.

~~~sh
c++ -O3 -std=c++17 gilbreath_hot_turns.cpp -o /tmp/hot-turns
/tmp/hot-turns 1000000000
~~~

The [checker](gilbreath_hot_turns.cpp) first tests (1) on 349,440 binary word/path pairs of depths 3 through 8, then checks the small wheel primes. It sieves the actual primes in segments. The triangle is processed in blocks of 2,048 starting positions with 512 extra gaps. Every positive apex chooses one larger parent. Since the parent of a hot winner is hot, its statistics propagate without retaining cold histories. The addition of a new step settles the turn flag for the preceding step. The last step always has turn flag zero until extended. Each record is reconstructed independently in reverse. The printed strings run from apex toward source, with L and R marking the deleted end, + a positive payment, Z an unpaid odd turn and a dot any other free step.

A block may stop once it has no hot cells. The program rejects a remaining hot cell at depth 512 in any block's owned columns. With none across the entire width at this depth no deeper hot cell can exist, since absolute differences of zeroes and ones stay binary.
