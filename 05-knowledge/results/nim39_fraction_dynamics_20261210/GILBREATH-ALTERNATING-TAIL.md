# A prime winner cannot alternate and then go straight forever

**PROVED, using the prime-sign inputs in [two masks](GILBREATH-TWO-MASKS.md) and [rank bands](GILBREATH-RANK-BANDS.md).** Fix $0<\alpha<1$. In the consecutive odd prime half-gap triangle, put $W_t=A(t,0)$ and let $s<n$ be the last earlier odd wall reading. Write $X=A(s,n-s)$. On **any** path to $X$, for all sufficiently large $n$, the steps from $\lceil n^\alpha\rceil$ through $s$ cannot all be free at an odd height with directions alternating up to some date and constant thereafter. Either part can be empty. The start of the alternating part is essential here. We also prove a bound uniform in the number and locations of earlier changes of direction.

The obstruction applies to an unpaid three. In combination with [the integer loss of imbalance](GILBREATH-IMBALANCE-RECORDS.md) it can detect genuine alternative free continuations. These need not be successful continuations to the same target.

## Price only the ends of runs

Use the [phase box definitions](GILBREATH-PHASE-BOXES.md#the-cover-and-its-weight), keeping $D$ the least power of two at least $n^\alpha$. Extend the path from $X$ by left additions. Let $v_j$ be the right endpoint, $d_j=v_j-v_{j-1}$, $a_j$ the skipped parity XOR the indicator of a turn at odd height. On $D\le j<s$ mark the following dates.

* Mark both endpoints of each maximal interval of consecutive active turns, where active means $a_j=1$ and a turn means $d_j\ne d_{j+1}$. A singleton gets one mark.
* Mark each remaining active date.

**Theorem.** Fix $\alpha<\beta<1$. Cover the marked pairs $(j,v_j)$ by arbitrary [boxes](GILBREATH-PHASE-BOXES.md) of side $D$ with individually chosen dyadic moduli $B\ge n^\beta$. After erasing any **one** box the remaining total cost tends to infinity, uniformly in the covers and paths. If the spectral edge is attained the number of boxes itself tends to infinity. Thus on an odd free suffix one needs at least two separated run endpoints, even with all dates and positions reduced modulo any prescribed such $B$. If the directions alternate and then stay straight, the only possible endpoints are at the cutoff and at the transition (possibly the last date before $s$).

The date $s$ is deliberately omitted. Its possible contribution is absorbed into the terminal mask by the next identity.

## Filtering and the final direction

Write $f_i=(p_i-1)/2\bmod2$, $0\le i\le n$, $P_j(y)=\binom yj\bmod2$ with arbitrary integer arguments. Then
$$
   f_i=F_i+T_i,\quad F_i=a_0+\sum_{1\le j\le s}a_jP_j(v_j-i),
   \qquad T_i=P_{s+1}(n-i)
$$
by [delayed interpolation](GILBREATH-PATH-BLOCKS.md#a-deterministic-rank-bound) and the [last-read identity](GILBREATH-VISIBLE-MASKS.md#what-the-endpoint-is-obliged-to-show). All additions here are binary. The directions for $j>s$ are zero. If $a_s=1$, use $v_s=n$ and combine
$$
        P_s(n-i)+P_{s+1}(n-i)=P_{s+1}(n+1-i).
$$
Henceforth remove the term at $s$ from $F$ and change the translation of $T$ if required.

Use $Q=1+S+S^2$ with the forward shift $S$ as in [hot turns](GILBREATH-HOT-TURNS.md). Then
$$
      QP_j(v_j-i)=P_{j-2}(v_j-i-2)+P_j(v_j-i-1)
$$
for $j\ge2$. On a run $a,\ldots,b$ of active turns the terms at $j$ and $j-2$ cancel in the interior since $v_j-v_{j-2}=1$ for $a+2\le j\le b$. Only orders within two of a marked date remain, with translated endpoints within two of the corresponding $v_j$. For $b>a$ the two high terms even combine into **one** order-$b$ mask by Pascal. The same applies to the two low terms at order $a-1$.

If the cover theorem failed, there would be boundedly many boxes with one unpaid, each of which can be enlarged to side $2D$ to absorb these residuals. Move each date origin $r$ and endpoint origin $c$ down by two, modulo the same $B$. For $r\ge2$ the new high quotient $\lfloor(r+2D-3)/(4D)\rfloor$ differs from half the old quotient rounded down by at most one. Halving and changing by one alter the binary one-run count by bounded amounts, as does clearing the lowest set bit. For $r<2$ the new quotient is $B/(4D)$ for large $n$. So every billed cost remains bounded. Assign each term to its own marked endpoint before any cancellation.

By [the one-box expansion](GILBREATH-PHASE-BOXES.md#one-box-leaves-a-single-unrestricted-mask), on some fixed power band above $n^\alpha$ and below $n^\beta$ this leaves
$$
                 QF(i)=U(i)+V(i)A(i)                           \tag{1}
$$
with low dyadic periodic binary words $U,V$ of common period $d$ power-smaller than the band, and one arbitrary translated Lucas mask $A$. The active dates below $D$ cost only low periodic terms. In the claimed alternating-then-straight case the same reduction follows after removing the date $s$ as needed. The boundary at $D$ has bounded cost, and at most one other endpoint box is needed. The single extra mask $T$ may have either translation.

## A local exclusion with an unfiltered terminal mask

We prove that (1) is impossible on any fixed internal power band for $f=F+T$ and any translated Lucas mask $T$. It matters that the recurrence $Q$ applies to $F$ alone.

If the spectral edge is attained, take dyadic row widths strictly inside that band as in [rank bands](GILBREATH-RANK-BANDS.md). A translated mask has at most four row words by splitting its high argument with one borrow. Thus $QF$ has at most four row words. Each row of $F$ is recovered from its first two bits and the first $B-2$ entries (at row width $B$) of the corresponding row of $QF$. This gives at most $4\cdot4\cdot4=64$ rows of $f$, impossible. The same argument treats any bounded number of masks on the right of (1).

In the unattained case let $\rho>1/2$ be the spectral edge for the signs $(-1)^{f_i}$. Use the [three local prime-sign consequences](GILBREATH-TWO-MASKS.md#a-local-two-mask-exclusion). On every interval of length $\gg H$ in $[H,4H]$ a power-smaller period is impossible, the sign sum has oscillation $H^{\rho+o(1)}$, and no nonconstant affine limit is possible at that normalization. The prefix upper bound applies uniformly through $4H$.

Over the dyadic periodic words of length $d$ the operator $Q$ is invertible since $1+z+z^2$ is coprime to $1+z^d$. Let $R$ be the unique low periodic solution of $QR=U$. Wherever $A=0$ on an interval, $F$ there is $R$ plus one of the four homogeneous solutions of $Q$, namely a period-three binary word of even weight. The corresponding sign multiplier is constant one or a rotation of $(1,-1,-1)$. Either way its mean is nonzero.

Each of $A,T$ must have a set bit in every fixed subband. If one has no such bit, on a smaller subband it is low periodic by freezing its high tests away from their common translated grid. If $A$ is low, replace $U$ by $U+VA$ and use the periodic inverse. A single remaining mask $T$ can be suppressed on a comparable interval by any interior set bit, or absorbed into a low period on a smaller band. If $T$ is low instead, suppress $A$ in the same way. Either case leaves a forbidden short period.

## Why the period-three phase is harmless

Choose bits $H$ of $A$ in five successively larger fixed subbands with positive exponent gaps, with at least one set bit of $T$ in each gap and between $d$ and the first subband. On $H$ consecutive sites in $[H,4H]$ we have $A=0$. As in the [two-mask proof](GILBREATH-TWO-MASKS.md#each-mask-must-carry-bits-in-every-internal-power-band), no bit of $T$ in $[\epsilon H,H/8]$ for fixed $\epsilon>0$ can occur eventually. Its zero half would expose a short period on a comparable interval. Higher tests of $T$ at or above $H/8$ change only on one grid at spacing at least $H/8$. They must all pass on a subinterval $I_H$ of length $\gg H$ where they are constant. The remaining tests have a common dyadic period $P=o(H)$, including $d$.

Select three of the five scales, $H_0,H_1,H_2$, with the same homogeneous sign type (constant or nonconstant). Their rotations can differ. Write $T=P_M(i-e)$ using reflection if needed, and split into blocks $i=e+td+r$, $0\le r<d$. On $I_H$ before the sign multiplier, the actual signs consist of two **fixed** words of length $d$ with means $u,v$. These come from $R$ and the low bits of $T$. The second word occurs when a submask test on $t$ passes, with frequency $p_H=2^{-s_H}$ where $s_H$ counts required bits of $T$ from $d$ up to but excluding $H/8$. The frequency drops by at least a factor two between chosen scales.

On $I_{H_0}$ each word occurs completely in every required phase, because $3P=o(H_0)$ and $P$ is coprime to three. Thus every subword of either word multiplied by any relevant rotation has sum $O(E)$, $E=H_0^{\rho+o(1)}$. The same holds for the unmultiplied words by averaging rotations and dividing by the nonzero mean $\mu$ of the phase.

For an integer interval $J\subseteq I_H$ we claim
$$
 \sum_{i\in J}(-1)^{f_i}
   =\mu\{u+(v-u)p_H\}|J|
     +O(E\log H+|v-u|p_H P).                                  \tag{2}
$$
The two partial blocks cost $O(E)$. For complete blocks the sums of the first word and of the difference between the two words are functions of $t\bmod3$ of magnitude $O(E)$. Their respective means are $d\mu u$ and $d\mu(v-u)$. Counting the submask test in complete periods and one remainder costs the second error term. For either nonconstant Fourier mode let $\omega$ be a primitive cube root of unity. On **any** aligned dyadic interval in the block index, the sum of $\omega^t$ over passing indices has magnitude at most one. Fixing digits costs just phases or emptiness, and each free digit contributes $1+\omega^{2^j}$ of magnitude one. This remains true on negative indices by using the low digits of signed integers. Split an arbitrary interval into $O(\log H)$ dyadic pieces. This proves the first error term even when a single low word has large mean.

For one of $H_1,H_2$, $|u+(v-u)p_H|\ge |v-u|p_H/3$ by the factor-two separation. Since $E\log H$ is power smaller than $H^\rho$, $P=o(H)$ and $|\mu|\ge1/3$, equation (2) and the oscillation bounds give slope of magnitude $H^{\rho-1+o(1)}$ there. Normalizing by its magnitude times $H$ leaves a nonconstant affine profile, contradicting the third prime-sign input as in [two masks](GILBREATH-TWO-MASKS.md#the-two-weights-cannot-both-cancel). This finishes the exclusion.

**Boundary.** The theorem rules out a single late change from alternation to straight motion. Two unrestricted changes leave two free masks after filtering, plus the terminal mask. The cancellation estimate for one exposed mask does not automatically handle their interaction. An alternation beginning late after an earlier straight run is a different case.

**FINITE-EXACT illustrations.** Run `python3 -B gilbreath_tie_dodges.py` here. The [checker](gilbreath_tie_dodges.py) verifies 105,280 filtered identities for intervals $2\le a\le21$, $a\le b\le34$, both alternating phases and ranks $-16$ through 95, including the terminal shift. It also verifies the third-root norm bound on every aligned dyadic interval of length through 512 in $[-512,512)$ for all 512 masks of width nine, 1,047,552 cases.

## Balanced dyadic periods

**PROVED.** Fix a power of two $q$. The same late odd free route is impossible if the alternating segment is replaced by *any* periodic direction sequence of period $2q$ with $q$ moves of each kind in one period. As before the route may end in an arbitrary straight tail. The period and phase can differ between samples for bounded $q$.

Use the [period polynomial](GILBREATH-PERIODIC-TURNS.md#the-exact-polynomial-of-a-repeated-direction-word)
$$
 Q_q=(1+S)^{2q}+S^q=1+S^q+S^{2q}.
$$
At dates strictly inside the periodic piece $a_j$ repeats every $2q$ and $v_{j+2q}=v_j+q$. Thus the order-$j$ contribution from $S^q$ cancels the one from $(1+S)^{2q}$ at $j+2q$. Only $O(q)$ dates at either end remain. The cutoff end is low, and all dates at the other end fit one box since $q$ is fixed. Handle $s$ separately as before. This gives (1) with $Q_q$ in place of $Q$. The attained-edge argument now retains $2q$ initial bits per row.

In the other case $Q_q$ is still invertible on low dyadic words. The homogeneous solutions are $3q$-periodic, with at most $2^{2q}$ possibilities. Use $2\cdot 2^{2q}+1$ separated scales to get three with the *same* homogeneous solution, indexed at absolute ranks. Enlarge $d$ to a dyadic multiple of $q$ if needed. In the aligned $d$-block coordinate $t$ the three phase multipliers now depend only on $t\bmod3$. On the first chosen interval all three rotations of both block words occur since $P$ is a multiple of $d$ and $3P=o(H_0)$. Use $u',v'$ for the means **after averaging the three phased words**, without dividing by any phase mean. The same complete-block Fourier argument gives (2) with slope $u'+(v'-u')p_H$ and second error $O(|v'-u'|p_H P)$. The two-weight contradiction applies unchanged. Even if both means vanish the resulting small oscillation is impossible.

**PROVED also for period $3q$**, where $q$ is any fixed power of two and one period uses $q$ moves of one kind and $2q$ of the other. In particular the $LLR$ direction word from the [integer lift](GILBREATH-TIE-DODGES.md) cannot persist after the cutoff and then become straight, regardless of how many other local moves were available.

Use $Q=(1+S)^{3q}+S^{a q}$ where $a q$ counts the left expansions in a period. This is the $q$-th power of one of $1+S+S^3$ and $1+S^2+S^3$. Each divides $1+S^7$, so the homogeneous solutions have period dividing $7q$. Use $2\cdot2^{3q}+1$ exposing scales to retain one homogeneous solution at three of them. The preceding argument needs a stronger error estimate for phase classes modulo seven.

After choosing the three scales, enlarge $d$ to the value of the largest required bit of $T$ below $H_0/8$. This is $H_0^{1-o(1)}$ by the presence of a bit in every fixed power band just below $H_0$, and $2d=P_0=o(H_0)$ by the same common-zero test. Keep that bit in the selector, absorbing only the strictly lower ones into the two block words. Thus at $H_0$ the two words occur on alternating blocks and all seven phases of both occur completely. Their phased subword sums are $O(E)$ as before.

For a nontrivial seventh root $\xi$ the magnitude on any aligned dyadic block of $2^k$ indices $t$ after restricting to the passing subcube is at most
$$
             \prod_{j<k}\max(1,|1+\xi^{2^j}|)\ll 2^{ck},
 \qquad c=\tfrac13\log_2\big(4\cos(\pi/7)\cos(2\pi/7)\big)<1/2.
$$
Indeed the magnitudes cycle every three digits through $2\cos(r\pi/7)$ for $r=1,2,3$ in some order. The last is below one and $\cos(2\pi/7)<1/\sqrt2$. Dyadic decomposition therefore costs $O((1+H/d)^c)$ on any block-index interval in $I_H$. Replacing the first error in (2) by $O(E(1+H/d)^c)$ still gives a power saving against $H^\rho$ at both later scales, since $c<\rho$ and the exponents of $H_0$ and $H$ are separated. The means averaged over seven phases give the same slope contradiction.
